#include "gfa_msreads.hpp"
#include "gfa_name.hpp"
#include "gfa_name_check.hpp"

#include "../include/ThreadPool.hpp"
#include "GZ_chunk_reader.hpp"
#include "logger.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <future>
#include <map>
#include <optional>
#include <queue>
#include <string_view>
#include <tuple>
#include <unordered_set>

namespace {

GapfillOpts gapfill_options(const MsReadsOpts& options) {
    GapfillOpts base;
    base.min_contig = options.min_contig;
    base.haploid_overlap = options.haploid_overlap;
    base.haploid_dup = options.haploid_dup;
    base.misplaced_overlap = options.misplaced_overlap;
    base.threads = options.threads;
    return base;
}

// Parse one reads.map side "name:beg-end+"; reads.map names never contain ':'.
bool parse_map_side(std::string_view side, std::string& name, uint32_t& begin, uint32_t& end, bool& reverse) {
    if (side.size() < 4 || (side.back() != '+' && side.back() != '-')) return false;
    reverse = side.back() == '-';
    side.remove_suffix(1);
    const size_t colon = side.find(':');
    const size_t dash = side.find('-', colon + 1);
    if (colon == std::string_view::npos || dash == std::string_view::npos) return false;
    name.assign(side.substr(0, colon));
    const std::string_view begin_text = side.substr(colon + 1, dash - colon - 1);
    const std::string_view end_text = side.substr(dash + 1);
    return std::from_chars(begin_text.data(), begin_text.data() + begin_text.size(), begin).ec == std::errc{} &&
           std::from_chars(end_text.data(), end_text.data() + end_text.size(), end).ec == std::errc{};
}

std::string join(const std::vector<std::string>& items) {
    if (items.empty()) return ".";
    std::string out = items.front();
    for (size_t i = 1; i < items.size(); ++i) out += ';' + items[i];
    return out;
}

}  // namespace


GfaMsReads::GfaMsReads(MsReadsOpts options)
    : GfaGapfill(gapfill_options(options)), options_(std::move(options)) {}

void GfaMsReads::run() {
    // ------------------------------------------ 1. Find Regions ------------------------------------------
    find_regions_();
    save_regions_();

    // ------------------------------------------ 2. Regions Needing a Co-Assembly ------------------------------------------
    // A complete sample fills the others, so only the regions without one need reads
    std::vector<size_t> needed;
    for (size_t i = 0; i < regions_.size(); ++i) {
        if (regions_[i].complete.empty()) needed.push_back(i);
    }

    // ------------------------------------------ 3. Open Output Tables ------------------------------------------
    Tables tables{
        SAVE(options_.prefix + ".msreads.samples.tsv"),
        SAVE(options_.prefix + ".msreads.unitigs.tsv"),
        SAVE(options_.prefix + ".msreads.reads.tsv")
    };
    tables.samples.save("region\tsample\thap\tstatus\tsource\twalk_bp\tleft_contigs\tright_contigs\tleft_unitigs\tright_unitigs\tunitigs\tunitig_bp\tcontig_parts\treads\n");
    tables.unitigs.save("region\tsample\thap\tunitig\tlength\n");
    tables.reads.save("region\tsample\tread\tsource\n");
    if (needed.empty()) {
        warning_stream() << (regions_.empty() ? "  ! No gaps or low-confidence regions found; no reads collected\n\n" : "  ! No region needs a co-assembly; no reads collected\n\n");
        return;
    }

    // ------------------------------------------ 4. Load Maps ------------------------------------------
    // reads.map and collapse.map
    std::vector<std::string> read_maps, collapse_maps;
    for (const std::string& path : options_.map_files) {
        (MsReadsOpts::is_reads_map(path) ? read_maps : collapse_maps).push_back(path);
    }
    maps_.load(collapse_maps);
    load_reads_from_ctg_(read_maps);

    // ------------------------------------------ 5. Collect Reads, One Sample at a Time ------------------------------------------
    static const char* source_names[] = {"", "utg", "ctg", "utg,ctg"};
    static const char* source_labels[] = {"", " (from unitigs)", " (from contigs)", " (from unitigs and contigs)"};
    size_t total_reads = 0;
    for (size_t index = 0; index < samples_.size(); ++index) {
        Sample sample;
        load_reads_from_utg_(index, sample);

        // ---------------------------- 5.1 Walk Every Region Needing Reads (hap1 + hap2) in Parallel ----------------------------
        ThreadPool pool(options_.threads);
        std::vector<std::future<std::array<Walk, 2>>> futures;
        futures.reserve(needed.size());
        for (size_t region : needed) {
            futures.push_back(pool.submit([&, region] { return std::array<Walk, 2>{walk_(regions_[region], index, sample, 1), walk_(regions_[region], index, sample, 2)}; }));
        }

        // ---------------------------- 5.2 Save Walks and Reads in Region Order ----------------------------
        uint8_t used = 0;  // sources of the reads: 1 = unitig walk, 2 = contigs
        size_t collected = 0;
        for (size_t k = 0; k < needed.size(); ++k) {
            const size_t region = needed[k];
            const std::array<Walk, 2> walks = futures[k].get();
            std::map<uint32_t, uint8_t> reads;  // read -> sources: 1 = unitig walk, 2 = contigs
            for (uint8_t hap = 1; hap <= 2; ++hap) {
                const Walk& walk = walks[hap - 1];
                save_walk_(tables, region, index, hap, sample, walk);
                for (uint32_t read : walk.reads) reads[read] |= walk.status == "spanned" ? 1 : 2;
            }

            // Both haplotypes are pooled for the re-assembly
            for (const auto& [read, sources] : reads) {
                tables.reads.save(std::to_string(region + 1) + '\t' + samples_[index] + '\t' + sample.read_names[read] + '\t' + source_names[sources] + '\n');
                used |= sources;
            }
            collected += reads.size();
        }
        pool.stop();

        log_stream() << "  - Reads collected, summed over regions: " << collected << source_labels[used] << "\n\n";
        total_reads += collected;
    }

    // ------------------------------------------ 6. Summary ------------------------------------------
    log_stream() << "msreads summary:\n";
    log_stream() << "  - Regions: " << regions_.size() << " (" << needed.size() << " need a co-assembly)\n";
    log_stream() << "  - Reads collected, summed over regions: " << total_reads << '\n';
    log_stream() << "  - Outputs: " << options_.prefix << ".msreads.{regions,samples,unitigs,reads}.tsv\n\n";
}


// ================================================= Regions =================================================
void GfaMsReads::find_regions_() {
    log_stream() << "Finding gaps and low-confidence regions on the collapsed graph ...\n\n";

    // ------------------------------------------ 1. Prepare Layout Information ------------------------------------------
    build_fragments_();  // Build the list of fragments, functions from GfaGapfill
    build_graph_order_();  // Build the order of the graph, functions from GfaGapfill
    move_misplaced_contigs_();  // Move the misplaced contigs onto their haplotype, functions from GfaGapfill
    samples_ = options_.input.sampleNames;
    for (uint32_t i = 0; i < fragments_.size(); ++i) fragment_of_.emplace(paths_[fragments_[i].path_id].name, i);

    std::unordered_set<std::string> present;
    for (const Fragment& fragment : fragments_) present.insert(fragment.sample);
    for (const std::string& name : samples_) {
        if (!present.count(name)) warning_stream() << "  ! Sample " << name << " has no contigs in the graph\n";
    }

    // ------------------------------------------ 2. Index Support ------------------------------------------
    index_support_();  // support_, link_support_ and the shared nodes on the layout

    // ------------------------------------------ 3. Scan Layout for Gaps and Low-Confidence Windows ------------------------------------------
    log_stream() << "Listing the gaps and low-confidence regions of each haplotype ...\n";
    const Fragment* last[3] = {};  // contig of each haplotype reaching furthest along the layout
    size_t gaps = 0;
    for (size_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (i > 0 && (fragment.sample != fragments_[i - 1].sample || fragment.component != fragments_[i - 1].component)) {
            last[1] = last[2] = nullptr;
        }
        if (!fragment.eligible) continue;
        add_lowconf_(static_cast<uint32_t>(i));
        const Fragment*& previous = last[fragment.hap];
        if (previous && fragment.layout_end() <= previous->layout_end()) continue;  // contained in the previous contig: no junction
        if (previous) {
            add_gap_(*previous, fragment);
            ++gaps;
        }
        previous = &fragment;
    }
    log_stream() << "  - Gaps between contigs: " << gaps << '\n';

    // ------------------------------------------ 4. Keep Low-Confidence Intervals Away from Gaps ------------------------------------------
    // A gap takes a haplotype away, so the nodes of the others around it lose its support and only look low-confidence
    std::unordered_map<uint32_t, std::vector<std::pair<int64_t, int64_t>>> gap_spans;  // component -> gaps
    for (const Region& region : regions_) {
        if (region.causes.begin()->second == GAP) gap_spans[region.component].emplace_back(region.layout_begin, region.layout_end);
    }
    std::erase_if(regions_, [&](const Region& region) {
        const auto found = gap_spans.find(region.component);
        return region.causes.begin()->second == LOWCONF && found != gap_spans.end() &&
               std::any_of(found->second.begin(), found->second.end(), [&](const auto& gap) { return gap.first <= region.layout_end && region.layout_begin <= gap.second; });
    });
    log_stream() << "  - Low-confidence regions away from gaps: " << regions_.size() - gaps << "\n\n";

    // ------------------------------------------ 5. Merge Regions ------------------------------------------
    merge_regions_();

    // ------------------------------------------ 6. Find Complete Samples and the Anchors of the Reads ------------------------------------------
    // A region a sample crosses whole keeps its nearest anchors; the others reach --flank out and join the regions they cross
    place_haplotypes_();
    log_stream() << "Widening the regions without a complete sample by --flank on each side ...\n";
    for (size_t count = 0; count != regions_.size();) {  // a joined region reaches --flank again from its new ends
        count = regions_.size();
        anchor_regions_();
        place_haplotypes_();
    }
    std::cerr << '\n';
    const size_t complete = std::count_if(regions_.begin(), regions_.end(), [](const Region& region) { return !region.complete.empty(); });
    const size_t anchored = std::count_if(regions_.begin(), regions_.end(), [](const Region& region) { return !region.reads_left.open() && !region.reads_right.open(); });
    log_stream() << "Summarizing the regions ...\n";
    log_stream() << "  - Regions: " << regions_.size() << '\n';
    log_stream() << "  - With a complete sample, no reads needed: " << complete << '\n';
    log_stream() << "  - Needing reads for a co-assembly: " << regions_.size() - complete << '\n';
    log_stream() << "  - Anchored on both sides by sequence all haplotypes share: " << anchored << "\n\n";
}

// Haplotype support of every node and link, and the shared nodes placed on the layout: by the backbones, else by the longest contigs
void GfaMsReads::index_support_() {
    // ------------------------------------------ 1. Record Haplotypes of Components and Nodes ------------------------------------------
    std::vector<uint8_t> strands(nodes_.size(), 0);  // node -> the ways the eligible contigs walk it along the layout: forward = 1 | reverse = 2
    for (const Fragment& fragment : fragments_) {
        const auto found = source_ids_.find(fragment.sample + ".hap" + std::to_string(fragment.hap));
        if (found == source_ids_.end() || fragment.component == UINT32_MAX) continue;
        const uint32_t source = found->second;
        if (fragment.eligible) component_haps_[fragment.component].push_back(source);  // To record the haplotypes of each component (need to large than --min_contig)
        for (Vertex vertex : fragment.vertices) {
            const NodeId node = vertex.node();
            std::vector<uint32_t>& ids = nodes_[node].sample_ids;
            const auto pos = std::lower_bound(ids.begin(), ids.end(), source);
            if (pos == ids.end() || *pos != source) ids.insert(pos, source);
            if (fragment.eligible) strands[node] |= vertex.is_reverse() ? 2 : 1;
        }
    }
    // ------------------------------------------ 2. Deduplicate Component Haplotypes ------------------------------------------
    for (auto& item : component_haps_) {
        std::sort(item.second.begin(), item.second.end());
        item.second.erase(std::unique(item.second.begin(), item.second.end()), item.second.end());
    }

    // ------------------------------------------ 3. Score Every Node ------------------------------------------
    support_.assign(nodes_.size(), 0);
    std::vector<uint8_t> is_shared(nodes_.size(), 0);  // node -> every haplotype of its component walks through it, one way, and it is >= --min_node
    for (uint32_t segment = 0; segment < nodes_.size(); ++segment) {
        const auto found = component_haps_.find(node_component(NodeId(segment)));
        if (nodes_[segment].deleted || found == component_haps_.end()) continue;
        const std::vector<uint32_t>& haps = found->second;
        const std::vector<uint32_t>& ids = nodes_[segment].sample_ids;

        uint32_t support = 0;  // both lists are sorted
        for (size_t i = 0, j = 0; i < haps.size() && j < ids.size();) {
            if (haps[i] < ids[j]) ++i;
            else if (ids[j] < haps[i]) ++j;
            else {
                ++support;
                ++i;
                ++j;
            }
        }
        support_[segment] = static_cast<uint8_t>(std::min<uint32_t>(support, UINT8_MAX));
        is_shared[segment] = support == haps.size() && nodes_[segment].length >= options_.min_node && strands[segment] != 3;  // not in an inversion
    }

    // ------------------------------------------ 4. Score Every Link ------------------------------------------
    // The contigs of each haplotype the node support counts, and the haplotypes walking each link either way
    for (uint32_t contig = 0; contig < fragments_.size(); ++contig) {
        const Fragment& fragment = fragments_[contig];
        const uint32_t source_id = source_ids_.at(fragment.sample + ".hap" + std::to_string(fragment.hap));
        const auto haps = component_haps_.find(fragment.component);
        if (haps == component_haps_.end()) continue;
        const auto pos = std::lower_bound(haps->second.begin(), haps->second.end(), source_id);
        if (pos == haps->second.end() || *pos != source_id) continue;
        std::vector<std::vector<uint32_t>>& contigs = haplotype_contigs_[fragment.component];
        contigs.resize(haps->second.size());
        contigs[pos - haps->second.begin()].push_back(contig);
    }
    link_support_.assign(link_aux_.size(), 0);
    std::vector<uint32_t> counted(link_aux_.size(), UINT32_MAX);  // link -> the last haplotype counted on it
    uint32_t haplotype = 0;
    for (const auto& [component, haplotypes] : haplotype_contigs_) {
        for (const std::vector<uint32_t>& contigs : haplotypes) {
            for (const uint32_t contig : contigs) {
                const std::vector<Vertex>& vertices = fragments_[contig].vertices;
                for (size_t k = 1; k < vertices.size(); ++k) {
                    const uint32_t link = find_link_(vertices[k - 1], vertices[k]);
                    if (counted[link] == haplotype) continue;
                    counted[link] = haplotype;
                    link_support_[link] = static_cast<uint8_t>(std::min<uint32_t>(link_support_[link] + 1, UINT8_MAX));
                }
            }
            ++haplotype;
        }
    }

    // ------------------------------------------ 5. Place the Shared Nodes on the Layout ------------------------------------------
    // Where the backbone of the component walks a shared node, else as many bp from a placed one as the longest contig walking both
    // has between them; oriented as the contigs walk it (as the backbone when none does)
    shared_index_.assign(nodes_.size(), UINT32_MAX);
    const auto place = [&](uint32_t component, Vertex vertex, int64_t layout_begin) {
        std::vector<SharedNode>& shared = shared_nodes_[component];
        const NodeId node = vertex.node();
        shared_index_[node] = static_cast<uint32_t>(shared.size());
        shared.push_back({layout_begin, layout_begin + static_cast<int64_t>(nodes_[node].length), vertex});
    };
    for (const GfaPath& path : paths_) {
        if (!is_global_component_path(path.name) || path.vertices.empty()) continue;
        const uint32_t component = node_component(path.vertices.front().node());
        int64_t layout_bp = 0;  // of the backbone before the segment
        for (Vertex vertex : path.vertices) {
            const NodeId node = vertex.node();
            if (is_shared[node] && shared_index_[node] == UINT32_MAX) place(component, Vertex(node, strands[node] ? strands[node] == 2 : vertex.is_reverse()), layout_bp);
            layout_bp += nodes_[node].length;
        }
    }
    std::vector<uint32_t> longest_first;  // eligible contigs, longest first
    for (uint32_t contig = 0; contig < fragments_.size(); ++contig) {
        if (fragments_[contig].eligible && fragments_[contig].component != UINT32_MAX) longest_first.push_back(contig);
    }
    std::sort(longest_first.begin(), longest_first.end(), [&](uint32_t a, uint32_t b) { return std::tie(fragments_[b].length, a) < std::tie(fragments_[a].length, b); });
    for (const uint32_t contig : longest_first) {
        const Fragment& fragment = fragments_[contig];
        const std::vector<SharedNode>& shared = shared_nodes_[fragment.component];
        const auto placed_layout_begin = [&](size_t k) -> std::optional<int64_t> {  // of vertex k when it is placed
            const uint32_t index = shared_index_[fragment.vertices[k].node()];
            if (index == UINT32_MAX) return std::nullopt;
            return shared[index].layout_begin;
        };
        size_t from = 0;  // the first vertex placed already
        while (from < fragment.vertices.size() && !placed_layout_begin(from)) ++from;
        if (from == fragment.vertices.size()) continue;
        for (const int step : {1, -1}) {  // from it on, then back to the contig start
            int64_t last_layout_begin = *placed_layout_begin(from);
            uint64_t last_path_bp = fragment.path_bp[from];
            for (size_t k = from + step; k < fragment.vertices.size(); k += step) {
                const NodeId node = fragment.vertices[k].node();
                if (const std::optional<int64_t> layout_begin = placed_layout_begin(k)) {
                    last_layout_begin = *layout_begin;
                    last_path_bp = fragment.path_bp[k];
                } else if (is_shared[node]) {
                    last_layout_begin += static_cast<int64_t>(fragment.path_bp[k]) - static_cast<int64_t>(last_path_bp);
                    last_path_bp = fragment.path_bp[k];
                    place(fragment.component, fragment.vertices[k], last_layout_begin);
                }
            }
        }
    }
    for (auto& [component, shared] : shared_nodes_) {
        std::sort(shared.begin(), shared.end(), [](const SharedNode& a, const SharedNode& b) {
            return std::tie(a.layout_begin, a.layout_end, a.vertex) < std::tie(b.layout_begin, b.layout_end, b.vertex);
        });
        for (uint32_t i = 0; i < shared.size(); ++i) shared_index_[shared[i].vertex.node()] = i;
    }
}

// The link of the arc from -> to, which every P line step has
uint32_t GfaMsReads::find_link_(Vertex from, Vertex to) const {
    for (const GfaArc& arc : out_arcs(from)) {
        if (arc.target == to) return arc.link_id;
    }
    return UINT32_MAX;
}

// Haplotypes a node needs to be trusted, the automatic rule of gapfill --min_haps. 0 disables the component.
uint32_t GfaMsReads::compute_min_haps_(uint32_t component) const {
    if (options_.min_haps > 0) return options_.min_haps;
    const auto found = component_haps_.find(component);
    const size_t total = found == component_haps_.end() ? 0 : found->second.size();
    if (total <= 2) return 0;
    return total <= 4 ? 2 : 3;
}

// The anchor nearest to vertex i of a contig on one side, beyond another if given: a shared node it walks, else one on the layout
GfaMsReads::Anchor GfaMsReads::nearest_anchor_(const Fragment& fragment, int64_t i, bool leftward, const Anchor& beyond) const {
    const auto found = shared_nodes_.find(fragment.component);
    if (found == shared_nodes_.end()) return Anchor{};
    const std::vector<SharedNode>& shared = found->second;
    const auto anchor = [&](const SharedNode& node) {  // at its last base leftward, its first one rightward
        const int64_t layout_bp = leftward ? node.layout_end - 1 : node.layout_begin;
        return Anchor{node.vertex, static_cast<uint32_t>(layout_bp - node.layout_begin), layout_bp};
    };
    const auto is_beyond = [&](int64_t layout_bp) { return beyond.open() || (leftward ? layout_bp < beyond.layout_bp : layout_bp > beyond.layout_bp); };

    // ------------------------------------------ 1. On the Contig ------------------------------------------
    const int64_t count = static_cast<int64_t>(fragment.vertices.size());
    for (int64_t k = i; k >= 0 && k < count; k += leftward ? -1 : 1) {
        const uint32_t index = shared_index_[fragment.vertices[k].node()];
        if (index == UINT32_MAX) continue;
        const Anchor nearest = anchor(shared[index]);
        if (is_beyond(nearest.layout_bp)) return nearest;
    }

    // ------------------------------------------ 2. On the Layout Past That Point ------------------------------------------
    // A node the contig walks lies on its own side of the point, whatever the layout says: skipped
    const auto on_contig = [&](const SharedNode& node) { return fragment.index_of(node.vertex) != UINT32_MAX; };
    const int64_t point_layout_bp = fragment.layout_start + static_cast<int64_t>(fragment.path_bp[leftward ? i + 1 : i]);
    if (leftward) {  // the last node ending at or before the point and the bound
        const int64_t bound = beyond.open() ? point_layout_bp : std::min(point_layout_bp, beyond.layout_bp);
        auto next = std::upper_bound(shared.begin(), shared.end(), bound, [](int64_t layout_bp, const SharedNode& node) { return layout_bp < node.layout_begin; });
        while (next != shared.begin() && (std::prev(next)->layout_end > bound || on_contig(*std::prev(next)))) --next;
        return next == shared.begin() ? Anchor{} : anchor(*std::prev(next));
    }
    const int64_t bound = beyond.open() ? point_layout_bp : std::max(point_layout_bp, beyond.layout_bp + 1);  // the first node starting at or after them
    auto next = std::lower_bound(shared.begin(), shared.end(), bound, [](const SharedNode& node, int64_t layout_bp) { return node.layout_begin < layout_bp; });
    while (next != shared.end() && on_contig(*next)) ++next;
    return next == shared.end() ? Anchor{} : anchor(*next);
}

// A region of one haplotype from a path bp of its left contig to one of its right contig (one contig for a stretch), between their nearest anchors
void GfaMsReads::add_region_(const Fragment& left, uint64_t begin_path_bp, const Fragment& right, uint64_t end_path_bp, Cause cause, const Anchor& near_left, const Anchor& near_right) {
    // An open side lies at its end, measured from the other anchor along the contig walking it, else projected on the layout
    const int64_t begin_layout_bp = left.layout_start + static_cast<int64_t>(begin_path_bp), end_layout_bp = right.layout_start + static_cast<int64_t>(end_path_bp);  // the ends projected
    const uint32_t left_index = near_left.open() ? UINT32_MAX : left.index_of(near_left.vertex);
    const uint32_t right_index = near_right.open() ? UINT32_MAX : right.index_of(near_right.vertex);
    Region region{left.component, near_left.layout_bp + 1, near_right.layout_bp};
    if (near_left.open()) region.layout_begin = right_index == UINT32_MAX ? begin_layout_bp : near_right.layout_bp - (right.layout_start + static_cast<int64_t>(right.path_bp[right_index]) - begin_layout_bp);
    if (near_right.open()) region.layout_end = left_index == UINT32_MAX ? end_layout_bp : near_left.layout_bp + 1 + (end_layout_bp - left.layout_start - static_cast<int64_t>(left.path_bp[left_index + 1]));
    region.causes[{left.sample, left.hap}] = cause;
    region.near_left = near_left;
    region.near_right = near_right;
    regions_.push_back(std::move(region));
}

// The junction between two contigs of one haplotype, between their nearest anchors outside any overlap of the two
void GfaMsReads::add_gap_(const Fragment& left, const Fragment& right) {
    const int64_t left_last = static_cast<int64_t>(left.vertices.size()) - 1;
    const Anchor head = nearest_anchor_(right, 0, false, {}), tail = nearest_anchor_(left, left_last, true, {});  // the first anchor of the right contig, the last of the left one
    const Anchor near_left = nearest_anchor_(left, left_last, true, head), near_right = nearest_anchor_(right, 0, false, tail);
    add_region_(left, 0, right, right.length, GAP, near_left, near_right);  // an open side reaches the far end of the contig there
}

// bp the other haplotypes have between vertices i - 1 and i of a contig walking a link fewer than min_haps haplotypes walk: the lower median over them, each the lower median of its distinct spans
uint64_t GfaMsReads::count_skipped_bp_(const Fragment& fragment, uint32_t i, uint32_t min_haps) const {
    const Vertex from = fragment.vertices[i - 1], to = fragment.vertices[i];
    if (link_support_[find_link_(from, to)] >= min_haps || support_[from.node()] < 2 || support_[to.node()] < 2) return 0;  // no other haplotype walks both nodes
    const std::vector<uint32_t>& haps = component_haps_.at(fragment.component);
    const std::vector<std::vector<uint32_t>>& haplotype_contigs = haplotype_contigs_.at(fragment.component);
    const auto walks = [&](Vertex vertex, uint32_t source) {  // the haplotype has a contig on the node
        const std::vector<uint32_t>& ids = nodes_[vertex.node()].sample_ids;
        return std::binary_search(ids.begin(), ids.end(), source);
    };
    std::vector<uint64_t> medians, spans;  // of the other haplotypes; the distinct spans of one
    for (size_t h = 0; h < haps.size(); ++h) {
        const std::vector<uint32_t>& contigs = haplotype_contigs[h];
        if (fragments_[contigs.front()].sample == fragment.sample && fragments_[contigs.front()].hap == fragment.hap) continue;
        if (!walks(from, haps[h]) || !walks(to, haps[h])) continue;
        spans.clear();
        for (const uint32_t contig : contigs) {
            const Fragment& other = fragments_[contig];
            uint32_t a = other.index_of(from), b = UINT32_MAX;
            if (a != UINT32_MAX) b = other.index_of(to);
            else if ((b = other.index_of(from.flip())) != UINT32_MAX) a = other.index_of(to.flip());  // it runs the other way
            if (a != UINT32_MAX && b != UINT32_MAX && a < b) spans.push_back(other.path_bp[b] - other.path_bp[a + 1]);
        }
        std::sort(spans.begin(), spans.end());
        spans.erase(std::unique(spans.begin(), spans.end()), spans.end());  // a duplicated contig counts once
        if (!spans.empty()) medians.push_back(spans[(spans.size() - 1) / 2]);
    }
    if (medians.empty()) return 0;
    std::nth_element(medians.begin(), medians.begin() + (medians.size() - 1) / 2, medians.end());
    return medians[(medians.size() - 1) / 2];
}

// The low-confidence stretches of a contig, a region each: --win windows by --step where untrusted nodes and skipped links cover --frac, joined and trimmed to them
void GfaMsReads::add_lowconf_(uint32_t contig) {
    // ------------------------------------------ 1. Trust Threshold ------------------------------------------
    const Fragment& fragment = fragments_[contig];
    const uint32_t min_haps = compute_min_haps_(fragment.component);
    const uint32_t count = static_cast<uint32_t>(fragment.vertices.size());
    if (min_haps == 0 || count == 0) return;

    // ------------------------------------------ 2. Prefix Sum of Untrusted bp ------------------------------------------
    // A low-support link counts the bp the other haplotypes have between its nodes, at the start of its second node
    const std::vector<uint64_t>& path_bp = fragment.path_bp;
    std::vector<uint64_t> low_bp(count + 1, 0), skip_bp(count + 1, 0);  // untrusted bp before each node, aligned with path_bp; bp skipped by the link into each node
    for (uint32_t i = 0; i < count; ++i) {
        const NodeId segment = fragment.vertices[i].node();
        if (i > 0) skip_bp[i] = count_skipped_bp_(fragment, i, min_haps);
        low_bp[i + 1] = low_bp[i] + skip_bp[i] + (support_[segment] < min_haps ? nodes_[segment].length : 0);
    }
    if (low_bp[count] == 0) return;

    // ------------------------------------------ 3. Helpers ------------------------------------------
    const auto node_low = [&](uint32_t node) { return support_[fragment.vertices[node].node()] < min_haps; };
    const auto untrusted = [&](uint32_t node) { return node_low(node) || skip_bp[node] > 0 || skip_bp[node + 1] > 0; };  // a skipping link marks both its nodes, for msfix to walk across it
    const auto node_at = [&](uint64_t bp) {
        return static_cast<uint32_t>(std::upper_bound(path_bp.begin(), path_bp.end(), bp) - path_bp.begin() - 1);
    };
    const auto low_before = [&](uint64_t bp) {  // untrusted bp in [0, bp)
        if (bp >= fragment.length) return low_bp[count];
        const uint32_t node = node_at(bp);
        return low_bp[node] + skip_bp[node] + (node_low(node) ? bp - path_bp[node] : 0);
    };

    // ------------------------------------------ 4. Slide Windows and Join Flagged Ones ------------------------------------------
    std::vector<std::pair<uint64_t, uint64_t>> runs;  // flagged windows that overlap or touch
    const uint64_t win = std::min<uint64_t>(options_.win, fragment.length);
    for (uint64_t start = 0;; start += options_.step) {
        const uint64_t begin = std::min(start, fragment.length - win);  // the last window ends at the contig end
        const uint64_t end = begin + win;
        if (static_cast<double>(low_before(end) - low_before(begin)) >= options_.frac * static_cast<double>(win)) {
            if (!runs.empty() && begin <= runs.back().second) runs.back().second = end;
            else runs.emplace_back(begin, end);
        }
        if (end >= fragment.length) break;
    }

    // ------------------------------------------ 5. Trim Runs to Untrusted Nodes and Anchor Them ------------------------------------------
    for (const auto& [begin, end] : runs) {
        uint32_t first = node_at(begin), last = node_at(end - 1);
        while (first <= last && !untrusted(first)) ++first;
        while (last > first && !untrusted(last)) --last;
        if (first > last) continue;
        if (end == path_bp[last + 1] && skip_bp[last + 1] > 0) ++last;  // the run ends where it counts a skipping link: its second node too
        // A trusted node at a stretch end, there for a skipping link, may anchor the stretch itself
        const Anchor near_left = nearest_anchor_(fragment, node_low(first) ? static_cast<int64_t>(first) - 1 : first, true, {});
        const Anchor near_right = nearest_anchor_(fragment, node_low(last) ? last + 1 : last, false, near_left);  // after the left one, should the contig run back
        add_region_(fragment, path_bp[first], fragment, path_bp[last + 1], LOWCONF, near_left, near_right);
        regions_.back().stretch_path_bp[contig].emplace_back(path_bp[first], path_bp[last + 1]);
    }
}

// The regions become one, with the stretches of both and the outer anchors on each side (an open side stays open).
void GfaMsReads::absorb_(Region& into, const Region& from) {
    into.layout_begin = std::min(into.layout_begin, from.layout_begin);
    into.layout_end = std::max(into.layout_end, from.layout_end);
    for (const auto& [haplotype, cause] : from.causes) into.causes[haplotype] |= cause;
    for (const auto& [contig, stretches] : from.stretch_path_bp) {
        std::vector<std::pair<uint64_t, uint64_t>>& kept = into.stretch_path_bp[contig];
        kept.insert(kept.end(), stretches.begin(), stretches.end());
        std::sort(kept.begin(), kept.end());
    }
    const auto keep_outer = [](Anchor& kept, const Anchor& other, bool left) {
        if (other.open() || (!kept.open() && (left ? other.layout_bp < kept.layout_bp : other.layout_bp > kept.layout_bp))) kept = other;
    };
    keep_outer(into.near_left, from.near_left, true);
    keep_outer(into.near_right, from.near_right, false);
    keep_outer(into.reads_right, from.reads_right, false);  // the joins sort by the left one and read this one
}

// Regions of any sample whose spans between their anchors overlap describe one region: they become one region.
void GfaMsReads::merge_regions_() {
    std::sort(regions_.begin(), regions_.end(), [](const Region& a, const Region& b) {
        return std::tie(a.component, a.layout_begin, a.layout_end) < std::tie(b.component, b.layout_begin, b.layout_end);
    });
    std::vector<Region> merged;
    for (Region& region : regions_) {
        if (!merged.empty() && merged.back().component == region.component && region.layout_begin <= merged.back().layout_end) absorb_(merged.back(), region);
        else merged.push_back(std::move(region));
    }
    regions_ = std::move(merged);
}

// The reads anchors: --flank of shared bp past the nearest ones when no sample is complete, else those; crossing regions join
void GfaMsReads::anchor_regions_() {
    // ------------------------------------------ 1. Walk Outward One Flank ------------------------------------------
    // --flank bp of shared nodes from the nearest anchor on, or as many as there are
    const auto flank_anchor = [&](const Anchor& nearest, uint32_t component, bool leftward) {
        if (nearest.open()) return nearest;
        const std::vector<SharedNode>& shared = shared_nodes_.at(component);
        uint64_t shared_bp = 0;  // of the shared nodes passed
        for (size_t index = shared_index_[nearest.vertex.node()]; index < shared.size(); index += leftward ? -1 : 1) {
            const SharedNode& node = shared[index];
            const uint64_t length = static_cast<uint64_t>(node.layout_end - node.layout_begin);
            if (shared_bp + length < options_.flank) {
                shared_bp += length;
                continue;
            }
            const int64_t inside = static_cast<int64_t>(options_.flank - shared_bp);
            const int64_t layout_bp = leftward ? node.layout_end - inside : node.layout_begin + inside - 1;
            return Anchor{node.vertex, static_cast<uint32_t>(layout_bp - node.layout_begin), layout_bp};
        }
        const SharedNode& farthest = shared[leftward ? 0 : shared.size() - 1];  // the outer end of the farthest one
        const int64_t layout_bp = leftward ? farthest.layout_begin : farthest.layout_end - 1;
        return Anchor{farthest.vertex, static_cast<uint32_t>(layout_bp - farthest.layout_begin), layout_bp};
    };

    // ------------------------------------------ 2. Place Left and Right Anchors ------------------------------------------
    for (Region& region : regions_) {
        const bool reads = region.complete.empty();
        region.reads_left = reads ? flank_anchor(region.near_left, region.component, true) : region.near_left;
        region.reads_right = reads ? flank_anchor(region.near_right, region.component, false) : region.near_right;
    }

    // ------------------------------------------ 3. Join Regions with Crossing Anchors ------------------------------------------
    const auto from = [](const Region& region) { return region.reads_left.open() ? INT64_MIN : region.reads_left.layout_bp; };
    const auto to = [](const Region& region) { return region.reads_right.open() ? INT64_MAX : region.reads_right.layout_bp; };
    std::sort(regions_.begin(), regions_.end(), [&](const Region& a, const Region& b) {
        return std::make_tuple(a.component, from(a), a.layout_begin) < std::make_tuple(b.component, from(b), b.layout_begin);
    });
    std::vector<Region> merged;
    for (Region& region : regions_) {
        if (!merged.empty() && merged.back().component == region.component && from(region) <= to(merged.back())) absorb_(merged.back(), region);
        else merged.push_back(std::move(region));
    }
    regions_ = std::move(merged);
}

// The first and last contig of each haplotype across each region, and the samples crossing it whole on one contig, both haplotypes (one on a haploid chromosome)
void GfaMsReads::place_haplotypes_() {
    // ------------------------------------------ 1. A Contig Crossing a Region, as msfix Walks It ------------------------------------------
    const auto walks = [](const Fragment& fragment, const Anchor& anchor) { return !anchor.open() && fragment.index_of(anchor.vertex) != UINT32_MAX; };
    // The contig walks the nearest anchors, the left one first, and past a gap on an open side it reaches as many bp past the other
    // anchor as the region. msfix can walk it over each stretch it replaces: from the nearest node they share at or before the stretch to
    // the nearest at or after it, in that order, or on an open side without one from the contig end, reaching as far as the stretch contig
    const auto crosses = [&](const Fragment& fragment, const Region& region) {
        const bool open_left = region.near_left.open(), open_right = region.near_right.open();
        const uint32_t first = open_left ? 0 : fragment.index_of(region.near_left.vertex);
        const uint32_t last = open_right ? static_cast<uint32_t>(fragment.vertices.size()) - 1 : fragment.index_of(region.near_right.vertex);
        if ((open_left && open_right) || first == UINT32_MAX || last == UINT32_MAX || first >= last) return false;
        const bool gap = std::any_of(region.causes.begin(), region.causes.end(), [](const auto& item) { return (item.second & GAP) != 0; });
        if (gap && (open_left ? static_cast<int64_t>(fragment.path_bp[last]) < region.near_right.layout_bp - region.layout_begin
                              : open_right && static_cast<int64_t>(fragment.length - fragment.path_bp[first + 1]) < region.layout_end - region.near_left.layout_bp - 1)) return false;
        for (const auto& [contig, stretches] : region.stretch_path_bp) {
            const Fragment& stretch_contig = fragments_[contig];
            const int64_t count = static_cast<int64_t>(stretch_contig.vertices.size());
            const int64_t stretch_first = open_left ? 0 : stretch_contig.index_of(region.near_left.vertex);
            const int64_t stretch_last = open_right ? count - 1 : stretch_contig.index_of(region.near_right.vertex);  // its anchors, as first and last are the fragment's
            if (region.causes.at({stretch_contig.sample, stretch_contig.hap}) != LOWCONF || stretch_first == UINT32_MAX || stretch_last == UINT32_MAX || stretch_first >= stretch_last) continue;  // no row msfix replaces
            const auto index_on_fragment = [&](int64_t k) {  // the index on the fragment of vertex k of the stretch contig, between the fragment's anchors; UINT32_MAX when not there
                const uint32_t index = fragment.index_of(stretch_contig.vertices[k]);
                return index >= first && index <= last ? index : UINT32_MAX;
            };
            const auto scan = [&](int64_t k, int64_t step) {  // the first vertex from k on that both walk, between the stretch contig's anchors; -1 when none
                for (; k >= stretch_first && k <= stretch_last; k += step) {
                    if (index_on_fragment(k) != UINT32_MAX) return k;
                }
                return int64_t{-1};
            };
            const auto vertex_at = [&](uint64_t path_bp) { return std::lower_bound(stretch_contig.path_bp.begin(), stretch_contig.path_bp.end(), path_bp) - stretch_contig.path_bp.begin(); };
            for (const auto& [begin_path_bp, end_path_bp] : stretches) {
                const int64_t begin = std::clamp<int64_t>(vertex_at(begin_path_bp), stretch_first, stretch_last), end = std::clamp<int64_t>(vertex_at(end_path_bp) - 1, begin, stretch_last);  // its first and last vertex
                const int64_t from = scan(begin, -1), to = scan(from < 0 ? end : std::max(end, from + 1), 1);  // the shared nodes msfix walks from and to
                if ((from < 0 && (!open_left || to < 0)) || (to < 0 && !open_right)) return false;  // none on a closed side
                if (from >= 0 && to >= 0 && index_on_fragment(from) >= index_on_fragment(to)) return false;  // the fragment walks them the other way round
                if (to < 0 && fragment.length - fragment.path_bp[index_on_fragment(from) + 1] < stretch_contig.length - stretch_contig.path_bp[from + 1]) return false;  // short of the stretch contig's end
                if (from < 0 && fragment.path_bp[index_on_fragment(to)] < stretch_contig.path_bp[to]) return false;  // short of its start
            }
        }
        return true;
    };

    // ------------------------------------------ 2. Contigs of Each Component ------------------------------------------
    std::unordered_map<uint32_t, std::vector<uint32_t>> contigs;  // component -> its contigs
    std::map<std::pair<uint32_t, std::string>, uint8_t> sample_haps;  // (component, sample) -> its haplotypes there: hap1 = 1 | hap2 = 2
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (!fragment.eligible) continue;
        contigs[fragment.component].push_back(i);
        sample_haps[{fragment.component, fragment.sample}] |= fragment.hap;
    }

    // ------------------------------------------ 3. Ends and Complete Samples of Each Region ------------------------------------------
    for (Region& region : regions_) {
        region.contigs.clear();
        region.complete.clear();
        // One contig is both ends of its haplotype when it holds a stretch of a haplotype with no gap there (one crossing the region first)
        // or crosses the region; else the first contig walking the left anchor and the first walking the right one (contigs come in layout
        // order), and where none does, the outer ones the layout puts across it
        const auto rank = [&](uint32_t contig) {
            const Fragment& fragment = fragments_[contig];
            const bool stretch_rows = region.stretch_path_bp.count(contig) && region.causes.at({fragment.sample, fragment.hap}) == LOWCONF;  // a row per stretch
            return (stretch_rows ? 2 : 0) + (crosses(fragment, region) ? 1 : 0);
        };
        for (uint32_t contig : contigs[region.component]) {
            const Fragment& fragment = fragments_[contig];
            const bool head = walks(fragment, region.near_left), tail = walks(fragment, region.near_right);
            if (!head && !tail && (fragment.layout_end() < region.layout_begin || fragment.layout_start > region.layout_end)) continue;
            const auto [entry, inserted] = region.contigs.try_emplace({fragment.sample, fragment.hap}, contig, contig);
            auto& [left, right] = entry->second;
            if (inserted) continue;
            const int kept_rank = left == right ? rank(left) : 0, contig_rank = rank(contig);
            if (contig_rank > kept_rank) {
                left = right = contig;
            } else if (kept_rank == 0) {
                if (head && !walks(fragments_[left], region.near_left)) left = contig;
                if (!walks(fragments_[right], region.near_right) && (tail || fragment.layout_end() > fragments_[right].layout_end())) right = contig;
            }
        }
        std::map<std::string, uint8_t> whole;  // sample -> haplotypes crossing the region whole: hap1 = 1 | hap2 = 2, in the order of the rows
        for (const auto& [haplotype, ends] : region.contigs) {
            if (!region.causes.count(haplotype) && ends.first == ends.second && crosses(fragments_[ends.first], region)) whole[haplotype.first] |= haplotype.second;
        }
        const bool haploid = haploid_components_.count(region.component) > 0;
        for (const auto& [sample, haps] : whole) {
            if (haps == (haploid ? sample_haps[{region.component, sample}] : 3)) region.complete.push_back(sample);  // both, or on a haploid chromosome those it has (one for a male)
        }
    }
}


// ================================================= Reads =================================================
// The P line name of a contig named in the collapse maps or node names, which keep its name from before it moved onto the other haplotype
const std::string& GfaMsReads::find_path_name_(const std::string& contig) const {
    const auto found = moved_names_.find(contig);
    return found == moved_names_.end() ? contig : found->second;
}

// Load reads from reads.map
void GfaMsReads::load_reads_from_ctg_(const std::vector<std::string>& paths) {
    log_stream() << "Loading reads on contigs ...\n";
    std::unordered_map<std::string, size_t> sample_index;
    for (size_t i = 0; i < samples_.size(); ++i) sample_index.emplace(samples_[i], i);
    contig_rows_.assign(samples_.size(), {});

    std::string line, contig, read, sample;
    uint32_t contig_begin = 0, contig_end = 0, read_begin = 0, read_end = 0;
    bool reverse = false;  // contig sides are always '+'; the read side carries the strand
    uint8_t hap = 0;
    for (const std::string& path : paths) {
        size_t rows = 0;
        GzChunkReader reader(path);
        for (uint64_t line_no = 1; reader.readLine(line); ++line_no) {
            if (line.empty()) continue;
            const std::string_view text(line);
            const size_t tab = text.find('\t');
            if (tab == std::string_view::npos || !parse_map_side(text.substr(0, tab), contig, contig_begin, contig_end, reverse) ||
                !parse_map_side(text.substr(tab + 1), read, read_begin, read_end, reverse)) {
                error_stream() << "Invalid map line in '" << path << "' at line " << line_no << "\n";
                std::exit(1);
            }
            if (!parse_path_name_(contig, sample, hap)) continue;
            const auto found = sample_index.find(sample);
            if (found == sample_index.end()) continue;

            // Collapse puts "<sample>." before the read names, as before the segment names
            if (read.size() > sample.size() && read.starts_with(sample) && read[sample.size()] == '.') read.erase(0, sample.size() + 1);
            contig_rows_[found->second][find_path_name_(contig)].emplace_back(std::move(read), Placement{0, contig_begin, contig_end, reverse});
            ++rows;
        }
        log_stream() << "  - " << path << ": " << rows << " read placements\n";
    }
    std::cerr << '\n';
}

// Load reads from the unitig graph (A-lines).
void GfaMsReads::load_reads_from_utg_(size_t index, Sample& sample) {
    sample.unitigs.set_threads(options_.threads);
    sample.unitigs.load_from_GFA({options_.input.utgFiles[index]});

    // Reads on unitigs from the A-lines
    sample.unitig_reads.assign(sample.unitigs.node_count(), {});
    for (const GfaAlignment& alignment : sample.unitigs.alignments()) {
        const auto [item, inserted] = sample.read_ids.try_emplace(gfa_name_check::normalize_name(alignment.read_name), sample.read_names.size());
        if (inserted) {
            sample.read_names.push_back(alignment.read_name);
            sample.read_unitigs.emplace_back();
        }
        const uint32_t read = item->second, unitig = alignment.unitig_node_id;
        const uint32_t begin = alignment.position_on_unitig;
        const uint32_t end = begin + (alignment.read_end_pos > alignment.read_start_pos ? alignment.read_end_pos - alignment.read_start_pos : 0);
        /**
         * read_unitigs[0] += {id=5（unitig）, 1000, 21000, +}
         * unitig_reads[5] += {id=0（read）,   1000, 21000, +}
         */
        sample.read_unitigs[read].push_back({unitig, begin, end, alignment.read_is_rev});
        sample.unitig_reads[unitig].push_back({read, begin, end, alignment.read_is_rev});
        sample.longest = std::max(sample.longest, end - begin);
    }
    sample.unitigs.drop_alignments();

    size_t placements = 0;
    for (const auto& [contig, rows] : contig_rows_[index]) {
        std::vector<Placement> reads;
        for (const auto& [read, placement] : rows) {
            const auto found = sample.read_ids.find(read);
            if (found == sample.read_ids.end()) continue;
            reads.push_back({found->second, placement.begin, placement.end, placement.reverse});
            sample.longest = std::max(sample.longest, placement.end - placement.begin);
        }
        if (reads.empty()) continue;
        std::sort(reads.begin(), reads.end(), [](const Placement& a, const Placement& b) {
            return std::tie(a.begin, a.end, a.id) < std::tie(b.begin, b.end, b.id);
        });
        placements += reads.size();
        sample.contig_reads.emplace(contig, std::move(reads));
    }
    ContigRows().swap(contig_rows_[index]);

    log_stream() << "Collecting reads of sample " << samples_[index] << " (" << index + 1 << '/' << samples_.size() << ") ...\n";
    log_stream() << "  - Reads on unitigs: " << sample.read_names.size() << '\n';
    log_stream() << "  - Read placements on contigs: " << placements << " (" << sample.contig_reads.size() << " contigs)\n";
}

// anchor on collapsed graph -> anchor on haplotype ctg -> reads -> anchor on utg
GfaMsReads::Lift GfaMsReads::lift_(const Anchor& anchor, const Sample& sample, uint8_t hap) const {
    Lift lift;
    const NodeId segment = anchor.vertex.node();
    const bool node_reverse = anchor.vertex.is_reverse();
    const std::string& node = nodes_[segment].name;
    const uint32_t length = nodes_[segment].length;

    // ------------------------------------------ 1. Window Around the Anchor ------------------------------------------
    const uint32_t lo = anchor.node_bp > sample.longest ? anchor.node_bp - sample.longest : 0;
    const uint32_t hi = static_cast<uint32_t>(std::min<uint64_t>(length, static_cast<uint64_t>(anchor.node_bp) + sample.longest + 1));
    const uint32_t window_begin = node_reverse ? length - hi : lo;
    const uint32_t window_end = node_reverse ? length - lo : hi;

    // ------------------------------------------ 2. Window on the Haplotype's Contigs ------------------------------------------
    struct Piece {
        std::string contig;
        uint32_t begin, end;
        bool reverse;
        bool operator<(const Piece& o) const { return std::tie(contig, begin, end, reverse) < std::tie(o.contig, o.begin, o.end, o.reverse); }
        bool operator==(const Piece& o) const { return std::tie(contig, begin, end, reverse) == std::tie(o.contig, o.begin, o.end, o.reverse); }
    };
    std::vector<Piece> pieces;
    if (node.find(':') == std::string::npos) {
        pieces.push_back({node, window_begin, window_end, false});
    } else {
        const gfaName namer;
        for (const gfaName::Piece& piece : namer.parse_composite_with_dir(namer.format_interval_name(node, window_begin, window_end, false))) {
            pieces.push_back({piece.root, static_cast<uint32_t>(piece.lo), static_cast<uint32_t>(piece.hi), piece.rev});
        }
    }
    std::vector<Piece> lifted;
    std::string contig_sample;
    uint8_t contig_hap = 0;
    const auto keep = [&](const std::string& map_name, uint32_t begin, uint32_t end, bool reverse) {
        const std::string& contig = find_path_name_(map_name);
        if (sample.contig_reads.count(contig) && parse_path_name_(contig, contig_sample, contig_hap) && contig_hap == hap) {
            lifted.push_back({contig, begin, end, reverse});
        }
    };
    const LiftOpts& search = options_.lift;
    for (const Piece& piece : pieces) {
        keep(piece.contig, piece.begin, piece.end, piece.reverse);
        for (const coordmap::Hit& hit : maps_.map_range(piece.contig, piece.begin, piece.end, search.hops, search.branch, search.min_len, search.min_frac, search.max_steps)) {
            keep(maps_.contig_name(hit.ctg), hit.beg, hit.end, piece.reverse != hit.rev);
        }
    }
    std::sort(lifted.begin(), lifted.end());
    lifted.erase(std::unique(lifted.begin(), lifted.end()), lifted.end());

    // ------------------------------------------ 3. Reads Vote for Unitigs ------------------------------------------
    struct Ballot {
        uint32_t forward{0}, reverse{0};
        std::vector<uint32_t> centres;  // on the unitig forward strand
    };
    std::unordered_map<NodeId, Ballot> ballots;
    for (const Piece& piece : lifted) {
        const bool contig_forward = node_reverse == piece.reverse;  // contig runs along the layout
        lift.contigs.push_back({piece.contig, piece.begin, piece.end, !contig_forward});
        const std::vector<Placement>& reads = sample.contig_reads.at(piece.contig);
        const uint32_t from = piece.begin > sample.longest ? piece.begin - sample.longest : 0;
        auto it = std::lower_bound(reads.begin(), reads.end(), from, [](const Placement& read, uint32_t position) { return read.begin < position; });
        for (; it != reads.end() && it->begin < piece.end; ++it) {
            if (it->end <= piece.begin) continue;
            const bool read_forward = contig_forward != it->reverse;
            for (const Placement& unitig : sample.read_unitigs[it->id]) {
                Ballot& ballot = ballots[NodeId(unitig.id)];
                ++(read_forward != unitig.reverse ? ballot.forward : ballot.reverse);
                ballot.centres.push_back((unitig.begin + unitig.end) / 2);
            }
        }
    }

    // ------------------------------------------ 4. Keep Unitigs with Enough Votes ------------------------------------------
    uint32_t best = 0;
    for (const auto& item : ballots) best = std::max(best, item.second.forward + item.second.reverse);
    for (auto& [unitig, ballot] : ballots) {
        const uint32_t votes = ballot.forward + ballot.reverse;
        if (votes < options_.min_reads && votes < best) continue;
        std::nth_element(ballot.centres.begin(), ballot.centres.begin() + ballot.centres.size() / 2, ballot.centres.end());
        const uint32_t centre = std::min(ballot.centres[ballot.centres.size() / 2], sample.unitigs.node_length(unitig));
        const bool reverse = ballot.reverse > ballot.forward;
        lift.unitigs.push_back({Vertex(unitig, reverse), reverse ? sample.unitigs.node_length(unitig) - centre : centre});
    }
    std::sort(lift.unitigs.begin(), lift.unitigs.end(), [](const AnchorUnitig& a, const AnchorUnitig& b) { return a.vertex < b.vertex; });
    return lift;
}

// anchors on utg -> walks from left to right anchor -> reads on those walks (contig reads if not connected)
GfaMsReads::Walk GfaMsReads::walk_(const Region& region, size_t index, const Sample& sample, uint8_t hap) const {
    // ------------------------------------------ 1. Lift Both Anchors to Unitigs ------------------------------------------
    Walk walk;
    if (!region.reads_left.open()) walk.left = lift_(region.reads_left, sample, hap);
    if (!region.reads_right.open()) walk.right = lift_(region.reads_right, sample, hap);
    if (walk.left.unitigs.empty() || walk.right.unitigs.empty()) {
        walk.status = "unmapped";
        add_contig_reads_(region, index, sample, hap, walk);
        return walk;
    }

    // ------------------------------------------ 2. Shortest Walk from Left to Right Anchor ------------------------------------------
    const auto length = [&](Vertex vertex) { return static_cast<int64_t>(sample.unitigs.node_length(vertex.node())); };
    std::vector<AnchorUnitig> reversed;
    for (const AnchorUnitig& unitig : walk.right.unitigs) {
        reversed.push_back({unitig.vertex.flip(), static_cast<uint32_t>(length(unitig.vertex)) - unitig.head});
    }
    const int64_t slack = static_cast<int64_t>(options_.slack);
    int64_t limit = region.reads_right.layout_bp - region.reads_left.layout_bp + slack;
    std::unordered_map<Vertex, int64_t> forward = reach_(sample.unitigs, walk.left.unitigs, limit);

    walk.shortest = INT64_MAX;
    for (const AnchorUnitig& unitig : walk.right.unitigs) {
        const auto found = forward.find(unitig.vertex);
        if (found != forward.end()) walk.shortest = std::min(walk.shortest, found->second + unitig.head);
    }
    if (walk.shortest == INT64_MAX) {
        walk.status = "open";
        add_contig_reads_(region, index, sample, hap, walk);
        return walk;
    }
    walk.status = "spanned";

    // ------------------------------------------ 3. Unitigs on Walks at Most --slack Longer ------------------------------------------
    if (walk.shortest + slack > limit) forward = reach_(sample.unitigs, walk.left.unitigs, walk.shortest + slack);
    limit = walk.shortest + slack;
    const std::unordered_map<Vertex, int64_t> backward = reach_(sample.unitigs, reversed, limit);
    const auto through = [&](Vertex vertex, int64_t bp) {
        const auto back = backward.find(vertex.flip());
        return back == backward.end() ? INT64_MAX : bp + length(vertex) + back->second;
    };

    // ------------------------------------------ 4. Reads Between the Two Anchors ------------------------------------------
    for (const auto& [vertex, bp] : forward) {
        if (through(vertex, bp) > limit) continue;
        const NodeId unitig = vertex.node();
        const int64_t len = length(vertex), back = backward.at(vertex.flip());
        walk.unitigs.push_back(unitig);
        for (const Placement& read : sample.unitig_reads[unitig]) {
            const int64_t begin = vertex.is_reverse() ? len - read.end : read.begin;  // on the walked strand
            const int64_t end = vertex.is_reverse() ? len - read.begin : read.end;
            if (bp + end > 0 && back + len - begin > 0) walk.reads.push_back(read.id);
        }
    }
    const auto sort_unique = [](auto& ids) { std::sort(ids.begin(), ids.end()); ids.erase(std::unique(ids.begin(), ids.end()), ids.end()); };
    sort_unique(walk.unitigs);
    sort_unique(walk.reads);
    return walk;
}

// Dijkstra: anchor points -> bp to the start of every unitig within limit
std::unordered_map<Vertex, int64_t> GfaMsReads::reach_(const GfaGraph& unitigs, const std::vector<AnchorUnitig>& starts, int64_t limit) {
    // ------------------------------------------ 1. Start from the Anchor Points ------------------------------------------
    using Item = std::pair<int64_t, Vertex>;  // bp walked, oriented unitig
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
    std::unordered_map<Vertex, int64_t> distance;
    const auto relax = [&](Vertex vertex, int64_t bp) {
        if (bp > limit) return;
        const auto found = distance.find(vertex);
        if (found != distance.end() && found->second <= bp) return;
        distance[vertex] = bp;
        queue.emplace(bp, vertex);
    };
    for (const AnchorUnitig& start : starts) relax(start.vertex, -static_cast<int64_t>(start.head));

    // ------------------------------------------ 2. Always Extend the Nearest Unitig ------------------------------------------
    while (!queue.empty()) {
        const auto [bp, vertex] = queue.top();
        queue.pop();
        if (bp > distance[vertex]) continue;
        for (const GfaArc& arc : unitigs.out_arcs(vertex)) {
            relax(arc.target, bp + arc.lv);  // source length minus the overlap
        }
    }
    return distance;
}

// fallback when the utg walk fails: haplotype ctg between the anchors -> reads on it
void GfaMsReads::add_contig_reads_(const Region& region, size_t index, const Sample& sample, uint8_t hap, Walk& walk) const {
    // ------------------------------------------ 1. Cut Contigs at the Lifted Anchors ------------------------------------------
    std::unordered_map<std::string, ContigWindow> parts;
    const auto cut = [&](const ContigWindow& window, bool left) {
        const auto found = fragment_of_.find(window.contig);
        const Fragment* fragment = found == fragment_of_.end() ? nullptr : &fragments_[found->second];
        const ContigRange whole = fragment ? path_to_contig_range(paths_[fragment->path_id], 0, fragment->length) : ContigRange{0, UINT32_MAX, false};
        const uint32_t begin = static_cast<uint32_t>(whole.begin), end = static_cast<uint32_t>(whole.end);
        ContigWindow& part = parts.try_emplace(window.contig, ContigWindow{window.contig, begin, end, window.reverse}).first->second;
        if (left != window.reverse) part.begin = std::max(part.begin, window.begin);  // the region follows the left anchor
        else part.end = std::min(part.end, window.end);                               // and precedes the right one
    };
    for (const ContigWindow& window : walk.left.contigs) cut(window, true);
    for (const ContigWindow& window : walk.right.contigs) cut(window, false);

    // ------------------------------------------ 2. Add Contigs Lying Between the Anchors ------------------------------------------
    const int64_t flank = static_cast<int64_t>(options_.flank);
    const int64_t layout_begin = region.reads_left.open() ? region.layout_begin - flank : region.reads_left.layout_bp;
    const int64_t layout_end = region.reads_right.open() ? region.layout_end + flank : region.reads_right.layout_bp;
    for (const Fragment& fragment : fragments_) {
        if (!fragment.eligible || fragment.hap != hap || fragment.component != region.component || fragment.sample != samples_[index]) continue;
        const int64_t from_path_bp = std::max<int64_t>(0, layout_begin - fragment.layout_start);
        const int64_t to_path_bp = std::min<int64_t>(static_cast<int64_t>(fragment.length), layout_end - fragment.layout_start);
        if (from_path_bp >= to_path_bp) continue;
        const ContigRange part = fragment.layout_to_contig_range(paths_[fragment.path_id], from_path_bp, to_path_bp);
        const std::string& name = paths_[fragment.path_id].name;
        parts.try_emplace(name, ContigWindow{name, static_cast<uint32_t>(part.begin), static_cast<uint32_t>(part.end), fragment.reverse});  // an anchor cut takes precedence
    }

    // ------------------------------------------ 3. Reads on the Contig Parts ------------------------------------------
    for (const auto& item : parts) {
        const ContigWindow& part = item.second;
        const auto found = sample.contig_reads.find(part.contig);
        if (part.begin >= part.end || found == sample.contig_reads.end()) continue;
        walk.parts.push_back(part);
        const std::vector<Placement>& reads = found->second;
        const uint32_t from = part.begin > sample.longest ? part.begin - sample.longest : 0;
        auto it = std::lower_bound(reads.begin(), reads.end(), from, [](const Placement& read, uint32_t position) { return read.begin < position; });
        for (; it != reads.end() && it->begin < part.end; ++it) {
            if (it->end > part.begin) walk.reads.push_back(it->id);
        }
    }
    std::sort(walk.parts.begin(), walk.parts.end(), [](const ContigWindow& a, const ContigWindow& b) { return a.contig < b.contig; });
    std::sort(walk.reads.begin(), walk.reads.end());
    walk.reads.erase(std::unique(walk.reads.begin(), walk.reads.end()), walk.reads.end());
}


// ================================================= Output =================================================
// A row per haplotype of each region, from where it begins on the first contig to where it ends on the last; a low-confidence haplotype on one contig has a row per stretch
void GfaMsReads::save_regions_() const {
    static const char* type_names[] = {"normal", "gap", "lowconf", "gap,lowconf"};  // by GAP | LOWCONF
    const auto contig_point = [&](uint32_t contig, uint64_t layout_bp, bool end) {  // "contig:bp+" on the original contig, as reads.map counts; an end in edited sequence goes past it
        const Fragment& fragment = fragments_[contig];
        const GfaPath& path = paths_[fragment.path_id];
        const ContigRange point = fragment.layout_to_contig_range(path, layout_bp, layout_bp);
        return original_contig(path) + ':' + std::to_string(end != fragment.reverse ? point.end : point.begin) + (fragment.reverse ? '-' : '+');
    };
    SAVE out(options_.prefix + ".msreads.regions.tsv");
    out.save("region\tcomponent\tlayout_beg\tlayout_end\tleft_anchor\tright_anchor\tspan_bp\tcomplete\tsample\thap\ttype\tleft\tright\n");
    for (size_t i = 0; i < regions_.size(); ++i) {
        const Region& region = regions_[i];
        const std::string span = region.reads_left.open() || region.reads_right.open() ? "." : std::to_string(region.reads_right.layout_bp - region.reads_left.layout_bp);
        const std::string key = std::to_string(i + 1) + '\t' + std::to_string(region.component) + '\t' + std::to_string(region.layout_begin) + '\t' +
            std::to_string(region.layout_end) + '\t' + anchor_name_(region.reads_left) + '\t' + anchor_name_(region.reads_right) + '\t' + span + '\t' + join(region.complete) + '\t';
        for (const auto& [haplotype, ends] : region.contigs) {
            const auto cause = region.causes.find(haplotype);
            const std::string row = key + haplotype.first + '\t' + std::to_string(haplotype.second) + '\t' + type_names[cause == region.causes.end() ? 0 : cause->second] + '\t';
            const auto stretches = region.stretch_path_bp.find(ends.first);
            if (cause != region.causes.end() && cause->second == LOWCONF && ends.first == ends.second && stretches != region.stretch_path_bp.end()) {  // msfix replaces each stretch alone
                for (const auto& [begin_path_bp, end_path_bp] : stretches->second) out.save(row + contig_point(ends.first, begin_path_bp, false) + '\t' + contig_point(ends.first, end_path_bp, true) + '\n');
                continue;
            }
            out.save(row + contig_point(ends.first, region_path_bp_(ends.first, region, false), false) + '\t' + contig_point(ends.second, region_path_bp_(ends.second, region, true), true) + '\n');
        }
    }
}

void GfaMsReads::save_walk_(Tables& tables, size_t region, size_t index, uint8_t hap, const Sample& sample, const Walk& walk) const {
    const std::string key = std::to_string(region + 1) + '\t' + samples_[index] + '\t' + std::to_string(hap) + '\t';
    const auto windows = [&](const std::vector<ContigWindow>& items) {  // on the original contigs
        std::vector<std::string> text;
        for (const ContigWindow& item : items) {
            const auto found = fragment_of_.find(item.contig);
            const std::string& contig = found == fragment_of_.end() ? item.contig : original_contig(paths_[fragments_[found->second].path_id]);
            text.push_back(contig + ':' + std::to_string(item.begin) + '-' + std::to_string(item.end) + (item.reverse ? '-' : '+'));
        }
        return join(text);
    };
    const auto unitig_names = [&](const Lift& lift) {
        std::vector<std::string> names;
        for (const AnchorUnitig& unitig : lift.unitigs) {
            names.push_back(sample.unitigs.vertex_name(unitig.vertex));
        }
        return join(names);
    };

    uint64_t bp = 0;
    for (NodeId unitig : walk.unitigs) {
        bp += sample.unitigs.node_length(unitig);
        tables.unitigs.save(key + sample.unitigs.node_name(unitig) + '\t' + std::to_string(sample.unitigs.node_length(unitig)) + '\n');
    }
    const bool spanned = walk.status == "spanned";
    tables.samples.save(
        key + walk.status + '\t' + (spanned ? "utg" : "ctg") + '\t' + (spanned ? std::to_string(walk.shortest) : ".") + '\t' +
        windows(walk.left.contigs) + '\t' + windows(walk.right.contigs) + '\t' + unitig_names(walk.left) + '\t' + unitig_names(walk.right) + '\t' +
        std::to_string(walk.unitigs.size()) + '\t' + std::to_string(bp) + '\t' + windows(walk.parts) + '\t' + std::to_string(walk.reads.size()) + '\n'
    );
}

std::string GfaMsReads::anchor_name_(const Anchor& anchor) const {
    if (anchor.open()) return ".";
    return vertex_name(anchor.vertex);
}

// Where a region begins (or ends) on a contig, in path bp: next to the nearest anchor, past the other on an open side, or the contig end
uint64_t GfaMsReads::region_path_bp_(uint32_t contig, const Region& region, bool end) const {
    const Fragment& fragment = fragments_[contig];
    const Anchor& anchor = end ? region.near_right : region.near_left;
    const Anchor& other = end ? region.near_left : region.near_right;
    const uint32_t anchor_index = anchor.open() ? UINT32_MAX : fragment.index_of(anchor.vertex);
    const uint32_t other_index = other.open() ? UINT32_MAX : fragment.index_of(other.vertex);
    if (anchor_index != UINT32_MAX) return fragment.path_bp[end ? anchor_index : anchor_index + 1];  // before the right anchor, after the left one
    if (!anchor.open() || other_index == UINT32_MAX) return end ? fragment.length : 0;
    const uint64_t reach_bp = static_cast<uint64_t>(end ? region.layout_end - other.layout_bp - 1 : other.layout_bp - region.layout_begin);  // as many bp past the other anchor as the region reaches
    return end ? std::min(fragment.length, fragment.path_bp[other_index + 1] + reach_bp) : fragment.path_bp[other_index] - std::min(fragment.path_bp[other_index], reach_bp);
}
