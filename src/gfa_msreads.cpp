#include "gfa_msreads.hpp"
#include "gfa_name.hpp"
#include "gfa_name_check.hpp"

#include "../include/ThreadPool.hpp"
#include "logger.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <future>
#include <map>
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
    // ------------------------------------------ 1. Find Loci ------------------------------------------
    find_loci_();
    save_loci_();

    // ------------------------------------------ 2. Loci Needing a Co-Assembly ------------------------------------------
    // A complete sample fills the others, so only the loci without one need reads
    std::vector<size_t> needed;
    for (size_t i = 0; i < loci_.size(); ++i) {
        if (loci_[i].complete.empty()) needed.push_back(i);
    }

    // ------------------------------------------ 3. Open Output Tables ------------------------------------------
    Tables tables{
        SAVE(options_.prefix + ".msreads.samples.tsv"),
        SAVE(options_.prefix + ".msreads.unitigs.tsv"),
        SAVE(options_.prefix + ".msreads.reads.tsv")
    };
    tables.samples.save("locus\tsample\thap\tstatus\tsource\twalk_bp\tleft_contigs\tright_contigs\tleft_unitigs\tright_unitigs\tunitigs\tunitig_bp\tcontig_parts\treads\n");
    tables.unitigs.save("locus\tsample\thap\tunitig\tlength\n");
    tables.reads.save("locus\tsample\tread\tsource\n");
    if (needed.empty()) {
        log_stream() << (loci_.empty() ? "No gap or low-confidence region found.\n\n" : "No locus needs a co-assembly.\n\n");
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
    size_t total_reads = 0;
    for (size_t index = 0; index < samples_.size(); ++index) {
        Sample sample;
        load_reads_from_utg_(index, sample);

        // ---------------------------- 5.1 Walk Every Locus Needing Reads (hap1 + hap2) in Parallel ----------------------------
        ThreadPool pool(options_.threads);
        std::vector<std::future<std::array<Walk, 2>>> futures;
        futures.reserve(needed.size());
        for (size_t locus : needed) {
            futures.push_back(pool.submit([&, locus] { return std::array<Walk, 2>{walk_(loci_[locus], index, sample, 1), walk_(loci_[locus], index, sample, 2)}; }));
        }

        // ---------------------------- 5.2 Save Walks and Reads in Locus Order ----------------------------
        uint8_t used = 0;  // sources of the reads: 1 = unitig walk, 2 = contigs
        size_t collected = 0;
        for (size_t k = 0; k < needed.size(); ++k) {
            const size_t locus = needed[k];
            const std::array<Walk, 2> walks = futures[k].get();
            std::map<uint32_t, uint8_t> reads;  // read -> sources: 1 = unitig walk, 2 = contigs
            for (uint8_t hap = 1; hap <= 2; ++hap) {
                const Walk& walk = walks[hap - 1];
                save_walk_(tables, locus, index, hap, sample, walk);
                for (uint32_t read : walk.reads) reads[read] |= walk.status == "spanned" ? 1 : 2;
            }

            // Both haplotypes are pooled for the re-assembly
            for (const auto& [read, sources] : reads) {
                tables.reads.save(std::to_string(locus + 1) + '\t' + samples_[index] + '\t' + sample.read_names[read] + '\t' + source_names[sources] + '\n');
                used |= sources;
            }
            collected += reads.size();
        }
        pool.stop();

        log_stream() << "  - Reads collected: " << collected << (used ? std::string(" (from ") + source_names[used] + ')' : "") << "\n\n";
        total_reads += collected;
    }

    // ------------------------------------------ 6. Summary ------------------------------------------
    log_stream() << "msreads summary:\n";
    log_stream() << "  - Loci: " << loci_.size() << " (" << needed.size() << " need a co-assembly)\n";
    log_stream() << "  - Reads collected: " << total_reads << '\n';
    log_stream() << "  - Outputs: " << options_.prefix << ".msreads.{loci,samples,unitigs,reads}.tsv\n\n";
}


// ================================================= Loci =================================================
void GfaMsReads::find_loci_() {
    log_stream() << "Finding gaps and low-confidence regions on the collapsed graph ...\n\n";

    // ------------------------------------------ 1. Prepare Layout Information ------------------------------------------
    build_fragments_();  // Build the list of fragments, functions from GfaGapfill
    build_graph_order_();  // Build the order of the graph, functions from GfaGapfill
    move_haploid_contigs_();  // Move each haploid chromosome split over two haplotypes onto one, functions from GfaGapfill
    samples_ = options_.input.sampleNames;
    for (uint32_t i = 0; i < fragments_.size(); ++i) fragment_of_.emplace(paths_[fragments_[i].path_id].name, i);

    std::unordered_set<std::string> present;
    for (const Fragment& fragment : fragments_) present.insert(fragment.sample);
    for (const std::string& name : samples_) {
        if (!present.count(name)) warning_stream() << "  ! Sample " << name << " has no contig path in the graph\n";
    }

    // ------------------------------------------ 2. Index Support ------------------------------------------
    index_support_();  // Used to construct the support_ and shared_ vectors

    // ------------------------------------------ 3. Scan Layout for Gaps and Low-Confidence Windows ------------------------------------------
    log_stream() << "Scanning contig layouts for gaps and low-confidence windows ...\n";
    const auto layout_end = [](const Fragment& fragment) { return fragment.layout_start + static_cast<int64_t>(fragment.length); };
    const Fragment* last[3] = {};  // contig of each haplotype reaching furthest along the layout
    size_t gaps = 0;
    for (size_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (i > 0 && (fragment.sample != fragments_[i - 1].sample || fragment.component != fragments_[i - 1].component)) {
            last[1] = last[2] = nullptr;
        }
        if (!fragment.eligible || fragment.hap < 1 || fragment.hap > 2) continue;
        add_lowconf_(fragment);
        const Fragment*& previous = last[fragment.hap];
        if (previous && layout_end(fragment) <= layout_end(*previous)) continue;  // contained in the previous contig: no junction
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
    for (const Locus& locus : loci_) {
        if (locus.causes.begin()->second == GAP) gap_spans[locus.component].emplace_back(locus.begin, locus.end);
    }
    std::erase_if(loci_, [&](const Locus& locus) {
        const auto found = gap_spans.find(locus.component);
        return locus.causes.begin()->second == LOWCONF && found != gap_spans.end() &&
               std::any_of(found->second.begin(), found->second.end(), [&](const auto& gap) { return gap.first <= locus.end && locus.begin <= gap.second; });
    });
    log_stream() << "  - Low-confidence intervals away from gaps: " << loci_.size() - gaps << '\n';

    // ------------------------------------------ 5. Merge Loci ------------------------------------------
    merge_loci_();
    log_stream() << "  - Loci after merging overlaps: " << loci_.size() << "\n\n";

    // ------------------------------------------ 6. Anchor Loci and Find Complete Samples ------------------------------------------
    // A locus a sample crosses whole keeps its nearest anchors; the others reach --flank out and join the loci they cross
    anchor_loci_(false);
    place_haplotypes_();
    for (size_t count = 0; count != loci_.size();) {  // a joined locus reaches --flank again from its new ends
        count = loci_.size();
        anchor_loci_(true);
        place_haplotypes_();
    }
    const size_t complete = std::count_if(loci_.begin(), loci_.end(), [](const Locus& locus) { return !locus.complete.empty(); });
    const size_t anchored = std::count_if(loci_.begin(), loci_.end(), [](const Locus& locus) { return !locus.left.open() && !locus.right.open(); });
    log_stream() << "Summarizing the loci ...\n";
    log_stream() << "  - Loci: " << loci_.size() << '\n';
    log_stream() << "  - With a complete sample, no reads needed: " << complete << '\n';
    log_stream() << "  - Needing reads for a co-assembly: " << loci_.size() - complete << '\n';
    log_stream() << "  - Anchored on both sides: " << anchored << "\n\n";
}

void GfaMsReads::index_support_() {
    // ------------------------------------------ 1. Record Haplotypes of Components and Nodes ------------------------------------------
    for (const Fragment& fragment : fragments_) {
        const auto found = source_ids_.find(fragment.sample + ".hap" + std::to_string(fragment.hap));
        if (found == source_ids_.end() || fragment.component == UINT32_MAX) continue;
        const uint32_t source = found->second;
        if (fragment.eligible) component_haps_[fragment.component].push_back(source);  // To record the haplotypes of each component (need to large than --min_contig)
        for (uint32_t vertex : fragment.vertices) {
            std::vector<uint32_t>& ids = nodes_[Vertex::get_segment_id(vertex)].sample_ids;
            const auto pos = std::lower_bound(ids.begin(), ids.end(), source);
            if (pos == ids.end() || *pos != source) ids.insert(pos, source);
        }
    }
    // ------------------------------------------ 2. Deduplicate Component Haplotypes ------------------------------------------
    for (auto& item : component_haps_) {
        std::sort(item.second.begin(), item.second.end());
        item.second.erase(std::unique(item.second.begin(), item.second.end()), item.second.end());
    }

    // ------------------------------------------ 3. Score Every Node ------------------------------------------
    support_.assign(nodes_.size(), 0);
    shared_.assign(nodes_.size(), 0);
    for (uint32_t segment = 0; segment < nodes_.size(); ++segment) {
        const auto found = component_haps_.find(segment_component(segment));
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
        shared_[segment] = support == haps.size() && nodes_[segment].length >= options_.min_node;
    }
}

// Haplotypes a node needs to be trusted, the automatic rule of gapfill --misasm_haps. 0 disables the component.
uint32_t GfaMsReads::min_support_(uint32_t component) const {
    if (options_.min_haps > 0) return options_.min_haps;
    const auto found = component_haps_.find(component);
    const size_t total = found == component_haps_.end() ? 0 : found->second.size();
    if (total <= 2) return 0;
    return total <= 4 ? 2 : 3;
}

// The junction between two contigs of one haplotype: the gap between them, or their overlap.
void GfaMsReads::add_gap_(const Fragment& left, const Fragment& right) {
    const int64_t left_end = left.layout_start + static_cast<int64_t>(left.length);
    const int64_t begin = std::min(left_end, right.layout_start);
    const int64_t end = std::max(left_end, right.layout_start);
    Locus locus{left.component, begin, end};
    locus.causes[{left.sample, left.hap}] = GAP;
    loci_.push_back(std::move(locus));
}

// Slide a --win window by --step along the contig and flag it when untrusted nodes (fewer than --min_haps
// haplotypes) cover --frac of it. Overlapping flagged windows form one interval, trimmed to its outermost
// untrusted nodes.
void GfaMsReads::add_lowconf_(const Fragment& fragment) {
    // ------------------------------------------ 1. Trust Threshold ------------------------------------------
    const uint32_t min_haps = min_support_(fragment.component);
    const uint32_t count = static_cast<uint32_t>(fragment.vertices.size());
    if (min_haps == 0 || count == 0) return;

    // ------------------------------------------ 2. Prefix Sum of Untrusted bp ------------------------------------------
    const std::vector<uint64_t>& path_bp = fragment.path_bp;
    std::vector<uint64_t> low_bp(count + 1, 0);  // untrusted bp before each node, aligned with path_bp
    for (uint32_t i = 0; i < count; ++i) {
        const uint32_t segment = Vertex::get_segment_id(fragment.vertices[i]);
        low_bp[i + 1] = low_bp[i] + (support_[segment] < min_haps ? nodes_[segment].length : 0);
    }
    if (low_bp[count] == 0) return;

    // ------------------------------------------ 3. Helpers ------------------------------------------
    const auto untrusted = [&](uint32_t node) { return low_bp[node + 1] > low_bp[node]; };
    const auto node_at = [&](uint64_t position) {
        return static_cast<uint32_t>(std::upper_bound(path_bp.begin(), path_bp.end(), position) - path_bp.begin() - 1);
    };
    const auto low_before = [&](uint64_t position) {  // untrusted bp in [0, position)
        if (position >= fragment.length) return low_bp[count];
        const uint32_t node = node_at(position);
        return low_bp[node] + (untrusted(node) ? position - path_bp[node] : 0);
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

    // ------------------------------------------ 5. Trim Runs to Untrusted Nodes ------------------------------------------
    for (const auto& [begin, end] : runs) {
        uint32_t first = node_at(begin), last = node_at(end - 1);
        while (first <= last && !untrusted(first)) ++first;
        while (last > first && !untrusted(last)) --last;
        if (first > last) continue;
        const int64_t layout_begin = fragment.layout_start + static_cast<int64_t>(path_bp[first]);
        const int64_t layout_end = fragment.layout_start + static_cast<int64_t>(path_bp[last + 1]);
        Locus locus{fragment.component, layout_begin, layout_end};
        locus.causes[{fragment.sample, fragment.hap}] = LOWCONF;
        loci_.push_back(std::move(locus));
    }
}

// The loci become one, with the outer anchor on each side (an open side stays open).
void GfaMsReads::absorb_(Locus& into, const Locus& from) {
    into.begin = std::min(into.begin, from.begin);
    into.end = std::max(into.end, from.end);
    for (const auto& [haplotype, cause] : from.causes) into.causes[haplotype] |= cause;
    if (from.left.open() || (!into.left.open() && from.left.position < into.left.position)) into.left = from.left;
    if (from.right.open() || (!into.right.open() && from.right.position > into.right.position)) into.right = from.right;
}

// Intervals of any sample that overlap on the layout describe one region: they become one locus.
void GfaMsReads::merge_loci_() {
    std::sort(loci_.begin(), loci_.end(), [](const Locus& a, const Locus& b) {
        return std::tie(a.component, a.begin, a.end) < std::tie(b.component, b.begin, b.end);
    });
    std::vector<Locus> merged;
    for (Locus& locus : loci_) {
        if (!merged.empty() && merged.back().component == locus.component && locus.begin <= merged.back().end) absorb_(merged.back(), locus);
        else merged.push_back(std::move(locus));
    }
    loci_ = std::move(merged);
}

// Anchors each locus on its nearest shared nodes, or with extend --flank of shared sequence out; crossing loci join
void GfaMsReads::anchor_loci_(bool extend) {
    log_stream() << (extend ? "Extending the anchors of the loci without a complete sample by --flank ...\n" : "Anchoring loci on the nearest nodes shared by every haplotype ...\n");

    // ------------------------------------------ 1. Shared Nodes Along the Layout ------------------------------------------
    struct SharedNode {
        int64_t begin, end;  // layout span
        uint32_t vertex;
    };
    std::unordered_map<uint32_t, std::vector<SharedNode>> shared_nodes;  // component -> shared nodes
    std::vector<uint32_t> slot(nodes_.size(), 0), weight(nodes_.size(), 0);  // node -> index, nodes of the placing contig
    for (const Fragment& fragment : fragments_) {
        if (!fragment.eligible || fragment.hap < 1 || fragment.hap > 2) continue;
        std::vector<SharedNode>& shared = shared_nodes[fragment.component];
        const uint32_t count = static_cast<uint32_t>(fragment.vertices.size());
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t segment = Vertex::get_segment_id(fragment.vertices[i]);
            if (!shared_[segment] || weight[segment] >= count) continue;
            const int64_t begin = fragment.layout_start + static_cast<int64_t>(fragment.path_bp[i]);
            const SharedNode node{begin, begin + static_cast<int64_t>(nodes_[segment].length), fragment.vertices[i]};
            if (weight[segment] == 0) {
                slot[segment] = static_cast<uint32_t>(shared.size());
                shared.push_back(node);
            } else {
                shared[slot[segment]] = node;
            }
            weight[segment] = count;
        }
    }
    for (auto& item : shared_nodes) {
        std::sort(item.second.begin(), item.second.end(), [](const SharedNode& a, const SharedNode& b) {
            return std::tie(a.begin, a.end, a.vertex) < std::tie(b.begin, b.end, b.vertex);
        });
    }

    // ------------------------------------------ 2. Walk Outward One Flank ------------------------------------------
    // flank bp of shared nodes, or as many as there are; 1 takes the nearest one
    const uint64_t flank = extend ? options_.flank : 1;
    const auto anchor_beyond = [&](const std::vector<SharedNode>& shared, size_t index, bool leftward) {
        uint64_t trusted = 0;
        const SharedNode* farthest = nullptr;
        for (; index < shared.size(); index += leftward ? -1 : 1) {
            const SharedNode& node = shared[index];
            farthest = &node;
            const uint64_t length = static_cast<uint64_t>(node.end - node.begin);
            if (trusted + length < flank) {
                trusted += length;
                continue;
            }
            const int64_t inside = static_cast<int64_t>(flank - trusted);
            const int64_t point = leftward ? node.end - inside : node.begin + inside - 1;
            return Anchor{node.vertex, static_cast<uint32_t>(point - node.begin), point};
        }
        if (!farthest) return Anchor{};  // no shared node on this side
        const int64_t point = leftward ? farthest->begin : farthest->end - 1;  // the outer end of the farthest one
        return Anchor{farthest->vertex, static_cast<uint32_t>(point - farthest->begin), point};
    };
    // ------------------------------------------ 3. Place Left and Right Anchors ------------------------------------------
    for (Locus& locus : loci_) {
        const auto found = shared_nodes.find(locus.component);
        if (found == shared_nodes.end() || (extend && !locus.complete.empty())) continue;
        const std::vector<SharedNode>& shared = found->second;

        size_t left = std::upper_bound(shared.begin(), shared.end(), locus.begin,
            [](int64_t position, const SharedNode& node) { return position < node.begin; }) - shared.begin();
        while (left > 0 && shared[left - 1].end > locus.begin) --left;  // skip nodes reaching into the locus
        if (left > 0) locus.left = anchor_beyond(shared, left - 1, true);

        const size_t right = std::lower_bound(shared.begin(), shared.end(), locus.end,
            [](const SharedNode& node, int64_t position) { return node.begin < position; }) - shared.begin();
        if (right < shared.size()) locus.right = anchor_beyond(shared, right, false);
    }

    // ------------------------------------------ 4. Join Loci with Crossing Anchors ------------------------------------------
    const auto from = [](const Locus& locus) { return locus.left.open() ? INT64_MIN : locus.left.position; };
    const auto to = [](const Locus& locus) { return locus.right.open() ? INT64_MAX : locus.right.position; };
    std::sort(loci_.begin(), loci_.end(), [&](const Locus& a, const Locus& b) {
        return std::make_tuple(a.component, from(a), a.begin) < std::make_tuple(b.component, from(b), b.begin);
    });
    std::vector<Locus> merged;
    for (Locus& locus : loci_) {
        if (!merged.empty() && merged.back().component == locus.component && from(locus) <= to(merged.back())) absorb_(merged.back(), locus);
        else merged.push_back(std::move(locus));
    }
    loci_ = std::move(merged);
    log_stream() << "  - Loci after joining crossing anchors: " << loci_.size() << "\n\n";
}

// The first and last contig of each haplotype across each locus, and the samples crossing it whole on one contig, both haplotypes (one on a haploid chromosome)
void GfaMsReads::place_haplotypes_() {
    const auto layout_end = [](const Fragment& fragment) { return fragment.layout_start + static_cast<int64_t>(fragment.length); };
    const auto crosses = [&](const Fragment& fragment, const Locus& locus) {  // as msfix places a haplotype: from anchor to anchor, or to the contig end on an open side
        if (locus.begin < fragment.layout_start || locus.end > layout_end(fragment)) return false;
        const auto index = [&](const Anchor& anchor) -> int64_t {  // position of the anchor on the contig, -1 when absent
            const auto it = std::lower_bound(fragment.vertex_index.begin(), fragment.vertex_index.end(), std::make_pair(anchor.vertex, 0u));
            return it != fragment.vertex_index.end() && it->first == anchor.vertex ? static_cast<int64_t>(it->second) : -1;
        };
        const int64_t first = locus.left.open() ? 0 : index(locus.left), last = locus.right.open() ? static_cast<int64_t>(fragment.vertices.size()) - 1 : index(locus.right);
        if (first < 0 || last < first) return false;
        const auto bp = [&](int64_t position) { return static_cast<uint64_t>(std::clamp<int64_t>(position - fragment.layout_start, 0, fragment.length)); };
        return (locus.left.open() || fragment.path_bp[first + 1] <= bp(locus.begin)) && (locus.right.open() || bp(locus.end) <= fragment.path_bp[last]);  // anchors outside the locus
    };
    std::unordered_map<uint32_t, std::vector<uint32_t>> contigs;  // component -> its contigs
    std::map<std::pair<uint32_t, std::string>, uint8_t> sample_haps;  // (component, sample) -> its haplotypes there: hap1 = 1 | hap2 = 2
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (!fragment.eligible || fragment.hap < 1 || fragment.hap > 2) continue;
        contigs[fragment.component].push_back(i);
        sample_haps[{fragment.component, fragment.sample}] |= fragment.hap;
    }

    for (Locus& locus : loci_) {
        locus.contigs.clear();
        locus.complete.clear();
        for (uint32_t contig : contigs[locus.component]) {
            const Fragment& fragment = fragments_[contig];
            if (layout_end(fragment) < locus.begin || fragment.layout_start > locus.end) continue;
            auto& [left, right] = locus.contigs.try_emplace({fragment.sample, fragment.hap}, contig, contig).first->second;
            if (fragment.layout_start < fragments_[left].layout_start) left = contig;
            if (layout_end(fragment) > layout_end(fragments_[right])) right = contig;
        }
        std::map<std::string, uint8_t> whole;  // sample -> haplotypes crossing the locus whole: hap1 = 1 | hap2 = 2, in the order of the rows
        for (const auto& [haplotype, ends] : locus.contigs) {
            const Fragment& contig = fragments_[ends.first];
            if (!locus.causes.count(haplotype) && ends.first == ends.second && crosses(contig, locus)) whole[haplotype.first] |= haplotype.second;
        }
        const bool haploid = haploid_components_.count(locus.component) > 0;
        for (const auto& [sample, haps] : whole) {
            if (haps == (haploid ? sample_haps[{locus.component, sample}] : 3)) locus.complete.push_back(sample);  // both, or on a haploid chromosome those it has (one for a male)
        }
    }
}


// ================================================= Reads =================================================
// The P line name of a contig named in the collapse maps or node names, which keep its name from before the haploid move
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
        log_stream() << "  - " << path << ": " << rows << " records\n";
    }
    std::cerr << '\n';
}

// Load reads from the unitig graph (A-lines).
void GfaMsReads::load_reads_from_utg_(size_t index, Sample& sample) {
    sample.unitigs.load_from_GFA({options_.input.utgFiles[index]});

    // Reads on unitigs from the A-lines
    sample.unitig_reads.assign(sample.unitigs.getNumNodes(), {});
    for (const GfaAlignment& alignment : sample.unitigs.getAlignments()) {
        const auto [item, inserted] = sample.read_ids.try_emplace(gfa_name_check::normalize_name(alignment.read_name), sample.read_names.size());
        if (inserted) {
            sample.read_names.push_back(alignment.read_name);
            sample.read_unitigs.emplace_back();
        }
        const uint32_t read = item->second, unitig = static_cast<uint32_t>(alignment.unitig_node_id);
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
    log_stream() << "  - Reads on contigs: " << placements << " (" << sample.contig_reads.size() << " contigs)\n";
}

// anchor on collapsed graph -> anchor on haplotype ctg -> reads -> anchor on utg
GfaMsReads::Lift GfaMsReads::lift_(const Anchor& anchor, const Sample& sample, uint8_t hap) const {
    Lift lift;
    const uint32_t segment = Vertex::get_segment_id(anchor.vertex);
    const bool node_reverse = Vertex::get_is_reverse(anchor.vertex);
    const std::string& node = nodes_[segment].name;
    const uint32_t length = nodes_[segment].length;

    // ------------------------------------------ 1. Window Around the Anchor ------------------------------------------
    const uint32_t lo = anchor.offset > sample.longest ? anchor.offset - sample.longest : 0;
    const uint32_t hi = static_cast<uint32_t>(std::min<uint64_t>(length, static_cast<uint64_t>(anchor.offset) + sample.longest + 1));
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
    std::unordered_map<uint32_t, Ballot> ballots;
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
                Ballot& ballot = ballots[unitig.id];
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
        const uint32_t centre = std::min(ballot.centres[ballot.centres.size() / 2], sample.unitigs.getNodeLength(unitig));
        const bool reverse = ballot.reverse > ballot.forward;
        lift.unitigs.push_back({Vertex::make_vertex(unitig, reverse), reverse ? sample.unitigs.getNodeLength(unitig) - centre : centre});
    }
    std::sort(lift.unitigs.begin(), lift.unitigs.end(), [](const AnchorUnitig& a, const AnchorUnitig& b) { return a.vertex < b.vertex; });
    return lift;
}

// anchors on utg -> walks from left to right anchor -> reads on those walks (contig reads if not connected)
GfaMsReads::Walk GfaMsReads::walk_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap) const {
    // ------------------------------------------ 1. Lift Both Anchors to Unitigs ------------------------------------------
    Walk walk;
    if (!locus.left.open()) walk.left = lift_(locus.left, sample, hap);
    if (!locus.right.open()) walk.right = lift_(locus.right, sample, hap);
    if (walk.left.unitigs.empty() || walk.right.unitigs.empty()) {
        walk.status = "unmapped";
        add_contig_reads_(locus, index, sample, hap, walk);
        return walk;
    }

    // ------------------------------------------ 2. Shortest Walk from Left to Right Anchor ------------------------------------------
    const auto length = [&](uint32_t vertex) { return static_cast<int64_t>(sample.unitigs.getNodeLength(Vertex::get_segment_id(vertex))); };
    std::vector<AnchorUnitig> reversed;
    for (const AnchorUnitig& unitig : walk.right.unitigs) {
        reversed.push_back({unitig.vertex ^ 1u, static_cast<uint32_t>(length(unitig.vertex)) - unitig.head});
    }
    const int64_t slack = static_cast<int64_t>(options_.slack);
    int64_t limit = locus.right.position - locus.left.position + slack;
    std::unordered_map<uint32_t, int64_t> forward = reach_(sample.unitigs, walk.left.unitigs, limit);

    walk.shortest = INT64_MAX;
    for (const AnchorUnitig& unitig : walk.right.unitigs) {
        const auto found = forward.find(unitig.vertex);
        if (found != forward.end()) walk.shortest = std::min(walk.shortest, found->second + unitig.head);
    }
    if (walk.shortest == INT64_MAX) {
        walk.status = "open";
        add_contig_reads_(locus, index, sample, hap, walk);
        return walk;
    }
    walk.status = "spanned";

    // ------------------------------------------ 3. Unitigs on Walks at Most --slack Longer ------------------------------------------
    if (walk.shortest + slack > limit) forward = reach_(sample.unitigs, walk.left.unitigs, walk.shortest + slack);
    limit = walk.shortest + slack;
    const std::unordered_map<uint32_t, int64_t> backward = reach_(sample.unitigs, reversed, limit);
    const auto through = [&](uint32_t vertex, int64_t bp) {
        const auto back = backward.find(vertex ^ 1u);
        return back == backward.end() ? INT64_MAX : bp + length(vertex) + back->second;
    };

    // ------------------------------------------ 4. Reads Between the Two Anchors ------------------------------------------
    for (const auto& [vertex, bp] : forward) {
        if (through(vertex, bp) > limit) continue;
        const uint32_t unitig = Vertex::get_segment_id(vertex);
        const int64_t len = length(vertex), back = backward.at(vertex ^ 1u);
        walk.unitigs.push_back(unitig);
        for (const Placement& read : sample.unitig_reads[unitig]) {
            const int64_t begin = Vertex::get_is_reverse(vertex) ? len - read.end : read.begin;  // on the walked strand
            const int64_t end = Vertex::get_is_reverse(vertex) ? len - read.begin : read.end;
            if (bp + end > 0 && back + len - begin > 0) walk.reads.push_back(read.id);
        }
    }
    for (std::vector<uint32_t>* ids : {&walk.unitigs, &walk.reads}) {
        std::sort(ids->begin(), ids->end());
        ids->erase(std::unique(ids->begin(), ids->end()), ids->end());
    }
    return walk;
}

// Dijkstra: anchor points -> bp to the start of every unitig within limit
std::unordered_map<uint32_t, int64_t> GfaMsReads::reach_(const GfaGraph& unitigs, const std::vector<AnchorUnitig>& starts, int64_t limit) {
    // ------------------------------------------ 1. Start from the Anchor Points ------------------------------------------
    using Item = std::pair<int64_t, uint32_t>;  // bp walked, oriented unitig
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
    std::unordered_map<uint32_t, int64_t> distance;
    const auto relax = [&](uint32_t vertex, int64_t bp) {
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
        for (const GfaArc* arc : unitigs.getArcsFromVertex(vertex)) {
            relax(arc->get_target_vertex_id(), bp + arc->get_source_segment_len());  // source length minus the overlap
        }
    }
    return distance;
}

// fallback when the utg walk fails: haplotype ctg between the anchors -> reads on it
void GfaMsReads::add_contig_reads_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap, Walk& walk) const {
    // ------------------------------------------ 1. Cut Contigs at the Lifted Anchors ------------------------------------------
    std::unordered_map<std::string, ContigWindow> parts;
    const auto cut = [&](const ContigWindow& window, bool left) {
        const auto found = fragment_of_.find(window.contig);
        const Fragment* fragment = found == fragment_of_.end() ? nullptr : &fragments_[found->second];
        const uint32_t begin = fragment ? static_cast<uint32_t>(fragment->trimmed_bp) : 0, end = fragment ? static_cast<uint32_t>(fragment->trimmed_bp + fragment->length) : UINT32_MAX;
        ContigWindow& part = parts.try_emplace(window.contig, ContigWindow{window.contig, begin, end, window.reverse}).first->second;
        if (left != window.reverse) part.begin = std::max(part.begin, window.begin);  // the locus follows the left anchor
        else part.end = std::min(part.end, window.end);                               // and precedes the right one
    };
    for (const ContigWindow& window : walk.left.contigs) cut(window, true);
    for (const ContigWindow& window : walk.right.contigs) cut(window, false);

    // ------------------------------------------ 2. Add Contigs Lying Between the Anchors ------------------------------------------
    const int64_t flank = static_cast<int64_t>(options_.flank);
    const int64_t begin = locus.left.open() ? locus.begin - flank : locus.left.position;
    const int64_t end = locus.right.open() ? locus.end + flank : locus.right.position;
    for (const Fragment& fragment : fragments_) {
        if (!fragment.eligible || fragment.hap != hap || fragment.component != locus.component || fragment.sample != samples_[index]) continue;
        const int64_t from = std::max<int64_t>(0, begin - fragment.layout_start);
        const int64_t to = std::min<int64_t>(static_cast<int64_t>(fragment.length), end - fragment.layout_start);
        if (from >= to) continue;
        const uint32_t part_begin = static_cast<uint32_t>(fragment.contig_bp(fragment.reverse ? to : from));
        const uint32_t part_end = static_cast<uint32_t>(fragment.contig_bp(fragment.reverse ? from : to));
        const std::string& name = paths_[fragment.path_id].name;
        parts.try_emplace(name, ContigWindow{name, part_begin, part_end, fragment.reverse});  // an anchor cut takes precedence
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
void GfaMsReads::save_loci_() const {
    static const char* type_names[] = {"normal", "gap", "lowconf", "gap,lowconf"};  // by GAP | LOWCONF
    SAVE out(options_.prefix + ".msreads.loci.tsv");
    out.save("locus\tcomponent\tlayout_beg\tlayout_end\tleft_anchor\tright_anchor\tspan_bp\tcomplete\tsample\thap\ttype\tleft\tright\n");
    for (size_t i = 0; i < loci_.size(); ++i) {
        const Locus& locus = loci_[i];
        const std::string span = locus.left.open() || locus.right.open() ? "." : std::to_string(locus.right.position - locus.left.position);
        const std::string key = std::to_string(i + 1) + '\t' + std::to_string(locus.component) + '\t' + std::to_string(locus.begin) + '\t' +
            std::to_string(locus.end) + '\t' + anchor_name_(locus.left) + '\t' + anchor_name_(locus.right) + '\t' + span + '\t' + join(locus.complete) + '\t';
        for (const auto& [haplotype, ends] : locus.contigs) {
            const auto cause = locus.causes.find(haplotype);
            out.save(
                key + haplotype.first + '\t' + std::to_string(haplotype.second) + '\t' + type_names[cause == locus.causes.end() ? 0 : cause->second] + '\t' +
                contig_point_(ends.first, locus.begin) + '\t' + contig_point_(ends.second, locus.end) + '\n'
            );
        }
    }
}

void GfaMsReads::save_walk_(Tables& tables, size_t locus, size_t index, uint8_t hap, const Sample& sample, const Walk& walk) const {
    const std::string key = std::to_string(locus + 1) + '\t' + samples_[index] + '\t' + std::to_string(hap) + '\t';
    const auto windows = [](const std::vector<ContigWindow>& items) {
        std::vector<std::string> text;
        for (const ContigWindow& item : items) text.push_back(item.contig + ':' + std::to_string(item.begin) + '-' + std::to_string(item.end) + (item.reverse ? '-' : '+'));
        return join(text);
    };
    const auto unitig_names = [&](const Lift& lift) {
        std::vector<std::string> names;
        for (const AnchorUnitig& unitig : lift.unitigs) {
            names.push_back(sample.unitigs.getNodeName(Vertex::get_segment_id(unitig.vertex)) + (Vertex::get_is_reverse(unitig.vertex) ? '-' : '+'));
        }
        return join(names);
    };

    uint64_t bp = 0;
    for (uint32_t unitig : walk.unitigs) {
        bp += sample.unitigs.getNodeLength(unitig);
        tables.unitigs.save(key + sample.unitigs.getNodeName(unitig) + '\t' + std::to_string(sample.unitigs.getNodeLength(unitig)) + '\n');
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
    return nodes_[Vertex::get_segment_id(anchor.vertex)].name + (Vertex::get_is_reverse(anchor.vertex) ? '-' : '+');
}

// "contig:position" of a layout coordinate on a contig, with the contig strand along the layout.
std::string GfaMsReads::contig_point_(uint32_t fragment, int64_t position) const {
    const Fragment& contig = fragments_[fragment];
    const int64_t length = static_cast<int64_t>(contig.length);
    const int64_t offset = std::clamp<int64_t>(position - contig.layout_start, 0, length);
    return paths_[contig.path_id].name + ':' + std::to_string(contig.contig_bp(offset)) + (contig.reverse ? '-' : '+');
}
