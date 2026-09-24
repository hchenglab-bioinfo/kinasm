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
#include <unordered_set>

namespace {

GapfillOpts gapfill_options(const MsReadsOpts& options) {
    GapfillOpts base;
    base.min_contig = options.min_contig;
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

// hifiasm contig names carry the haplotype: h1tg/h2tg, or .hap1./.hap2. after renaming. 0 = unknown.
uint8_t contig_hap(const std::string& contig) {
    if (contig.find("h1tg") != std::string::npos || contig.find(".hap1.") != std::string::npos) return 1;
    if (contig.find("h2tg") != std::string::npos || contig.find(".hap2.") != std::string::npos) return 2;
    return 0;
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
    find_loci_();
    save_loci_();

    Tables tables{
        SAVE(options_.prefix + ".msreads.samples.tsv"),
        SAVE(options_.prefix + ".msreads.unitigs.tsv"),
        SAVE(options_.prefix + ".msreads.reads.tsv")
    };
    tables.samples.save("locus\tsample\thap\tstatus\tsource\twalk_bp\tleft_contigs\tright_contigs\tleft_unitigs\tright_unitigs\tunitigs\tunitig_bp\tcontig_parts\treads\n");
    tables.unitigs.save("locus\tsample\thap\tunitig\tlength\n");
    tables.reads.save("locus\tsample\tread\tsource\n");
    if (loci_.empty()) {
        log_stream() << "No gap or low-confidence interval found.\n\n";
        return;
    }

    // <prefix>.reads.map holds the read placements; every other map lifts graph nodes to contigs
    std::vector<std::string> collapse_maps;
    for (const std::string& path : options_.map_files) {
        (MsReadsOpts::is_reads_map(path) ? read_maps_ : collapse_maps).push_back(path);
    }
    maps_.load(collapse_maps);

    // Samples are processed one at a time so only one unitig graph is in memory
    for (size_t index = 0; index < samples_.size(); ++index) {
        Sample sample;
        load_sample_(index, sample);

        ThreadPool pool(options_.threads);
        std::vector<std::future<std::array<Walk, 2>>> futures;
        futures.reserve(loci_.size());
        for (const Locus& locus : loci_) {
            futures.push_back(pool.submit([&] { return std::array<Walk, 2>{walk_(locus, index, sample, 1), walk_(locus, index, sample, 2)}; }));
        }

        std::map<std::string, size_t> statuses;
        size_t collected = 0;
        for (size_t locus = 0; locus < loci_.size(); ++locus) {
            const std::array<Walk, 2> walks = futures[locus].get();
            std::map<uint32_t, uint8_t> reads;  // read -> sources: 1 = unitig walk, 2 = contigs
            for (uint8_t hap = 1; hap <= 2; ++hap) {
                const Walk& walk = walks[hap - 1];
                ++statuses[walk.status];
                save_walk_(tables, locus, index, hap, sample, walk);
                for (uint32_t read : walk.reads) reads[read] |= walk.status == "spanned" ? 1 : 2;
            }

            // Both haplotypes are pooled for the re-assembly
            static const char* source_names[] = {"", "utg", "ctg", "utg,ctg"};
            for (const auto& [read, sources] : reads) {
                tables.reads.save(std::to_string(locus + 1) + '\t' + samples_[index] + '\t' + sample.read_names[read] + '\t' + source_names[sources] + '\n');
            }
            collected += reads.size();
        }
        pool.stop();

        std::string summary;
        for (const auto& item : statuses) summary += ' ' + item.first + '=' + std::to_string(item.second);
        log_stream() << "  - Haplotype walks:" << summary << '\n';
        log_stream() << "  - Reads collected: " << collected << "\n\n";
    }
}


// ================================================= Loci =================================================
void GfaMsReads::find_loci_() {
    log_stream() << "Finding gaps and low-confidence regions on the collapsed graph ...\n\n";

    // ------------------------------------------ 1. Prepare Layout Information ------------------------------------------
    build_fragments_();  // Build the list of fragments, functions from GfaGapfill
    build_graph_order_();  // Build the order of the graph, functions from GfaGapfill
    samples_ = options_.input.sampleNames;
    for (uint32_t i = 0; i < fragments_.size(); ++i) fragment_of_.emplace(paths_[fragments_[i].path_id].name, i);

    std::unordered_set<std::string> present;
    for (const Fragment& fragment : fragments_) present.insert(fragment.sample);
    for (const std::string& name : samples_) {
        if (!present.count(name)) warning_stream() << "  ! Sample " << name << " has no contig path in the graph\n";
    }

    // ------------------------------------------ 2. Index Support ------------------------------------------
    index_support_();

    // ------------------------------------------ 3. Scan Layout for Gaps and Low-Confidence Windows ------------------------------------------
    log_stream() << "Scanning contig layouts for gaps and low-confidence windows ...\n";
    const auto layout_end = [](const Fragment& fragment) { return fragment.layout_start + static_cast<int64_t>(fragment.length); };
    uint32_t last[3] = {UINT32_MAX, UINT32_MAX, UINT32_MAX};  // contig of each haplotype reaching furthest along the layout
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (i > 0 && (fragment.sample != fragments_[i - 1].sample || fragment.component != fragments_[i - 1].component)) {
            last[1] = last[2] = UINT32_MAX;
        }
        if (!fragment.eligible || fragment.hap < 1 || fragment.hap > 2) continue;
        add_lowconf_(i);
        uint32_t& previous = last[fragment.hap];
        if (previous != UINT32_MAX) add_gap_(previous, i);
        if (previous == UINT32_MAX || layout_end(fragment) > layout_end(fragments_[previous])) previous = i;
    }

    const size_t gaps = std::count_if(loci_.begin(), loci_.end(), [](const Locus& locus) {
        return locus.intervals.front().left_fragment != locus.intervals.front().right_fragment;
    });
    log_stream() << "  - Contig gaps: " << gaps << '\n';
    log_stream() << "  - Low-confidence intervals: " << loci_.size() - gaps << '\n';

    // ------------------------------------------ 4. Merge Loci ------------------------------------------
    merge_loci_();
    log_stream() << "  - Merged loci: " << loci_.size() << "\n\n";

    // ------------------------------------------ 5. Anchor Loci ------------------------------------------
    anchor_loci_();
}

// P paths are direct haplotype evidence: add missing P support to the SN index, record the haplotypes of
// each component's contigs, then score every node once.
void GfaMsReads::index_support_() {
    for (const Fragment& fragment : fragments_) {
        const auto found = source_ids_.find(fragment.sample + ".hap" + std::to_string(fragment.hap));
        if (found == source_ids_.end() || fragment.component == UINT32_MAX) continue;
        const uint32_t source = found->second;
        if (fragment.eligible) component_haps_[fragment.component].push_back(source);
        for (uint32_t vertex : fragment.vertices) {
            std::vector<uint32_t>& ids = nodes_[Vertex::get_segment_id(vertex)].sample_ids;
            const auto pos = std::lower_bound(ids.begin(), ids.end(), source);
            if (pos == ids.end() || *pos != source) ids.insert(pos, source);
        }
    }
    for (auto& item : component_haps_) {
        std::sort(item.second.begin(), item.second.end());
        item.second.erase(std::unique(item.second.begin(), item.second.end()), item.second.end());
    }

    support_.assign(nodes_.size(), 0);
    shared_.assign(nodes_.size(), 0);
    for (uint32_t segment = 0; segment < nodes_.size(); ++segment) {
        const auto found = component_haps_.find(connectivity_index_[segment]);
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

// Haplotypes a node needs to be trusted, the automatic rule of gapfill --ms_haps. 0 disables the component.
uint32_t GfaMsReads::min_support_(uint32_t component) const {
    if (options_.min_haps > 0) return options_.min_haps;
    const auto found = component_haps_.find(component);
    const size_t total = found == component_haps_.end() ? 0 : found->second.size();
    if (total <= 2) return 0;
    return total <= 4 ? 2 : 3;
}

// The junction between two contigs of one haplotype: the gap between them, or their overlap.
void GfaMsReads::add_gap_(uint32_t left, uint32_t right) {
    const Fragment& before = fragments_[left];
    const Fragment& after = fragments_[right];
    const int64_t left_end = before.layout_start + static_cast<int64_t>(before.length);
    const int64_t right_end = after.layout_start + static_cast<int64_t>(after.length);
    const int64_t begin = std::min(left_end, after.layout_start);
    const int64_t end = std::min(std::max(left_end, after.layout_start), right_end);
    loci_.push_back({before.component, begin, end, {{left, right, left_end, after.layout_start}}, {}, {}});
}

// Slide a --win window by --step along the contig and flag it when untrusted nodes (fewer than --min_haps
// haplotypes) cover --frac of it. Overlapping flagged windows form one interval, trimmed to its outermost
// untrusted nodes.
void GfaMsReads::add_lowconf_(uint32_t index) {
    const Fragment& fragment = fragments_[index];
    const uint32_t min_haps = min_support_(fragment.component);
    const uint32_t count = static_cast<uint32_t>(fragment.vertices.size());
    if (min_haps == 0 || count == 0) return;

    const std::vector<uint64_t>& path_bp = fragment.path_bp;
    std::vector<uint64_t> low_bp(count + 1, 0);  // untrusted bp before each node, aligned with path_bp
    for (uint32_t i = 0; i < count; ++i) {
        const uint32_t segment = Vertex::get_segment_id(fragment.vertices[i]);
        low_bp[i + 1] = low_bp[i] + (support_[segment] < min_haps ? nodes_[segment].length : 0);
    }
    if (low_bp[count] == 0) return;

    const auto untrusted = [&](uint32_t node) { return low_bp[node + 1] > low_bp[node]; };
    const auto node_at = [&](uint64_t position) {
        return static_cast<uint32_t>(std::upper_bound(path_bp.begin(), path_bp.end(), position) - path_bp.begin() - 1);
    };
    const auto low_before = [&](uint64_t position) {  // untrusted bp in [0, position)
        if (position >= fragment.length) return low_bp[count];
        const uint32_t node = node_at(position);
        return low_bp[node] + (untrusted(node) ? position - path_bp[node] : 0);
    };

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

    for (const auto& [begin, end] : runs) {
        uint32_t first = node_at(begin), last = node_at(end - 1);
        while (first <= last && !untrusted(first)) ++first;
        while (last > first && !untrusted(last)) --last;
        if (first > last) continue;
        const int64_t layout_begin = fragment.layout_start + static_cast<int64_t>(path_bp[first]);
        const int64_t layout_end = fragment.layout_start + static_cast<int64_t>(path_bp[last + 1]);
        loci_.push_back({fragment.component, layout_begin, layout_end, {{index, index, layout_begin, layout_end}}, {}, {}});
    }
}

void GfaMsReads::absorb_(Locus& into, Locus& from) {
    into.end = std::max(into.end, from.end);
    into.right = from.right;
    into.intervals.insert(into.intervals.end(), from.intervals.begin(), from.intervals.end());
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

void GfaMsReads::anchor_loci_() {
    log_stream() << "Anchoring loci on nodes shared by every haplotype ...\n";

    // Shared nodes of each component along the layout. The contig with the most nodes places a node and fixes
    // its strand: a single-node contig has no determined strand in the layout.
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

    // Walk the shared nodes outward from the locus, adding up their lengths; the anchor is the point where
    // they reach one --flank. A side that runs out of shared nodes stays open.
    const auto anchor_beyond = [&](const std::vector<SharedNode>& shared, size_t index, bool leftward) {
        uint64_t trusted = 0;
        for (; index < shared.size(); index += leftward ? -1 : 1) {  // stepping below the first node ends the walk
            const SharedNode& node = shared[index];
            const uint64_t length = static_cast<uint64_t>(node.end - node.begin);
            if (trusted + length < options_.flank) {
                trusted += length;
                continue;
            }
            const int64_t inside = static_cast<int64_t>(options_.flank - trusted);
            const int64_t point = leftward ? node.end - inside : node.begin + inside - 1;
            return Anchor{node.vertex, static_cast<uint32_t>(point - node.begin), point};
        }
        return Anchor{};
    };
    for (Locus& locus : loci_) {
        const auto found = shared_nodes.find(locus.component);
        if (found == shared_nodes.end()) continue;
        const std::vector<SharedNode>& shared = found->second;

        size_t left = std::upper_bound(shared.begin(), shared.end(), locus.begin,
            [](int64_t position, const SharedNode& node) { return position < node.begin; }) - shared.begin();
        while (left > 0 && shared[left - 1].end > locus.begin) --left;  // skip nodes reaching into the locus
        if (left > 0) locus.left = anchor_beyond(shared, left - 1, true);

        const size_t right = std::lower_bound(shared.begin(), shared.end(), locus.end,
            [](const SharedNode& node, int64_t position) { return node.begin < position; }) - shared.begin();
        if (right < shared.size()) locus.right = anchor_beyond(shared, right, false);
    }

    // Neighbouring loci whose anchors touch or cross share their reads: they become one locus
    std::vector<Locus> merged;
    for (Locus& locus : loci_) {
        const bool crossing = !merged.empty() && merged.back().component == locus.component &&
            (merged.back().right.open() || locus.left.open() || locus.left.position <= merged.back().right.position);
        if (crossing) absorb_(merged.back(), locus);
        else merged.push_back(std::move(locus));
    }
    loci_ = std::move(merged);

    const size_t anchored = std::count_if(loci_.begin(), loci_.end(), [](const Locus& locus) { return !locus.left.open() && !locus.right.open(); });
    log_stream() << "  - Loci: " << loci_.size() << '\n';
    log_stream() << "  - Anchored on both sides: " << anchored << "\n\n";
}


// ================================================= Reads =================================================
void GfaMsReads::load_sample_(size_t index, Sample& sample) const {
    const std::string& name = samples_[index];
    sample.unitigs.load_from_GFA({options_.input.utgFiles[index]});

    // Reads on unitigs from the A-lines; names are normalized like reads.map names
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
        sample.read_unitigs[read].push_back({unitig, begin, end, alignment.read_is_rev});
        sample.unitig_reads[unitig].push_back({read, begin, end, alignment.read_is_rev});
        sample.longest = std::max(sample.longest, end - begin);
    }
    sample.unitigs.drop_alignments();

    // Reads on contigs from reads.map. Names carry a "<sample>." prefix when collapse namespaced the segments;
    // a row belongs to this sample when its read lies on this sample's unitigs.
    const std::string prefix = name + '.';
    const auto strip = [&](const std::string& text) { return text.starts_with(prefix) ? text.substr(prefix.size()) : text; };
    std::string line, node, read;
    uint32_t node_begin = 0, node_end = 0, read_begin = 0, read_end = 0;
    bool reverse = false;  // node sides are always '+'; the read side carries the strand
    size_t placements = 0;
    for (const std::string& path : read_maps_) {
        GzChunkReader reader(path);
        for (uint64_t line_no = 1; reader.readLine(line); ++line_no) {
            if (line.empty()) continue;
            const std::string_view text(line);
            const size_t tab = text.find('\t');
            if (tab == std::string_view::npos || !parse_map_side(text.substr(0, tab), node, node_begin, node_end, reverse) ||
                !parse_map_side(text.substr(tab + 1), read, read_begin, read_end, reverse)) {
                error_stream() << "Invalid map line in '" << path << "' at line " << line_no << "\n";
                std::exit(1);
            }
            if (sample.unitigs.has(node) || sample.unitigs.has(strip(node))) continue;
            auto found = sample.read_ids.find(read);
            if (found == sample.read_ids.end()) found = sample.read_ids.find(strip(read));
            if (found == sample.read_ids.end()) continue;
            sample.contig_reads[node].push_back({found->second, node_begin, node_end, reverse});
            sample.longest = std::max(sample.longest, node_end - node_begin);
            ++placements;
        }
    }
    for (auto& item : sample.contig_reads) {
        std::sort(item.second.begin(), item.second.end(), [](const Placement& a, const Placement& b) {
            return std::tie(a.begin, a.end, a.id) < std::tie(b.begin, b.end, b.id);
        });
    }

    log_stream() << "  - Unitigs: " << sample.unitigs.getNumNodes() << '\n';
    log_stream() << "  - Reads on unitigs: " << sample.read_names.size() << '\n';
    log_stream() << "  - Reads on contigs: " << placements << " on " << sample.contig_reads.size() << " contigs\n";
}

// Lift the anchor point to the contigs of one haplotype, then let the reads covering it vote for the unitigs
// they built, the unitig strand that follows the layout, and where the point lies on the unitig.
GfaMsReads::Lift GfaMsReads::lift_(const Anchor& anchor, const Sample& sample, uint8_t hap) const {
    Lift lift;
    const uint32_t segment = Vertex::get_segment_id(anchor.vertex);
    const bool node_reverse = Vertex::get_is_reverse(anchor.vertex);
    const std::string& node = nodes_[segment].name;
    const uint32_t length = nodes_[segment].length;

    // Only reads within one read length of the point can cover it: take that window on the node's forward strand
    const uint32_t lo = anchor.offset > sample.longest ? anchor.offset - sample.longest : 0;
    const uint32_t hi = static_cast<uint32_t>(std::min<uint64_t>(length, static_cast<uint64_t>(anchor.offset) + sample.longest + 1));
    const uint32_t window_begin = node_reverse ? length - hi : lo;
    const uint32_t window_end = node_reverse ? length - lo : hi;

    // Collapsed node names are contig coordinates (contig:lo-hi;...); a plain name is an untouched contig.
    // The collapse maps give the same interval on every other contig.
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
    const auto wanted = [&](const std::string& contig) {
        const uint8_t contig_hap_id = contig_hap(contig);
        return sample.contig_reads.count(contig) && (contig_hap_id == hap || contig_hap_id == 0);
    };
    std::vector<Piece> lifted;
    const CoordMapOpts& cm = options_.coordmap;
    for (const Piece& piece : pieces) {
        if (wanted(piece.contig)) lifted.push_back(piece);
        for (const coordmap::Hit& hit : maps_.map_range(piece.contig, piece.begin, piece.end, cm.max_hops, cm.max_fanout, 1, 0.0, cm.max_total_hits)) {
            const std::string& contig = maps_.contig_name(hit.ctg);
            if (wanted(contig)) lifted.push_back({contig, hit.beg, hit.end, piece.reverse != hit.rev});
        }
    }
    std::sort(lifted.begin(), lifted.end());
    lifted.erase(std::unique(lifted.begin(), lifted.end()), lifted.end());

    // Each read on a lifted window votes for its unitigs: strand along the layout, and its centre on the unitig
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

    // Unitigs with --min_reads votes, or the best-supported one, in their majority strand at the median centre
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

// Walk the utg graph by Dijkstra.
GfaMsReads::Walk GfaMsReads::walk_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap) const {
    Walk walk;
    if (!locus.left.open()) walk.left = lift_(locus.left, sample, hap);
    if (!locus.right.open()) walk.right = lift_(locus.right, sample, hap);
    if (walk.left.unitigs.empty() || walk.right.unitigs.empty()) {
        walk.status = "unmapped";
        add_contig_reads_(locus, index, sample, hap, walk);
        return walk;
    }

    // bp from the left point forward, and from the right point backward along the reversed unitigs
    const auto length = [&](uint32_t vertex) { return static_cast<int64_t>(sample.unitigs.getNodeLength(Vertex::get_segment_id(vertex))); };
    std::vector<AnchorUnitig> reversed;
    for (const AnchorUnitig& unitig : walk.right.unitigs) {
        reversed.push_back({unitig.vertex ^ 1u, static_cast<uint32_t>(length(unitig.vertex)) - unitig.head});
    }
    const std::unordered_map<uint32_t, int64_t> forward = reach_(sample.unitigs, walk.left.unitigs);
    const std::unordered_map<uint32_t, int64_t> backward = reach_(sample.unitigs, reversed);
    const auto through = [&](uint32_t vertex, int64_t bp) {
        const auto back = backward.find(vertex ^ 1u);
        return back == backward.end() ? INT64_MAX : bp + length(vertex) + back->second;
    };

    walk.shortest = INT64_MAX;
    for (const auto& [vertex, bp] : forward) walk.shortest = std::min(walk.shortest, through(vertex, bp));
    if (walk.shortest == INT64_MAX) {
        walk.status = "open";
        add_contig_reads_(locus, index, sample, hap, walk);
        return walk;
    }
    walk.status = "spanned";

    // A read is kept when it ends after the left point and starts before the right point along the walk
    const int64_t limit = walk.shortest + static_cast<int64_t>(options_.slack);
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

// Dijkstra
std::unordered_map<uint32_t, int64_t> GfaMsReads::reach_(const GfaGraph& unitigs, const std::vector<AnchorUnitig>& starts) {
    using Item = std::pair<int64_t, uint32_t>;  // bp walked, oriented unitig
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
    std::unordered_map<uint32_t, int64_t> distance;
    const auto relax = [&](uint32_t vertex, int64_t bp) {
        const auto found = distance.find(vertex);
        if (found != distance.end() && found->second <= bp) return;
        distance[vertex] = bp;
        queue.emplace(bp, vertex);
    };
    for (const AnchorUnitig& start : starts) relax(start.vertex, -static_cast<int64_t>(start.head));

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

// If those anchors are not connected in the utg graph, the reads of the haplotype's contigs inside the locus are used.
void GfaMsReads::add_contig_reads_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap, Walk& walk) const {
    std::unordered_map<std::string, ContigWindow> parts;
    const auto cut = [&](const ContigWindow& window, bool left) {
        const auto found = fragment_of_.find(window.contig);
        const uint32_t length = found == fragment_of_.end() ? UINT32_MAX : static_cast<uint32_t>(fragments_[found->second].length);
        ContigWindow& part = parts.try_emplace(window.contig, ContigWindow{window.contig, 0, length, window.reverse}).first->second;
        if (left != window.reverse) part.begin = std::max(part.begin, window.begin);  // the locus follows the left anchor
        else part.end = std::min(part.end, window.end);                               // and precedes the right one
    };
    for (const ContigWindow& window : walk.left.contigs) cut(window, true);
    for (const ContigWindow& window : walk.right.contigs) cut(window, false);

    const int64_t flank = static_cast<int64_t>(options_.flank);
    const int64_t begin = locus.left.open() ? locus.begin - flank : locus.left.position;
    const int64_t end = locus.right.open() ? locus.end + flank : locus.right.position;
    for (const Fragment& fragment : fragments_) {
        if (!fragment.eligible || fragment.hap != hap || fragment.component != locus.component || fragment.sample != samples_[index]) continue;
        const int64_t from = std::max<int64_t>(0, begin - fragment.layout_start);
        const int64_t to = std::min<int64_t>(static_cast<int64_t>(fragment.length), end - fragment.layout_start);
        if (from >= to) continue;
        const uint32_t length = static_cast<uint32_t>(fragment.length);
        const uint32_t part_begin = static_cast<uint32_t>(fragment.reverse ? length - to : from);
        const uint32_t part_end = static_cast<uint32_t>(fragment.reverse ? length - from : to);
        const std::string& name = paths_[fragment.path_id].name;
        parts.try_emplace(name, ContigWindow{name, part_begin, part_end, fragment.reverse});  // an anchor cut takes precedence
    }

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
// One row per haplotype of each locus: from the left end of its first interval to the right end of its last one.
void GfaMsReads::save_loci_() const {
    SAVE out(options_.prefix + ".msreads.loci.tsv");
    out.save("locus\tcomponent\tlayout_beg\tlayout_end\tleft_anchor\tright_anchor\tspan_bp\tsample\thap\tleft\tright\n");
    for (size_t i = 0; i < loci_.size(); ++i) {
        const Locus& locus = loci_[i];
        const std::string span = locus.left.open() || locus.right.open() ? "." : std::to_string(locus.right.position - locus.left.position);
        const std::string key = std::to_string(i + 1) + '\t' + std::to_string(locus.component) + '\t' + std::to_string(locus.begin) + '\t' +
            std::to_string(locus.end) + '\t' + anchor_name_(locus.left) + '\t' + anchor_name_(locus.right) + '\t' + span + '\t';

        std::map<std::pair<std::string, uint8_t>, std::pair<Interval, Interval>> haps;  // (sample, hap) -> leftmost and rightmost intervals
        for (const Interval& interval : locus.intervals) {
            const Fragment& fragment = fragments_[interval.left_fragment];
            auto& ends = haps.try_emplace({fragment.sample, fragment.hap}, interval, interval).first->second;
            if (interval.left < ends.first.left) ends.first = interval;
            if (interval.right > ends.second.right) ends.second = interval;
        }
        for (const auto& [hap, ends] : haps) {
            out.save(
                key + hap.first + '\t' + std::to_string(hap.second) + '\t' + contig_point_(ends.first.left_fragment, ends.first.left) + '\t' +
                contig_point_(ends.second.right_fragment, ends.second.right) + '\n'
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
    return paths_[contig.path_id].name + ':' + std::to_string(contig.reverse ? length - offset : offset) + (contig.reverse ? '-' : '+');
}
