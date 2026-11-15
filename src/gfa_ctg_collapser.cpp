#include "../include/gfa_ctg_collapser.hpp"
#include "../include/gfa_origin.hpp"

#include "../include/GZ_chunk_reader.hpp"
#include "../include/OptionParser_helper.hpp"
#include "../include/ThreadPool.hpp"
#include "../include/gfa_name_check.hpp"
#include "../include/logger.hpp"
#include "../include/progress_tracker.hpp"
#include "../include/save.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <future>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

extern "C" {
#include "minimap.h"
}

namespace {

using IntervalIndex = std::unordered_map<NodeId, std::map<uint32_t, uint32_t>>;
using ScopedIntervalIndex = std::unordered_map<uint64_t, std::map<uint32_t, uint32_t>>;

struct CtgPathEdge {
    Vertex next{Vertex::none()};
    bool enabled{true};
};

using CtgPathGraph = std::unordered_map<Vertex, std::vector<CtgPathEdge>>;

bool interval_free(const IntervalIndex& index, NodeId sid, uint32_t beg, uint32_t end) {
    const auto found = index.find(sid);
    if (found == index.end()) return true;

    const auto& intervals = found->second;
    auto next = intervals.lower_bound(beg);
    if (next != intervals.end() && next->first < end) return false;
    return next == intervals.begin() || std::prev(next)->second <= beg;
}

void add_interval(IntervalIndex& index, NodeId sid, uint32_t beg, uint32_t end) {
    index[sid].emplace(beg, end);
}

bool interval_free(const ScopedIntervalIndex& index, uint64_t key, uint32_t beg, uint32_t end) {
    const auto found = index.find(key);
    if (found == index.end()) return true;

    const auto& intervals = found->second;
    auto next = intervals.lower_bound(beg);
    if (next != intervals.end() && next->first < end) return false;
    return next == intervals.begin() || std::prev(next)->second <= beg;
}

void add_interval(ScopedIntervalIndex& index, uint64_t key, uint32_t beg, uint32_t end) {
    index[key].emplace(beg, end);
}

uint64_t interval_union_length(std::vector<std::pair<uint32_t, uint32_t>> intervals) {
    if (intervals.empty()) return 0;
    std::sort(intervals.begin(), intervals.end());

    uint64_t total = 0;
    uint32_t beg = intervals.front().first;
    uint32_t end = intervals.front().second;
    for (size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[i].first > end) {
            total += end - beg;
            beg = intervals[i].first;
            end = intervals[i].second;
        } else {
            end = std::max(end, intervals[i].second);
        }
    }
    return total + end - beg;
}

// The N50 of the lengths
uint64_t compute_n50(std::vector<uint64_t> lengths) {
    std::sort(lengths.begin(), lengths.end(), std::greater<uint64_t>());
    const uint64_t half = (std::accumulate(lengths.begin(), lengths.end(), uint64_t{0}) + 1) / 2;
    uint64_t accumulated = 0;
    for (uint64_t length : lengths) {
        accumulated += length;
        if (accumulated >= half) return length;
    }
    return 0;
}

uint32_t component_root(std::vector<uint32_t>& groups, uint32_t id) {
    uint32_t root = id;
    while (groups[root] != root) root = groups[root];
    while (groups[id] != id) {
        const uint32_t next = groups[id];
        groups[id] = root;
        id = next;
    }
    return root;
}

void merge_component_groups(std::vector<uint32_t>& groups, uint32_t a, uint32_t b) {
    a = component_root(groups, a);
    b = component_root(groups, b);
    if (a != b) groups[b] = a;
}

uint32_t left_boundary(const IntervalIndex& index, NodeId sid, uint32_t pos) {
    const auto found = index.find(sid);
    if (found == index.end()) return 0;

    const auto& intervals = found->second;
    auto next = intervals.lower_bound(pos);
    return next == intervals.begin() ? 0 : std::prev(next)->second;
}

uint32_t right_boundary(const IntervalIndex& index, NodeId sid, uint32_t pos, uint32_t length) {
    const auto found = index.find(sid);
    if (found == index.end()) return length;

    const auto next = found->second.lower_bound(pos);
    return next == found->second.end() ? length : next->first;
}

void add_path_edge(CtgPathGraph& graph, Vertex from, Vertex to) {
    auto& edges = graph[from];
    for (const CtgPathEdge& edge : edges) {
        if (edge.next == to) return;
    }
    edges.push_back({to, true});
}

GfaPath longest_component_path(
    CtgPathGraph& graph,
    const std::vector<GfaNode>& nodes,
    uint64_t& removed_cycle_edges
) {
    std::vector<Vertex> vertices;
    vertices.reserve(graph.size());
    for (auto& item : graph) {
        vertices.push_back(item.first);
        std::sort(item.second.begin(), item.second.end(), [](const CtgPathEdge& a, const CtgPathEdge& b) {
            return a.next < b.next;
        });
    }
    std::sort(vertices.begin(), vertices.end());

    struct DfsFrame { Vertex vertex; size_t edge_index; };
    std::unordered_map<Vertex, uint8_t> color;
    color.reserve(vertices.size() * 2 + 1);
    std::vector<Vertex> postorder;
    postorder.reserve(vertices.size());
    std::vector<DfsFrame> stack;

    removed_cycle_edges = 0;
    for (Vertex root : vertices) {
        if (color[root] != 0) continue;
        color[root] = 1;
        stack.push_back({root, 0});

        while (!stack.empty()) {
            DfsFrame& frame = stack.back();
            auto& edges = graph[frame.vertex];
            if (frame.edge_index == edges.size()) {
                color[frame.vertex] = 2;
                postorder.push_back(frame.vertex);
                stack.pop_back();
                continue;
            }

            CtgPathEdge& edge = edges[frame.edge_index++];
            const uint8_t next_color = color[edge.next];
            if (next_color == 1) {
                edge.enabled = false;
                ++removed_cycle_edges;
            } else if (next_color == 0) {
                color[edge.next] = 1;
                stack.push_back({edge.next, 0});
            }
        }
    }

    std::unordered_map<Vertex, uint64_t> best_length;
    best_length.reserve(vertices.size() * 2 + 1);
    Vertex start = Vertex::none();
    uint64_t longest = 0;
    for (Vertex vertex : postorder) {
        const NodeId sid = vertex.node();
        const uint64_t node_length = sid < nodes.size() ? nodes[sid].length : 0;
        uint64_t score = node_length;
        for (const CtgPathEdge& edge : graph[vertex]) {
            if (edge.enabled) score = std::max(score, node_length + best_length[edge.next]);
        }
        best_length[vertex] = score;
        if (start == Vertex::none() || score > longest || (score == longest && vertex < start)) {
            start = vertex;
            longest = score;
        }
    }

    GfaPath path;
    if (start == Vertex::none()) return path;

    std::unordered_set<NodeId> visited;
    visited.reserve(vertices.size() / 2 + 1);
    Vertex current = start;
    while (current != Vertex::none()) {
        const NodeId sid = current.node();
        if (sid >= nodes.size() || nodes[sid].deleted || !visited.insert(sid).second) break;
        path.vertices.push_back(current);

        Vertex next = Vertex::none();
        uint64_t next_length = 0;
        for (const CtgPathEdge& edge : graph[current]) {
            const NodeId next_sid = edge.next.node();
            if (!edge.enabled || visited.count(next_sid)) continue;
            const uint64_t score = best_length[edge.next];
            if (next == Vertex::none() || score > next_length || (score == next_length && edge.next < next)) {
                next = edge.next;
                next_length = score;
            }
        }
        current = next;
    }
    return path;
}

} // namespace

std::string GfaCtgCollapser::file_prefix_(const std::string& path) {
    const size_t slash = path.find_last_of("/\\");
    std::string name = slash == std::string::npos ? path : path.substr(slash + 1);
    if (name.ends_with(".gz")) name.resize(name.size() - 3);
    if (name.ends_with(".gfa")) name.resize(name.size() - 4);
    return name.empty() ? "sample" : name;
}

uint32_t GfaCtgCollapser::alignment_span_(const GfaAlignment& alignment, uint32_t segment_len) {
    if (alignment.read_end_pos <= alignment.read_start_pos || alignment.position_on_unitig >= segment_len) return 0;
    return std::min(alignment.read_end_pos - alignment.read_start_pos, segment_len - alignment.position_on_unitig);
}

bool GfaCtgCollapser::intervals_overlap_(uint32_t a_beg, uint32_t a_end, uint32_t b_beg, uint32_t b_end) {
    return a_beg < b_end && b_beg < a_end;
}

void GfaCtgCollapser::load_haplotypes(
    const std::vector<std::string>& hap1_files,
    const std::vector<std::string>& hap2_files,
    const std::vector<std::string>& sample_names,
    bool map_original_names
) {
    std::vector<std::string> files;
    std::vector<std::string> names;
    std::vector<uint32_t> duplicate_groups;
    files.reserve(hap1_files.size() * 2);
    names.reserve(hap1_files.size() * 2);
    duplicate_groups.reserve(hap1_files.size() * 2);

    std::vector<std::string> samples = sample_names;
    if (samples.empty()) {
        samples.reserve(hap1_files.size());
        for (const std::string& file : hap1_files) samples.push_back(file_prefix_(file));
    }
    sample_names_ = samples;

    for (size_t i = 0; i < hap1_files.size(); ++i) {
        files.push_back(hap1_files[i]);
        names.push_back(samples[i] + ".hap1");
        duplicate_groups.push_back(static_cast<uint32_t>(i));
        files.push_back(hap2_files[i]);
        names.push_back(samples[i] + ".hap2");
        duplicate_groups.push_back(static_cast<uint32_t>(i));
    }

    track_original_names_ = map_original_names;
    original_name_to_id_.clear();
    load_from_GFA(files, names, /*read_links=*/false, duplicate_groups);
    track_original_names_ = false;
    paths_.clear();
    index_origins_(samples);
    initialize_backbones_();
    CtgCollapseDebugger::inputs(hap1_files, hap2_files, samples);
}

void GfaCtgCollapser::index_origins_(const std::vector<std::string>& sample_names) {
    origins_.assign(nodes_.size(), SegmentOrigin{});
    std::vector<SegmentOrigin> by_sample_id(sample_id_to_name_.size());

    for (uint32_t sample = 0; sample < sample_names.size(); ++sample) {
        const auto hap1_it = sample_name_to_id_.find(sample_names[sample] + ".hap1");
        const auto hap2_it = sample_name_to_id_.find(sample_names[sample] + ".hap2");
        if (hap1_it == sample_name_to_id_.end() || hap2_it == sample_name_to_id_.end()) continue;
        by_sample_id[hap1_it->second] = {sample, 1};
        by_sample_id[hap2_it->second] = {sample, 2};
    }

    for (uint32_t sid = 0; sid < nodes_.size(); ++sid) {
        for (uint32_t sample_id : nodes_[sid].sample_ids) {
            if (sample_id < by_sample_id.size() && by_sample_id[sample_id].hap != 0) {
                origins_[sid] = by_sample_id[sample_id];
                break;
            }
        }
    }
}

void GfaCtgCollapser::namespace_segment_names_(const std::string& prefix) {
    gfa_name_check::FileRenamePlan plan(5, prefix);
    name_to_id_map_.clear();
    name_to_id_map_.reserve(nodes_.size() * 2 + 1);

    for (uint32_t sid = 0; sid < nodes_.size(); ++sid) {
        GfaNode& node = nodes_[sid];
        node.name = plan.register_node_name(node.name, name_to_id_map_);
        name_to_id_map_.emplace(node.name, NodeId(sid));
    }
}

void GfaCtgCollapser::initialize_backbones_() {
    backbones_.clear();
    backbones_.reserve(nodes_.size());

    for (uint32_t sid = 0; sid < nodes_.size(); ++sid) {
        if (nodes_[sid].deleted || origins_[sid].hap == 0) continue;
        const SegmentOrigin& origin = origins_[sid];
        const std::string& sample = sample_names_[origin.sample];
        backbones_.push_back({sample + "." + nodes_[sid].name, NodeId(sid)});
    }
}

std::vector<GfaCtgCollapser::Anchor> GfaCtgCollapser::collect_unique_shared_anchors_() const {
    stage_stream() << "Finding reads shared by hap1 and hap2 contigs ...\n";

    std::unordered_map<std::string, ReadOccurrence> reads;
    reads.reserve(alignments_.size() * 2 + 1);

    for (const GfaAlignment& alignment : alignments_) {
        if (alignment.unitig_node_id >= origins_.size()) continue;
        const SegmentOrigin& origin = origins_[alignment.unitig_node_id];
        if (origin.hap == 0) continue;

        const std::string key = std::to_string(origin.sample) + '\t' + alignment.read_name;
        ReadOccurrence& occurrence = reads[key];
        if (origin.hap == 1) {
            if (occurrence.hap1_count++ == 0) occurrence.hap1 = &alignment;
        } else {
            if (occurrence.hap2_count++ == 0) occurrence.hap2 = &alignment;
        }
    }

    std::vector<Anchor> anchors;
    anchors.reserve(reads.size());
    for (const auto& item : reads) {
        const ReadOccurrence& occurrence = item.second;
        if (occurrence.hap1_count != 1 || occurrence.hap2_count != 1) continue;

        const GfaAlignment& hap1 = *occurrence.hap1;
        const GfaAlignment& hap2 = *occurrence.hap2;
        const NodeId a_sid = hap1.unitig_node_id;
        const NodeId b_sid = hap2.unitig_node_id;
        const uint32_t a_span = alignment_span_(hap1, nodes_[a_sid].length);
        const uint32_t b_span = alignment_span_(hap2, nodes_[b_sid].length);
        if (a_span == 0 || b_span == 0) continue;

        anchors.push_back({
            a_sid, b_sid,
            hap1.position_on_unitig,
            hap1.position_on_unitig + a_span,
            hap2.position_on_unitig,
            hap2.position_on_unitig + b_span,
            hap1.read_is_rev != hap2.read_is_rev,
            &hap1.read_name
        });
    }

    log_stream() << "  - Reads placed once on each haplotype: " << anchors.size() << "\n";

    return anchors;
}

std::vector<GfaCtgCollapser::AnchorBlock> GfaCtgCollapser::build_anchor_blocks_(std::vector<Anchor> anchors) const {
    stage_stream() << "Chaining shared reads that keep the same order on both contigs ...\n";

    std::sort(anchors.begin(), anchors.end(), [](const Anchor& a, const Anchor& b) {
        return std::tie(a.a_sid, a.b_sid, a.reverse, a.a_beg, a.b_beg) < std::tie(b.a_sid, b.b_sid, b.reverse, b.a_beg, b.b_beg);
    });

    std::vector<AnchorBlock> blocks;
    size_t group_beg = 0;
    while (group_beg < anchors.size()) {
        size_t group_end = group_beg + 1;
        while (group_end < anchors.size() && anchors[group_end].a_sid == anchors[group_beg].a_sid && anchors[group_end].b_sid == anchors[group_beg].b_sid && anchors[group_end].reverse == anchors[group_beg].reverse) {
            ++group_end;
        }

        std::vector<uint32_t> tails;
        std::vector<size_t> tail_index;
        std::vector<size_t> previous(group_end - group_beg, SIZE_MAX);
        for (size_t i = group_beg; i < group_end; ++i) {
            const uint32_t key = anchors[i].reverse ? UINT32_MAX - anchors[i].b_end : anchors[i].b_beg;
            const size_t pos = std::lower_bound(tails.begin(), tails.end(), key) - tails.begin();
            if (pos > 0) previous[i - group_beg] = tail_index[pos - 1];
            if (pos == tails.size()) {
                tails.push_back(key);
                tail_index.push_back(i - group_beg);
            } else {
                tails[pos] = key;
                tail_index[pos] = i - group_beg;
            }
        }

        std::vector<size_t> chain;
        if (!tail_index.empty()) {
            for (size_t i = tail_index.back(); i != SIZE_MAX; i = previous[i]) chain.push_back(group_beg + i);
            std::reverse(chain.begin(), chain.end());
        }

        std::vector<uint8_t> selected(group_end - group_beg, 0);
        for (size_t index : chain) selected[index - group_beg] = 1;
        for (size_t i = group_beg; i < group_end; ++i) {
            CtgCollapseDebugger::anchor_decision(
                *this, anchors[i], selected[i - group_beg] ? "keep" : "drop"
            );
        }

        for (size_t index : chain) {
            const Anchor& anchor = anchors[index];
            if (!blocks.empty()) {
                AnchorBlock& block = blocks.back();
                const bool same_group = block.a_sid == anchor.a_sid && block.b_sid == anchor.b_sid && block.reverse == anchor.reverse;
                const bool touches_both = intervals_overlap_(block.a_beg, block.a_end, anchor.a_beg, anchor.a_end) && intervals_overlap_(block.b_beg, block.b_end, anchor.b_beg, anchor.b_end);
                if (same_group && touches_both) {
                    block.a_beg = std::min(block.a_beg, anchor.a_beg);
                    block.a_end = std::max(block.a_end, anchor.a_end);
                    block.b_beg = std::min(block.b_beg, anchor.b_beg);
                    block.b_end = std::max(block.b_end, anchor.b_end);
                    ++block.anchors;
                    continue;
                }
            }
            blocks.push_back({anchor.a_sid, anchor.b_sid, anchor.a_beg, anchor.a_end, anchor.b_beg, anchor.b_end, 1, anchor.reverse});
        }
        group_beg = group_end;
    }

    log_stream() << "  - Shared-read blocks (overlapping reads merged): " << blocks.size() << "\n";
    CtgCollapseDebugger::blocks(*this, blocks, "monotonic-merged");

    return blocks;
}

std::vector<GfaCtgCollapser::AnchorBlock> GfaCtgCollapser::select_nonconflicting_blocks_(
    std::vector<AnchorBlock> blocks,
    uint32_t ctg_short
) const {
    stage_stream() << "Pairing contigs with the other-haplotype contigs they share the most reads with (a contig up to --ctg_short keeps one partner) ...\n";

    struct PairScore {
        uint64_t anchors{0};
        uint64_t span{0};
    };
    std::map<std::pair<NodeId, NodeId>, PairScore> scores;
    for (const AnchorBlock& block : blocks) {
        PairScore& score = scores[{block.a_sid, block.b_sid}];
        score.anchors += block.anchors;
        score.span += uint64_t(block.a_end - block.a_beg) + (block.b_end - block.b_beg);
    }

    std::unordered_map<NodeId, NodeId> best_b;
    std::unordered_map<NodeId, NodeId> best_a;
    for (const auto& item : scores) {
        const NodeId a_sid = item.first.first;
        const NodeId b_sid = item.first.second;
        const PairScore& score = item.second;

        const auto a_it = best_b.find(a_sid);
        if (a_it == best_b.end() ||
            std::tie(score.anchors, score.span, b_sid) >
            std::tie(scores.at({a_sid, a_it->second}).anchors, scores.at({a_sid, a_it->second}).span, a_it->second)) {
            best_b[a_sid] = b_sid;
        }

        const auto b_it = best_a.find(b_sid);
        if (b_it == best_a.end() ||
            std::tie(score.anchors, score.span, a_sid) >
            std::tie(scores.at({b_it->second, b_sid}).anchors, scores.at({b_it->second, b_sid}).span, b_it->second)) {
            best_a[b_sid] = a_sid;
        }
    }

    for (const auto& item : scores) {
        const NodeId a_sid = item.first.first;
        const NodeId b_sid = item.first.second;
        CtgCollapseDebugger::pair_score(
            *this, a_sid, b_sid, item.second.anchors, item.second.span,
            best_b[a_sid] == b_sid || best_a[b_sid] == a_sid
        );
    }

    struct PairCandidate {
        NodeId a_sid;
        NodeId b_sid;
        uint64_t anchors{0};
        uint64_t span{0};
    };
    std::vector<PairCandidate> candidates;
    candidates.reserve(scores.size());
    for (const auto& item : scores) {
        const NodeId a_sid = item.first.first;
        const NodeId b_sid = item.first.second;
        if (best_b[a_sid] != b_sid && best_a[b_sid] != a_sid) continue;
        candidates.push_back({a_sid, b_sid, item.second.anchors, item.second.span});
    }
    std::sort(candidates.begin(), candidates.end(), [](const PairCandidate& a, const PairCandidate& b) {
        if (a.anchors != b.anchors) return a.anchors > b.anchors;
        if (a.span != b.span) return a.span > b.span;
        return std::tie(a.a_sid, a.b_sid) < std::tie(b.a_sid, b.b_sid);
    });

    std::unordered_map<NodeId, NodeId> short_partner;
    std::unordered_set<uint64_t> accepted_pairs;
    accepted_pairs.reserve(candidates.size() * 2 + 1);
    for (const PairCandidate& pair : candidates) {
        const bool a_short = ctg_short > 0 && nodes_[pair.a_sid].length <= ctg_short;
        const bool b_short = ctg_short > 0 && nodes_[pair.b_sid].length <= ctg_short;
        const auto a_it = short_partner.find(pair.a_sid);
        const auto b_it = short_partner.find(pair.b_sid);
        if ((a_short && a_it != short_partner.end() && a_it->second != pair.b_sid) || (b_short && b_it != short_partner.end() && b_it->second != pair.a_sid)) continue;

        accepted_pairs.insert((uint64_t(pair.a_sid) << 32) | pair.b_sid);
        if (a_short) short_partner[pair.a_sid] = pair.b_sid;
        if (b_short) short_partner[pair.b_sid] = pair.a_sid;
    }

    blocks.erase(std::remove_if(blocks.begin(), blocks.end(), [&](const AnchorBlock& block) {
        const bool one_way_best = best_b[block.a_sid] == block.b_sid || best_a[block.b_sid] == block.a_sid;
        const bool accepted = accepted_pairs.count((uint64_t(block.a_sid) << 32) | block.b_sid) != 0;
        const bool remove = !one_way_best || !accepted;
        if (!one_way_best) CtgCollapseDebugger::block_decision(*this, block, "drop:not-best-from-either-side");
        else if (!accepted) CtgCollapseDebugger::block_decision(*this, block, "drop:short-contig-multiple-partners");
        return remove;
    }), blocks.end());

    std::sort(blocks.begin(), blocks.end(), [](const AnchorBlock& a, const AnchorBlock& b) {
        const uint64_t a_span = uint64_t(a.a_end - a.a_beg) + (a.b_end - a.b_beg);
        const uint64_t b_span = uint64_t(b.a_end - b.a_beg) + (b.b_end - b.b_beg);
        if (a.anchors != b.anchors) return a.anchors > b.anchors;
        if (a_span != b_span) return a_span > b_span;
        return std::tie(a.a_sid, a.a_beg, a.b_sid, a.b_beg) < std::tie(b.a_sid, b.a_beg, b.b_sid, b.b_beg);
    });

    IntervalIndex hap1_used, hap2_used;
    std::vector<AnchorBlock> kept;
    kept.reserve(blocks.size());
    for (const AnchorBlock& block : blocks) {
        if (!interval_free(hap1_used, block.a_sid, block.a_beg, block.a_end) || !interval_free(hap2_used, block.b_sid, block.b_beg, block.b_end)) {
            CtgCollapseDebugger::block_decision(*this, block, "drop:coordinate-conflict");
            continue;
        }
        add_interval(hap1_used, block.a_sid, block.a_beg, block.a_end);
        add_interval(hap2_used, block.b_sid, block.b_beg, block.b_end);
        kept.push_back(block);
        CtgCollapseDebugger::block_decision(*this, block, "keep");
    }

    std::sort(kept.begin(), kept.end(), [](const AnchorBlock& a, const AnchorBlock& b) {
        return std::tie(a.a_sid, a.a_beg, a.b_sid, a.b_beg) < std::tie(b.a_sid, b.a_beg, b.b_sid, b.b_beg);
    });

    log_stream() << "  - Non-overlapping blocks kept: " << kept.size() << "\n";
    CtgCollapseDebugger::blocks(*this, kept, "selected");

    return kept;
}

std::vector<GfaCtgCollapser::AnchorBlock> GfaCtgCollapser::filter_spanning_blocks_(
    std::vector<AnchorBlock> blocks,
    double ctg_anchor_cov
) const {
    if (blocks.empty() || ctg_anchor_cov <= 0.0) return blocks;

    struct Bounds {
        uint32_t a_beg{UINT32_MAX}, a_end{0};
        uint32_t b_beg{UINT32_MAX}, b_end{0};
    };
    using Key = std::tuple<NodeId, NodeId, bool>;
    std::map<Key, Bounds> bounds;
    for (const AnchorBlock& block : blocks) {
        Bounds& span = bounds[{block.a_sid, block.b_sid, block.reverse}];
        span.a_beg = std::min(span.a_beg, block.a_beg);
        span.a_end = std::max(span.a_end, block.a_end);
        span.b_beg = std::min(span.b_beg, block.b_beg);
        span.b_end = std::max(span.b_end, block.b_end);
    }

    std::unordered_set<uint64_t> supported;
    supported.reserve(bounds.size() * 2 + 1);
    for (const auto& item : bounds) {
        const auto& [a_sid, b_sid, reverse] = item.first;
        const Bounds& span = item.second;
        const double a_cov = nodes_[a_sid].length == 0 ? 0.0 : static_cast<double>(span.a_end - span.a_beg) / nodes_[a_sid].length;
        const double b_cov = nodes_[b_sid].length == 0 ? 0.0 : static_cast<double>(span.b_end - span.b_beg) / nodes_[b_sid].length;
        if (std::max(a_cov, b_cov) >= ctg_anchor_cov) {
            supported.insert((uint64_t(a_sid) << 33) | (uint64_t(b_sid) << 1) | reverse);
        }
    }

    blocks.erase(std::remove_if(blocks.begin(), blocks.end(), [&](const AnchorBlock& block) {
        const uint64_t key = (uint64_t(block.a_sid) << 33) | (uint64_t(block.b_sid) << 1) | block.reverse;
        const bool remove = !supported.contains(key);
        if (remove) CtgCollapseDebugger::block_decision(*this, block, "drop:insufficient-contig-span");
        return remove;
    }), blocks.end());

    stage_stream() << "Keeping blocks of contig pairs whose shared reads cover enough of either contig (--ctg_anchor_cov) ...\n";
    log_stream() << "  - Blocks kept: " << blocks.size() << "\n";
    return blocks;
}

// Align what shared reads miss on the haplotype with the shorter contig N50 to the contigs of the other haplotype
void GfaCtgCollapser::align_missed_stretches_(
    const std::vector<AnchorBlock>& blocks,
    uint32_t ctg_short,
    const std::string& prefix
) {
    // ------ What shared reads hold ------
    std::map<std::tuple<NodeId, NodeId, bool>, AnchorBlock> spans;
    for (const AnchorBlock& block : blocks) {
        AnchorBlock& span = spans.try_emplace({block.a_sid, block.b_sid, block.reverse}, block).first->second;
        span.a_beg = std::min(span.a_beg, block.a_beg);
        span.a_end = std::max(span.a_end, block.a_end);
        span.b_beg = std::min(span.b_beg, block.b_beg);
        span.b_end = std::max(span.b_end, block.b_end);
    }
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> held(nodes_.size());
    std::vector<uint8_t> anchored(nodes_.size(), 0);
    for (const auto& [key, span] : spans) {
        held[span.a_sid].emplace_back(span.a_beg, span.a_end);
        held[span.b_sid].emplace_back(span.b_beg, span.b_end);
        anchored[span.a_sid] = anchored[span.b_sid] = 1;
    }
    for (const BubbleAlignment& alignment : bubble_aligns_) {
        held[alignment.v_a.node()].emplace_back(alignment.beg_a, alignment.end_a);
        held[alignment.v_b.node()].emplace_back(alignment.beg_b, alignment.end_b);
    }

    // ------ The contigs to align to, and what aligns to them ------
    std::vector<NodeId> contigs[2];
    std::vector<uint64_t> lengths[2];
    for (uint32_t sid = 0; sid < std::min(nodes_.size(), origins_.size()); ++sid) {
        if (nodes_[sid].deleted || origins_[sid].hap == 0) continue;
        contigs[origins_[sid].hap - 1].push_back(NodeId(sid));
        lengths[origins_[sid].hap - 1].push_back(nodes_[sid].length);
    }
    const uint32_t reference_hap = compute_n50(lengths[1]) > compute_n50(lengths[0]) ? 1 : 0;

    std::vector<AlignedPath> aligned_paths;
    std::vector<std::vector<uint32_t>> aligned_ids(nodes_.size());
    const auto add_aligned = [&](NodeId sid, uint32_t beg, uint32_t end) {
        AlignedPath aligned;
        const bool whole = beg == 0 && end == nodes_[sid].length;
        aligned.name = whole ? nodes_[sid].name : nodes_[sid].name + ':' + std::to_string(beg) + '-' + std::to_string(end);
        aligned.sequence = slice_sequence_(sid, beg, end, false);
        if (aligned.sequence.empty() || aligned.sequence == "*") return;
        aligned.pieces.push_back({sid.forward(), 0, end - beg, beg});
        aligned.id = static_cast<uint32_t>(aligned_paths.size());
        aligned.sample = origins_[sid].hap - 1;
        if (anchored[sid]) aligned.owner = aligned.id;
        aligned_ids[sid].push_back(aligned.id);
        aligned_paths.push_back(std::move(aligned));
    };
    for (NodeId sid : contigs[reference_hap]) add_aligned(sid, 0, nodes_[sid].length);
    const size_t reference_count = aligned_paths.size();
    size_t stretches = 0;
    for (NodeId sid : contigs[1 - reference_hap]) {
        if (!anchored[sid]) {
            add_aligned(sid, 0, nodes_[sid].length);
            continue;
        }
        std::vector<std::pair<uint32_t, uint32_t>>& intervals = held[sid];
        std::sort(intervals.begin(), intervals.end());
        intervals.emplace_back(nodes_[sid].length, nodes_[sid].length);
        uint32_t from = 0;
        for (const auto& [beg, end] : intervals) {
            if (collapser_params_.ctg_side > 0 && beg > from + collapser_params_.ctg_side) {
                add_aligned(sid, from, beg);
                ++stretches;
            }
            from = std::max(from, end);
        }
    }
    if (reference_count == aligned_paths.size()) return;

    const std::string haps[2] = {"hap1", "hap2"};
    stage_stream() << "Aligning what shared reads miss on " << haps[1 - reference_hap] << " to " << haps[reference_hap] << " ...\n";
    log_stream() << "  - Contigs with no shared-read partner: " << aligned_paths.size() - reference_count - stretches << "\n";
    log_stream() << "  - Divergent contig stretches (--ctg_side): " << stretches << "\n";
    log_stream() << "  - Contigs of " << haps[reference_hap] << " to align to: " << reference_count << "\n";
    std::vector<BubbleAlignment> alignments = align_queries_(
        aligned_paths, {haps[0], haps[1]}, prefix, ctg_short, false, nullptr, ContigTarget::away_from, reference_hap
    );
    if (alignments.empty()) return;

    // ------ The pairs whose alignments span --ctg_cov of either path ------
    const auto aligned_at = [&](Vertex vertex, uint32_t pos) {
        const std::vector<uint32_t>& ids = aligned_ids[vertex.node()];
        return *std::find_if(ids.begin(), ids.end(), [&](uint32_t id) {
            return pos < aligned_paths[id].pieces.front().node_beg + aligned_paths[id].sequence.size();
        });
    };
    struct Bounds {
        uint32_t a_beg{UINT32_MAX}, a_end{0};
        uint32_t b_beg{UINT32_MAX}, b_end{0};
    };
    using Key = std::tuple<uint32_t, uint32_t, bool>;
    const auto key_of = [&](const BubbleAlignment& alignment) {
        const bool reverse = alignment.v_a.is_reverse() != alignment.v_b.is_reverse();
        return Key{aligned_at(alignment.v_a, alignment.beg_a), aligned_at(alignment.v_b, alignment.beg_b), reverse};
    };
    std::map<Key, Bounds> bounds;
    for (const BubbleAlignment& alignment : alignments) {
        Bounds& span = bounds[key_of(alignment)];
        span.a_beg = std::min(span.a_beg, alignment.beg_a);
        span.a_end = std::max(span.a_end, alignment.end_a);
        span.b_beg = std::min(span.b_beg, alignment.beg_b);
        span.b_end = std::max(span.b_end, alignment.end_b);
    }

    alignments.erase(std::remove_if(alignments.begin(), alignments.end(), [&](const BubbleAlignment& alignment) {
        const Key key = key_of(alignment);
        const Bounds& span = bounds.at(key);
        const double a_cov = static_cast<double>(span.a_end - span.a_beg) / aligned_paths[std::get<0>(key)].sequence.size();
        const double b_cov = static_cast<double>(span.b_end - span.b_beg) / aligned_paths[std::get<1>(key)].sequence.size();
        return std::max(a_cov, b_cov) < collapser_params_.ctg_cov;
    }), alignments.end());

    bubble_aligns_.insert(
        bubble_aligns_.end(),
        std::make_move_iterator(alignments.begin()),
        std::make_move_iterator(alignments.end())
    );

    stage_stream() << "Keeping alignments that span enough of a contig or stretch (--ctg_cov) ...\n";
    log_stream() << "  - Alignments kept: " << alignments.size() << "\n";
    return;
}

std::vector<GfaCtgCollapser::AnchorBlock> GfaCtgCollapser::build_alignment_regions_(
    const std::vector<AnchorBlock>& anchors,
    bool anchor_only
) const {
    stage_stream() << "Preparing hap1/hap2 regions to align ...\n";

    if (anchor_only || anchors.empty()) {
        log_stream() << "  - Regions to align: " << anchors.size() << "\n";
        CtgCollapseDebugger::blocks(*this, anchors, "alignment-regions");
        return anchors;
    }

    using GroupKey = std::tuple<NodeId, NodeId, bool>;
    std::map<GroupKey, std::vector<AnchorBlock>> groups;
    std::unordered_map<uint64_t, uint8_t> orientations;
    IntervalIndex a_anchors, b_anchors;

    std::vector<AnchorBlock> regions = anchors;
    regions.reserve(anchors.size() * 3 + 2);
    for (const AnchorBlock& anchor : anchors) {
        groups[{anchor.a_sid, anchor.b_sid, anchor.reverse}].push_back(anchor);
        orientations[(uint64_t(anchor.a_sid) << 32) | anchor.b_sid] |= anchor.reverse ? 2u : 1u;
        add_interval(a_anchors, anchor.a_sid, anchor.a_beg, anchor.a_end);
        add_interval(b_anchors, anchor.b_sid, anchor.b_beg, anchor.b_end);
    }

    auto add_region = [&](AnchorBlock region, const char* decision) {
        if (region.a_beg >= region.a_end || region.b_beg >= region.b_end) return;
        if (!interval_free(a_anchors, region.a_sid, region.a_beg, region.a_end) || !interval_free(b_anchors, region.b_sid, region.b_beg, region.b_end)) {
            CtgCollapseDebugger::block_decision(*this, region, "drop:anchor-conflict");
            return;
        }
        regions.push_back(region);
        CtgCollapseDebugger::block_decision(*this, region, decision);
    };

    for (auto& item : groups) {
        auto& blocks = item.second;
        std::sort(blocks.begin(), blocks.end(), [](const AnchorBlock& a, const AnchorBlock& b) {
            return a.a_beg < b.a_beg;
        });

        const AnchorBlock& first = blocks.front();
        const AnchorBlock& last = blocks.back();
        const uint64_t pair_key = (uint64_t(first.a_sid) << 32) | first.b_sid;
        const bool one_orientation = orientations[pair_key] == (first.reverse ? 2u : 1u);
        if (!one_orientation) continue;

        for (size_t i = 1; i < blocks.size(); ++i) {
            const AnchorBlock& left = blocks[i - 1];
            const AnchorBlock& right = blocks[i];
            AnchorBlock gap{left.a_sid, left.b_sid, left.a_end, right.a_beg, 0, 0, 0, left.reverse};
            if (left.reverse) {
                gap.b_beg = right.b_end;
                gap.b_end = left.b_beg;
            } else {
                gap.b_beg = left.b_end;
                gap.b_end = right.b_beg;
            }
            add_region(gap, "keep:inter-anchor");
        }

        AnchorBlock prefix{
            first.a_sid, first.b_sid,
            left_boundary(a_anchors, first.a_sid, first.a_beg), first.a_beg,
            0, 0, 0, first.reverse
        };
        AnchorBlock suffix{
            last.a_sid, last.b_sid,
            last.a_end, right_boundary(a_anchors, last.a_sid, last.a_end, nodes_[last.a_sid].length),
            0, 0, 0, last.reverse
        };
        if (first.reverse) {
            prefix.b_beg = first.b_end;
            prefix.b_end = right_boundary(b_anchors, first.b_sid, first.b_end, nodes_[first.b_sid].length);
            suffix.b_beg = left_boundary(b_anchors, last.b_sid, last.b_beg);
            suffix.b_end = last.b_beg;
        } else {
            prefix.b_beg = left_boundary(b_anchors, first.b_sid, first.b_beg);
            prefix.b_end = first.b_beg;
            suffix.b_beg = last.b_end;
            suffix.b_end = right_boundary(b_anchors, last.b_sid, last.b_end, nodes_[last.b_sid].length);
        }
        add_region(prefix, "keep:prefix");
        add_region(suffix, "keep:suffix");
    }

    std::sort(regions.begin(), regions.end(), [](const AnchorBlock& a, const AnchorBlock& b) {
        return std::tie(a.a_sid, a.a_beg, a.b_sid, a.b_beg) < std::tie(b.a_sid, b.a_beg, b.b_sid, b.b_beg);
    });

    log_stream() << "  - Regions to align: " << regions.size() << "\n";
    CtgCollapseDebugger::blocks(*this, regions, "alignment-regions");

    return regions;
}

std::vector<GfaCtgCollapser::BubbleAlignment> GfaCtgCollapser::align_block_(const AnchorBlock& block) {
    std::string a_seq = slice_sequence_(block.a_sid, block.a_beg, block.a_end, false);
    std::string b_seq = slice_sequence_(block.b_sid, block.b_beg, block.b_end, block.reverse);
    if (a_seq.empty() || b_seq.empty() || a_seq == "*" || b_seq == "*") {
        CtgCollapseDebugger::alignment(*this, block, 0);
        return {};
    }

    std::vector<BubbleAlignment> alignments = align_and_pack_(
        block.a_sid.forward(),
        Vertex(block.b_sid, block.reverse),
        nodes_[block.a_sid].name,
        nodes_[block.b_sid].name,
        a_seq, b_seq,
        block.a_beg, block.a_end,
        block.b_beg, block.b_end
    );
    filter_short_homologous_alignments_(alignments, a_seq.size(), b_seq.size());
    CtgCollapseDebugger::alignment(*this, block, alignments.size());
    return alignments;
}

void GfaCtgCollapser::align_regions_(const std::vector<AnchorBlock>& regions) {
    stage_stream() << "Aligning hap1/hap2 regions ...\n";
    ThreadPool pool(alignment_options_.align.threads);
    std::vector<std::future<std::vector<BubbleAlignment>>> futures;
    futures.reserve(regions.size());
    ProgressTracker progress(regions.size());
    for (const AnchorBlock& block : regions) {
        futures.emplace_back(pool.submit([this, block, &progress]() {
            std::vector<BubbleAlignment> result = align_block_(block);
            progress.hit();
            return result;
        }));
    }

    for (auto& future : futures) {
        std::vector<BubbleAlignment> result = future.get();
        bubble_aligns_.insert(bubble_aligns_.end(), std::make_move_iterator(result.begin()), std::make_move_iterator(result.end()));
    }
    progress.finish();
    pool.stop();
    log_stream() << "  - Regions aligned: " << regions.size() << "\n";
    log_stream() << "  - Alignments: " << bubble_aligns_.size() << "\n";
}

// Build one longest path per component, the largest components first, kept in component order
std::vector<GfaPath> GfaCtgCollapser::build_component_paths_(
    const std::vector<size_t>& path_ids,
    const std::string& name_prefix,
    size_t* component_count,
    uint64_t* removed_cycle_edges
) const {
    const auto& component_ids = node_components();

    std::map<uint32_t, std::vector<size_t>> groups;
    for (size_t path_id : path_ids) {
        if (path_id >= paths_.size() || paths_[path_id].vertices.empty()) continue;
        const NodeId sid = paths_[path_id].vertices.front().node();
        if (sid >= component_ids.size() || component_ids[sid] == UINT32_MAX) continue;
        groups[component_ids[sid]].push_back(path_id);
    }
    // The backbones follow the samples: co-assembled contigs only bridge, and make one only on their own
    const auto bridge = [&](size_t path_id) { return is_coassembly_name(paths_[path_id].name); };
    for (auto& item : groups) {
        if (!std::all_of(item.second.begin(), item.second.end(), bridge)) std::erase_if(item.second, bridge);
    }

    std::vector<std::pair<uint32_t, std::vector<size_t>>> items(std::make_move_iterator(groups.begin()), std::make_move_iterator(groups.end()));
    std::vector<uint64_t> steps(items.size(), 0);
    for (size_t i = 0; i < items.size(); ++i) {
        for (size_t path_idx : items[i].second) steps[i] += paths_[path_idx].vertices.size();
    }
    std::vector<size_t> order(items.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return steps[a] != steps[b] ? steps[a] > steps[b] : a < b; });

    std::vector<GfaPath> longest(items.size());
    std::vector<uint64_t> cycle_edges(items.size(), 0);
    ThreadPool pool(alignment_options_.align.threads);
    pool.parallel_for(order.size(), [&](size_t k) {
        const size_t i = order[k];
        CtgPathGraph graph;
        for (size_t path_idx : items[i].second) {
            const GfaPath& path = paths_[path_idx];
            for (Vertex vertex : path.vertices) {
                graph.try_emplace(vertex);
                graph.try_emplace(vertex.flip());
            }
            for (size_t j = 1; j < path.vertices.size(); ++j) {
                const Vertex from = path.vertices[j - 1];
                const Vertex to = path.vertices[j];
                add_path_edge(graph, from, to);
                add_path_edge(graph, to.flip(), from.flip());
            }
        }
        longest[i] = longest_component_path(graph, nodes_, cycle_edges[i]);
    });

    std::vector<GfaPath> component_paths;
    component_paths.reserve(items.size());
    uint64_t removed = 0;
    for (size_t i = 0; i < items.size(); ++i) {
        if (longest[i].vertices.empty()) continue;
        removed += cycle_edges[i];
        longest[i].name = name_prefix + "component" + std::to_string(items[i].first);
        component_paths.push_back(std::move(longest[i]));
    }
    if (component_count) *component_count = items.size();
    if (removed_cycle_edges) *removed_cycle_edges = removed;
    return component_paths;
}

void GfaCtgCollapser::append_component_paths_() {
    if (paths_.empty()) return;

    build_component_index(false);
    stage_stream() << "Building a component path for each component ...\n";

    std::vector<size_t> path_ids(paths_.size());
    for (size_t i = 0; i < path_ids.size(); ++i) path_ids[i] = i;
    const std::string name_prefix = sample_names_.size() == 1 ? sample_names_.front() + "." : "";
    size_t component_count = 0;
    uint64_t removed_cycle_edges = 0;
    std::vector<GfaPath> component_paths = build_component_paths_(
        path_ids, name_prefix, &component_count, &removed_cycle_edges
    );

    log_stream() << "  - Components with contigs: " << component_count << "\n";
    log_stream() << "  - Links ignored to break loops: " << removed_cycle_edges << "\n";
    log_stream() << "  - Component paths added: " << component_paths.size() << "\n";

    paths_.insert(paths_.end(), std::make_move_iterator(component_paths.begin()), std::make_move_iterator(component_paths.end()));
}

void GfaCtgCollapser::rebuild_component_paths() {
    if (paths_.empty()) return;

    std::vector<GfaPath> kept_paths;
    kept_paths.reserve(paths_.size());
    size_t sample_component_paths = 0;
    for (GfaPath& path : paths_) {
        if (is_global_component_path(path.name)) continue;
        if (path.name.find(".component") != std::string::npos) ++sample_component_paths;
        kept_paths.push_back(std::move(path));
    }
    if (kept_paths.empty()) return;

    paths_ = std::move(kept_paths);
    build_component_index(false);
    stage_stream() << "Rebuilding the component path of each component across samples ...\n";

    std::vector<size_t> all_paths(paths_.size());
    for (size_t i = 0; i < all_paths.size(); ++i) all_paths[i] = i;
    std::vector<GfaPath> global = build_component_paths_(all_paths, "");
    const size_t global_count = global.size();
    paths_.insert(paths_.end(), std::make_move_iterator(global.begin()), std::make_move_iterator(global.end()));

    log_stream() << "  - Sample component paths kept: " << sample_component_paths << "\n";
    log_stream() << "  - Component paths across samples: " << global_count << "\n";
}

// Trim the ends of contigs under --ctg_min_len that no other contig walks; the bp cut go to the P line (TB, TE tags)
void GfaCtgCollapser::trim_unshared_ends() {
    if (collapser_params_.ctg_min_len == 0) return;

    std::vector<uint32_t> walks(nodes_.size(), 0);
    for (const GfaPath& path : paths_) {
        if (is_component_path(path.name)) continue;
        for (Vertex vertex : path.vertices) ++walks[vertex.node()];
    }
    const auto own = [&](Vertex vertex) { return walks[vertex.node()] == 1; };
    size_t trimmed = 0;
    uint64_t removed_bp = 0;
    for (GfaPath& path : paths_) {
        if (is_component_path(path.name)) continue;
        uint64_t length = 0;
        for (Vertex vertex : path.vertices) length += nodes_[vertex.node()].length;
        const size_t head = std::find_if_not(path.vertices.begin(), path.vertices.end(), own) - path.vertices.begin();
        const size_t tail = std::find_if_not(path.vertices.rbegin(), path.vertices.rend(), own) - path.vertices.rbegin();
        if (length >= collapser_params_.ctg_min_len || head == path.vertices.size() || head + tail == 0) continue;
        uint64_t head_bp = 0, tail_bp = 0;
        for (size_t i = 0; i < head; ++i) head_bp += nodes_[path.vertices[i].node()].length;
        for (size_t i = path.vertices.size() - tail; i < path.vertices.size(); ++i) tail_bp += nodes_[path.vertices[i].node()].length;
        record_path_cut(path, head_bp, tail_bp, length);
        for (size_t i = 0; i < path.vertices.size(); ++i) {
            if (i >= head && i + tail < path.vertices.size()) continue;
            removed_bp += nodes_[path.vertices[i].node()].length;
            delete_node_(path.vertices[i].node());
        }
        path.vertices.erase(path.vertices.end() - tail, path.vertices.end());
        path.vertices.erase(path.vertices.begin(), path.vertices.begin() + head);
        ++trimmed;
    }
    rebuild_after_edits_();
    for (GfaPath& path : paths_) std::erase_if(path.vertices, [&](Vertex vertex) { return nodes_[vertex.node()].deleted; });
    std::erase_if(paths_, [](const GfaPath& path) { return path.vertices.empty(); });

    stage_stream() << "Trimming the ends no other contig walks from contigs under " << format_size_arg_(collapser_params_.ctg_min_len) << " (--ctg_min_len; --keep_ends keeps them) ...\n";
    log_stream() << "  - Contigs trimmed: " << trimmed << "\n";
    log_stream() << "  - Sequence removed: " << std::fixed << std::setprecision(2) << static_cast<double>(removed_bp) / 1'000'000.0 << " Mb\n";
    rebuild_component_paths();
}

void GfaCtgCollapser::rebuild_backbone_paths_(const SegReplace::Expander& expander) {
    paths_.clear();
    paths_.reserve(backbones_.size() * 2);

    for (const Backbone& backbone : backbones_) {
        if (backbone.sid >= cuts_.size()) continue;
        GfaPath path;
        path.name = backbone.name;

        const auto& cuts = cuts_[backbone.sid].v;
        for (size_t i = 1; i < cuts.size(); ++i) {
            const SegReplace::Seg piece = SegReplace::Interval::pack(backbone.sid, cuts[i - 1], cuts[i], false);
            const SegReplace::Expansion expansion = expander.query(piece);
            for (SegReplace::Seg interval : expansion) {
                const NodeId sid = materialized_segment_(interval);
                if (node_deleted(sid)) continue;
                const Vertex vertex(sid, SegReplace::Interval::is_reverse(interval));
                if (!path.vertices.empty() && path.vertices.back() == vertex) continue;
                path.vertices.push_back(vertex);
            }
        }
        if (!path.vertices.empty()) {
            paths_.push_back(std::move(path));
        }
    }
}

// The references contigs align to (backbones and their side stretches, cut to the windows if any), and the queries
std::vector<GfaCtgCollapser::AlignedPath> GfaCtgCollapser::build_aligned_paths_(
    const std::vector<std::string>& sample_names,
    const std::unordered_map<std::string, uint32_t>* query_targets,
    const Windows* windows
) const {
    std::vector<uint32_t> sample_ids(sample_names.size(), UINT32_MAX);
    for (size_t i = 0; i < sample_names.size(); ++i) {
        const auto found = sample_name_to_id_.find(sample_names[i]);
        if (found != sample_name_to_id_.end()) sample_ids[i] = found->second;
    }

    std::vector<AlignedPath> result;
    const std::vector<uint32_t>& component_ids = node_components();
    const auto component_of = [&](const GfaPath& path) {
        const NodeId sid = path.vertices.front().node();
        return sid < component_ids.size() ? component_ids[sid] : UINT32_MAX;
    };
    constexpr uint32_t off_slice = UINT32_MAX - 1;  // a node of a path cut to the windows, off them
    std::vector<uint32_t> holder(nodes_.size(), UINT32_MAX);  // node -> the path holding it

    // ------------------------------------------------ Windows ------------------------------------------------
    // The queries' own components give no references; with windows, the backbones and their side stretches are cut to
    // the merged windows alike, by their place on the layout
    std::unordered_set<uint32_t> query_components;
    std::vector<std::tuple<uint32_t, int64_t, int64_t, std::string>> query_windows;  // component, window of a query, the query
    for (const GfaPath& path : paths_) {
        if (!query_targets || path.vertices.empty() || !query_targets->contains(path.name)) continue;
        query_components.insert(component_of(path));
        if (!windows) continue;
        const auto window = windows->find(path.name);  // none: the whole backbone
        const auto [begin, end] = window != windows->end() ? window->second : std::pair<int64_t, int64_t>{INT64_MIN, INT64_MAX};
        query_windows.emplace_back(query_targets->at(path.name), begin, end, path.name);
    }
    std::sort(query_windows.begin(), query_windows.end());
    std::vector<std::tuple<uint32_t, int64_t, int64_t>> slices;  // merged windows: component, begin, end
    std::unordered_map<std::string, uint32_t> slice_of;  // query -> the slice of its window
    for (const auto& [component, begin, end, query] : query_windows) {
        if (slices.empty() || std::get<0>(slices.back()) != component || begin > std::get<2>(slices.back())) slices.emplace_back(component, begin, end);
        else std::get<2>(slices.back()) = std::max(std::get<2>(slices.back()), end);
        slice_of.emplace(query, static_cast<uint32_t>(slices.size() - 1));
    }
    struct LayoutNode {
        int64_t layout_begin{0};  // its first base on the layout
        bool reverse{false};  // its forward strand runs against the layout
    };
    std::vector<LayoutNode> layout_of(windows ? nodes_.size() : 0);  // node -> where the P line cut to the windows lays it
    // Cuts vertices [first, last) of a P line, offset bp after its start, to the slices of its component: base x of the P line
    // lies at origin + x on the layout, or at origin - 1 - x when it runs against it
    const auto slice_run = [&](const GfaPath& path, size_t first, size_t last, uint64_t offset, int64_t origin, bool against) {
        const uint32_t component = component_of(path);
        for (size_t k = first, bp = offset; k < last; ++k) {
            const Vertex vertex = path.vertices[k];
            const uint64_t length = nodes_[vertex.node()].length;
            holder[vertex.node()] = off_slice;
            layout_of[vertex.node()] = {against ? origin - static_cast<int64_t>(bp + length) : origin + static_cast<int64_t>(bp), vertex.is_reverse() != against};
            bp += length;
        }
        for (uint32_t id = 0; id < slices.size(); ++id) {
            const auto [slice_component, begin, end] = slices[id];
            if (slice_component != component) continue;
            size_t head = last, tail = last;
            uint64_t bp = offset, head_bp = 0, tail_bp = 0;
            for (size_t k = first; k < last; ++k) {
                const uint64_t length = nodes_[path.vertices[k].node()].length;
                const int64_t layout_begin = layout_of[path.vertices[k].node()].layout_begin;
                if (layout_begin < end && layout_begin + static_cast<int64_t>(length) > begin) {
                    if (head == last) {
                        head = k;
                        head_bp = bp;
                    }
                    tail = k + 1;
                    tail_bp = bp + length;
                } else if (head != last) {
                    break;  // past the slice: the run goes one way along the layout
                }
                bp += length;
            }
            if (head == last) continue;
            AlignedPath slice;
            slice.name = path.name + ':' + std::to_string(head_bp) + '-' + std::to_string(tail_bp);
            slice.target = id;
            spell_path_(path, slice, head, tail);
            if (slice.pieces.empty()) continue;
            for (const PathPiece& piece : slice.pieces) holder[piece.vertex.node()] = static_cast<uint32_t>(result.size());
            result.push_back(std::move(slice));
        }
    };

    // ------------------------------------------------ Backbones and queries ------------------------------------------------
    for (const GfaPath& path : paths_) {
        const bool query_path = query_targets && query_targets->contains(path.name);
        bool component_path = is_global_component_path(path.name);
        if (!query_targets) {
            for (const std::string& sample_name : sample_names) {
                component_path = component_path || path.name.starts_with(sample_name + ".component");
            }
        }
        if ((!component_path && !query_path) || path.vertices.empty()) continue;
        const NodeId first_sid = path.vertices.front().node();
        if (first_sid >= nodes_.size()) continue;

        uint32_t sample = UINT32_MAX;
        if (!query_targets) {
            for (size_t i = 0; i < sample_names.size(); ++i) {
                if (path.name.starts_with(sample_names[i] + ".component")) {
                    sample = static_cast<uint32_t>(i);
                    break;
                }
            }
            if (sample == UINT32_MAX) {
                for (uint32_t id : nodes_[first_sid].sample_ids) {
                    const auto found = std::find(sample_ids.begin(), sample_ids.end(), id);
                    if (found != sample_ids.end()) {
                        sample = static_cast<uint32_t>(found - sample_ids.begin());
                        break;
                    }
                }
            }
            if (sample == UINT32_MAX) continue;
        }

        AlignedPath aligned;
        if (query_path) {
            aligned.name = path.name;
            aligned.target = windows ? slice_of.at(path.name) : query_targets->at(path.name);
        } else if (query_targets) {
            const uint32_t component = component_of(path);
            if (component == UINT32_MAX || query_components.contains(component)) continue;
            if (windows) {  // the backbone is the layout of its component
                slice_run(path, 0, path.vertices.size(), 0, 0, false);
                continue;
            }
            aligned.name = path.name;
            aligned.target = component;
        } else {
            const std::string sample_prefix = sample_names[sample] + ".";
            aligned.name = path.name.starts_with(sample_prefix) ? path.name : sample_prefix + path.name;
            aligned.sample = sample;
            aligned.target = component_of(path);
        }
        spell_path_(path, aligned);
        if (!aligned.pieces.empty()) result.push_back(std::move(aligned));
    }

    // ------------------------------------------------ Side stretches ------------------------------------------------
    // A contig run off every backbone longer than ctg_side (another haplotype), longest first: with windows it is laid
    // where it branches off and cut to them; else it joins the backbone it branches off, or the backbone of its component
    std::unordered_map<uint32_t, uint32_t> backbone_of;  // component -> its whole backbone
    for (uint32_t i = 0; i < result.size(); ++i) {
        for (const PathPiece& piece : result[i].pieces) holder[piece.vertex.node()] = i;
        if (!windows && result[i].target != UINT32_MAX && (!query_targets || !query_targets->contains(result[i].name))) backbone_of.emplace(result[i].target, i);
    }
    // on_run(first, last, from, to) on each run of vertices in [begin, end) no backbone holds, longer than ctg_side; offset: bp before begin
    const auto for_each_run = [&](const GfaPath& path, size_t begin, size_t end, uint64_t offset, const auto& on_run) {
        for (size_t i = begin; i < end;) {
            if (holder[path.vertices[i].node()] != UINT32_MAX) {
                offset += nodes_[path.vertices[i++].node()].length;
                continue;
            }
            const size_t first = i;
            const uint64_t from = offset;
            while (i < end && holder[path.vertices[i].node()] == UINT32_MAX) offset += nodes_[path.vertices[i++].node()].length;
            if (offset - from > collapser_params_.ctg_side) on_run(first, i, from, offset);
        }
    };
    struct Run { const GfaPath* path; size_t first, last; uint64_t from, to; };
    std::vector<Run> runs;
    for (const GfaPath& path : paths_) {
        if (collapser_params_.ctg_side == 0 || is_component_path(path.name) || is_coassembly_name(path.name)) continue;  // co-assemblies only bridge
        for_each_run(path, 0, path.vertices.size(), 0, [&](size_t first, size_t last, uint64_t from, uint64_t to) { runs.push_back({&path, first, last, from, to}); });
    }
    std::stable_sort(runs.begin(), runs.end(), [](const Run& a, const Run& b) { return a.to - a.from > b.to - b.from; });
    for (const Run& run : runs) {  // a longer stretch may have taken some of its nodes
        const GfaPath& path = *run.path;
        for_each_run(path, run.first, run.last, run.from, [&](size_t first, size_t last, uint64_t from, uint64_t to) {
            if (windows) {  // it goes on from the node before it, or into the one after it, laid already; a contig off every backbone has no place
                const size_t k = first > 0 ? first - 1 : last;
                if (k == path.vertices.size()) return;
                const Vertex vertex = path.vertices[k];
                const LayoutNode& node = layout_of[vertex.node()];
                const int64_t length = nodes_[vertex.node()].length;
                const int64_t before_bp = k < first ? static_cast<int64_t>(from) - length : static_cast<int64_t>(to);  // of the contig before that node
                const bool against = vertex.is_reverse() != node.reverse;  // the contig runs against the layout there
                slice_run(path, first, last, from, against ? node.layout_begin + length + before_bp : node.layout_begin - before_bp, against);
                return;
            }
            const auto held = [&](size_t k) { return k < path.vertices.size() && holder[path.vertices[k].node()] < result.size() ? holder[path.vertices[k].node()] : UINT32_MAX; };
            uint32_t owner = first > 0 ? held(first - 1) : UINT32_MAX;
            if (owner == UINT32_MAX) owner = held(last);
            if (owner == UINT32_MAX) {
                const auto found = backbone_of.find(component_of(path));
                if (found == backbone_of.end()) return;
                owner = found->second;
            }
            if (result[owner].owner != UINT32_MAX) owner = result[owner].owner;
            AlignedPath stretch;
            stretch.name = path.name + ':' + std::to_string(from) + '-' + std::to_string(to);
            stretch.owner = owner;
            stretch.target = result[owner].target;
            stretch.sample = result[owner].sample;
            spell_path_(path, stretch, first, last);
            if (stretch.pieces.empty()) return;
            for (const PathPiece& piece : stretch.pieces) holder[piece.vertex.node()] = static_cast<uint32_t>(result.size());
            result.push_back(std::move(stretch));
        });
    }
    for (uint32_t i = 0; i < result.size(); ++i) result[i].id = i;
    return result;
}

// The sequence of vertices [first, last) of a P line with the node of each piece; none when a node has no sequence
void GfaCtgCollapser::spell_path_(const GfaPath& path, AlignedPath& aligned, size_t first, size_t last) const {
    for (size_t i = first; i < std::min(last, path.vertices.size()); ++i) {
        const Vertex vertex = path.vertices[i];
        const NodeId sid = vertex.node();
        if (sid >= nodes_.size() || nodes_[sid].deleted) continue;
        const std::string seq = get_oriented_sequence(vertex);
        if (seq.empty() || seq == "*") {
            aligned.sequence.clear();
            aligned.pieces.clear();
            return;
        }
        const uint32_t beg = static_cast<uint32_t>(aligned.sequence.size());
        aligned.sequence += seq;
        aligned.pieces.push_back({vertex, beg, static_cast<uint32_t>(aligned.sequence.size())});
    }
}

std::vector<GfaCtgCollapser::BubbleAlignment> GfaCtgCollapser::split_path_alignment_(
    const AlignedPath& ref,
    const AlignedPath& query,
    bool query_reverse,
    uint32_t ref_beg,
    uint32_t query_beg,
    uint8_t mapq,
    const std::vector<CIGAR::COp>& input_ops
) const {
    std::vector<PathPiece> query_pieces;
    if (!query_reverse) {
        query_pieces = query.pieces;
    } else {
        query_pieces.reserve(query.pieces.size());
        uint32_t pos = 0;
        for (auto it = query.pieces.rbegin(); it != query.pieces.rend(); ++it) {
            const uint32_t len = it->end - it->beg;
            query_pieces.push_back({it->vertex.flip(), pos, pos + len, nodes_[it->vertex.node()].length - it->node_beg - len});
            pos += len;
        }
    }

    std::vector<BubbleAlignment> result;
    size_t ri = 0, qi = 0;
    uint32_t rp = ref_beg, qp = query_beg;
    while (ri < ref.pieces.size() && rp >= ref.pieces[ri].end) ++ri;
    while (qi < query_pieces.size() && qp >= query_pieces[qi].end) ++qi;

    size_t start_ri = ri, start_qi = qi;
    uint32_t start_rp = rp, start_qp = qp;
    std::vector<CIGAR::COp> piece_ops;

    auto flush = [&]() {
        if (piece_ops.empty() || !CIGAR::has_match(piece_ops) ||
            start_ri >= ref.pieces.size() || start_qi >= query_pieces.size()) {
            piece_ops.clear();
            return;
        }
        const PathPiece& a = ref.pieces[start_ri];
        const PathPiece& b = query_pieces[start_qi];
        uint32_t a0 = start_rp - a.beg + a.node_beg, a1 = rp - a.beg + a.node_beg;
        uint32_t b0 = start_qp - b.beg + b.node_beg, b1 = qp - b.beg + b.node_beg;
        const NodeId a_sid = a.vertex.node();
        const NodeId b_sid = b.vertex.node();
        if (a0 >= a1 || b0 >= b1 || a_sid == b_sid) { piece_ops.clear(); return; }
        if (a.vertex.is_reverse()) {
            const uint32_t len = nodes_[a_sid].length;
            const uint32_t x = len - a1; a1 = len - a0; a0 = x;
        }
        if (b.vertex.is_reverse()) {
            const uint32_t len = nodes_[b_sid].length;
            const uint32_t x = len - b1; b1 = len - b0; b0 = x;
        }
        result.emplace_back(nodes_[a_sid].name, nodes_[b_sid].name, a0, a1, b0, b1, a.vertex, b.vertex, mapq, std::move(piece_ops));
        result.back().min_eq_checked = true;
        piece_ops.clear();
    };

    for (const CIGAR::COp& op : input_ops) {
        uint32_t left = op.len;
        const bool consume_ref = path_pair_split::consumes_a(op.op);
        const bool consume_query = path_pair_split::consumes_b(op.op);
        while (left && ri < ref.pieces.size() && qi < query_pieces.size()) {
            uint32_t step = left;
            if (consume_ref) step = std::min(step, ref.pieces[ri].end - rp);
            if (consume_query) step = std::min(step, query_pieces[qi].end - qp);
            if (step == 0) {
                flush();
                while (ri < ref.pieces.size() && rp >= ref.pieces[ri].end) ++ri;
                while (qi < query_pieces.size() && qp >= query_pieces[qi].end) ++qi;
                start_ri = ri; start_qi = qi; start_rp = rp; start_qp = qp;
                continue;
            }
            if (!piece_ops.empty() && piece_ops.back().op == op.op) piece_ops.back().len += step;
            else piece_ops.emplace_back(step, op.op);
            if (consume_ref) rp += step;
            if (consume_query) qp += step;
            left -= step;
            if ((consume_ref && rp == ref.pieces[ri].end) || (consume_query && qp == query_pieces[qi].end)) {
                flush();
                while (ri < ref.pieces.size() && rp >= ref.pieces[ri].end) ++ri;
                while (qi < query_pieces.size() && qp >= query_pieces[qi].end) ++qi;
                start_ri = ri; start_qi = qi; start_rp = rp; start_qp = qp;
            }
        }
    }
    flush();
    return result;
}

void GfaCtgCollapser::merge_haplotypes(
    const std::vector<std::string>& vcf_files,
    const std::string& prefix,
    double ctg_anchor_cov,
    uint32_t ctg_short,
    bool anchor_only
) {
    stage_stream() << "Collapsing hap1 and hap2 contigs with shared reads ...\n";

    bubble_aligns_.clear();
    cuts_.clear();
    rulemap_.clear();

    Stats variant_stats;
    if (!vcf_files.empty()) {
        variant_stats = read_vcfs_(vcf_files, VcfSampleMode::SourceNode);
        sort_variants_();
        create_alt_nodes_();
        variant_stats.alleles = alt_nodes_.size();
    }

    initialize_cuts_();
    std::vector<Anchor> anchors = collect_unique_shared_anchors_();
    std::vector<AnchorBlock> blocks = build_anchor_blocks_(std::move(anchors));
    blocks = select_nonconflicting_blocks_(std::move(blocks), ctg_short);
    blocks = filter_spanning_blocks_(std::move(blocks), ctg_anchor_cov);
    const std::vector<AnchorBlock> regions = build_alignment_regions_(blocks, anchor_only);
    align_regions_(regions);
    align_missed_stretches_(blocks, ctg_short, prefix);
    if (!alt_nodes_.empty()) inject_variant_alignments_();

    const auto groups = build_align_groups_();
    build_propagate_prune_cuts_(groups);
    if (DEBUG_ENABLED) print_cuts_(cuts_);
    build_rulemap_(groups);

    SegReplace::Expander expander = build_SegReplace_();
    std::vector<GfaPath> backbone_paths;
    backbone_paths.reserve(backbones_.size());
    for (const auto& backbone : backbones_) {
        if (backbone.sid >= nodes_.size() || nodes_[backbone.sid].deleted) continue;
        GfaPath path;
        path.name = backbone.name;
        path.vertices.push_back(backbone.sid.forward());
        backbone_paths.push_back(std::move(path));
    }
    GfaPathCycleGuard(*this).filter_rules(backbone_paths, expander);
    expander.save_map(prefix + ".collapse.map.gz", threads_);
    expand_and_rewire_edges_(expander);
    if (!alt_nodes_.empty()) connect_alt_nodes_(expander);
    rebuild_backbone_paths_(expander);
    remove_unused_nodes_();
    append_component_paths_();
    CtgCollapseDebugger::print_paths(*this);
    if (!alt_nodes_.empty()) rename_alt_nodes_(sample_names_.front() + ".");  // <sample>.A<n>, as every segment of a sample

    if (!vcf_files.empty()) {
        stage_stream() << "Summarizing the haplotype collapse ...\n";
        log_stream() << "  - VCF alleles added: " << variant_stats.alleles << "\n";
    }
}

void GfaCtgCollapser::collect_read_placements_(
    const std::string& utg_file,
    const std::string& name_prefix,
    std::vector<ReadPlacement>& rows,
    std::unordered_map<std::string, uint64_t>& utg_lengths
) const {
    rows.reserve(rows.size() + alignments_.size() * 2);
    for (const GfaAlignment& alignment : alignments_) {
        rows.push_back({
            nodes_[alignment.unitig_node_id].name, name_prefix + gfa_name_check::normalize_name(alignment.read_name),
            alignment.position_on_unitig, alignment.read_start_pos, alignment.read_end_pos, alignment.read_is_rev
        });
    }

    GzChunkReader reader(utg_file, threads_);
    std::string line;
    uint64_t line_no = 0;
    while (reader.readLine(line)) {
        ++line_no;
        if (line.compare(0, 2, "S\t") == 0) {  // the unitig length: LN, else the sequence
            const size_t name_end = line.find('\t', 2), seq_end = std::min(line.find('\t', name_end + 1), line.size());
            const size_t ln = line.find("\tLN:i:", seq_end);
            utg_lengths[name_prefix + line.substr(2, name_end - 2)] = ln == std::string::npos ? seq_end - name_end - 1 : std::stoull(line.substr(ln + 6));
        }
        if (line.compare(0, 2, "A\t") != 0) continue;
        std::istringstream in(line);
        char type = 0, strand = '+';
        std::string unitig, read;
        ReadPlacement row;
        in >> type >> unitig >> row.node_beg >> strand >> read >> row.read_beg >> row.read_end;
        if (!in) {
            error_stream() << "Invalid read placement (A line) in " << utg_file << " at line " << line_no << "\n";
            std::exit(1);
        }
        row.node = name_prefix + unitig;
        row.read = name_prefix + gfa_name_check::normalize_name(read);
        row.reverse = strand == '-';
        rows.push_back(std::move(row));
    }
}

void GfaCtgCollapser::save_read_map_(std::vector<ReadPlacement> rows, const std::string& file, uint32_t threads) {
    stage_stream() << "Writing read placements on contigs and unitigs to " << std::filesystem::path(file).filename().string() << " ...\n";
    log_stream() << "  - Read placements: " << rows.size() << "\n";
    std::sort(rows.begin(), rows.end(), [](const ReadPlacement& a, const ReadPlacement& b) {
        return std::tie(a.node, a.node_beg, a.read, a.read_beg) < std::tie(b.node, b.node_beg, b.read, b.read_beg);
    });
    SAVE out(file, threads);
    for (const ReadPlacement& row : rows) {
        const uint32_t length = row.read_end > row.read_beg ? row.read_end - row.read_beg : 0;
        out.save(
            row.node + ':' + std::to_string(row.node_beg) + '-' + std::to_string(row.node_beg + length) + "+\t" +
            row.read + ':' + std::to_string(row.read_beg) + '-' + std::to_string(row.read_end) + (row.reverse ? "-\n" : "+\n")
        );
    }
}

constexpr const char* STEP_FILES[] = {".reads.map.gz", ".paf.gz", ".all.paf.gz", ".collapse.map.gz", ".bubbles.noseq.gfa.gz", ".collapse.noseq.gfa.gz", ".collapse.gfa.gz"};

// <prefix>.tmp/<name>.*
std::string GfaCtgCollapser::start_step(const std::string& prefix) {
    std::filesystem::remove_all(prefix + ".tmp");
    std::filesystem::create_directory(prefix + ".tmp");
    return prefix + ".tmp/" + std::filesystem::path(prefix).filename().string();
}

// Move the files of a finished step out of <prefix>.tmp/
void GfaCtgCollapser::finish_step(const std::string& prefix) {
    const std::string tmp_prefix = prefix + ".tmp/" + std::filesystem::path(prefix).filename().string();
    for (const char* file : STEP_FILES) {
        if (std::filesystem::exists(tmp_prefix + file)) std::filesystem::rename(tmp_prefix + file, prefix + file);
        else std::filesystem::remove(prefix + file);  // written by an older run, not by this one
    }
    std::filesystem::remove(prefix + ".tmp");
}

// A finished step: its .collapse.gfa.gz exists and is not older than the file of the step before it, so a step an older run left behind a redone one is redone too
bool GfaCtgCollapser::step_done(const std::string& prefix, const std::string& previous_file) {
    const std::string file = prefix + ".collapse.gfa.gz";
    return std::filesystem::exists(file) && (previous_file.empty() || std::filesystem::last_write_time(file) >= std::filesystem::last_write_time(previous_file));
}

std::vector<std::string> GfaCtgCollapser::build_ctg_graph(const CollapseOpts& options) const {
    const auto& utg_files = options.input.utgFiles;
    const auto& hap1_files = options.input.ctg1Files;
    const auto& hap2_files = options.input.ctg2Files;
    const auto& sample_names = options.input.sampleNames;
    const auto& vcf_files = options.input.vcfFiles;

    std::vector<std::string> names = sample_names;
    if (names.empty()) {
        names.reserve(hap1_files.size());
        for (const std::string& file : hap1_files) names.push_back(file_prefix_(file));
    }

    std::unordered_set<std::string> used_names;
    std::vector<std::string> outputs;
    std::vector<std::string> output_names;
    outputs.reserve(hap1_files.size());
    output_names.reserve(hap1_files.size());

    // ------ Collapse the two haplotypes of each sample ------
    for (size_t i = 0; i < hap1_files.size(); ++i) {
        const std::string base_name = names[i].empty() ? "sample" + std::to_string(i + 1) : names[i];
        std::string unique_name = base_name;
        for (uint32_t suffix = 1; !used_names.insert(unique_name).second; ++suffix) {
            unique_name = base_name + "_" + std::to_string(suffix);
        }
        if (unique_name != base_name) {
            warning_stream() << "  ! Sample name " << base_name << " is used more than once; renamed to " << unique_name << "\n";
        }

        const std::string sample_prefix = options.prefix + "." + unique_name;
        const std::vector<std::string> sample_vcf = vcf_files.empty() || vcf_files[i].empty()
            ? std::vector<std::string>{}
            : std::vector<std::string>{vcf_files[i]};
        const std::string previous = outputs.empty() ? std::string() : outputs.back();
        outputs.push_back(sample_prefix + ".collapse.gfa.gz");
        output_names.push_back(unique_name);

        stage_stream() << "Processing sample " << (i + 1) << '/' << hap1_files.size() << " (" << unique_name << ") ...\n";
        if (options.resume && step_done(sample_prefix, previous)) {
            log_stream() << "  - Reused from an earlier run (--resume): " << outputs.back() << "\n";
            continue;
        }

        const std::string tmp_prefix = start_step(sample_prefix);
        GfaCtgCollapser sample(*this);
        sample.load_haplotypes({hap1_files[i]}, {hap2_files[i]}, {unique_name}, !sample_vcf.empty());
        sample.namespace_segment_names_(unique_name + ".");  // <sample>.<name>: no two samples share a segment name

        // Read placements use the final segment names so they chain with <sample>.collapse.map.
        std::vector<ReadPlacement> read_placements;
        std::unordered_map<std::string, uint64_t> utg_lengths;
        sample.collect_read_placements_(utg_files[i], unique_name + ".", read_placements, utg_lengths);
        std::unordered_map<std::string, std::vector<UtgBlock>> utg_blocks = sample.build_utg_blocks_(read_placements, utg_lengths, unique_name.size() + 1);
        save_read_map_(std::move(read_placements), tmp_prefix + ".reads.map.gz", threads_);

        sample.merge_haplotypes(
            sample_vcf, tmp_prefix, options.ctg_anchor_cov,
            options.ctg_short, options.anchor_only
        );
        for (GfaPath& path : sample.paths_) {
            const auto found = utg_blocks.find(path.name);
            if (found != utg_blocks.end()) path.utg_blocks = std::move(found->second);
        }
        if (hap1_files.size() == 1) sample.drop_unmerged_contigs_();
        sample.save_to_disk(tmp_prefix + ".collapse.gfa.gz", true, false, true, options.command_line);
        sample.save_to_disk(tmp_prefix + ".collapse.noseq.gfa.gz", true, false, false, options.command_line);
        finish_step(sample_prefix);
    }
    if (outputs.size() == 1) return outputs;

    // ------ Merge the samples ------
    const std::string merged_prefix = options.prefix + ".iter0";
    stage_stream() << "Collapsing the samples into one graph ...\n";
    if (options.resume && step_done(merged_prefix, outputs.back())) {
        log_stream() << "  - Reused from an earlier run (--resume): " << merged_prefix << ".collapse.gfa.gz\n";
    } else {
        GfaCtgCollapser combined(*this);
        combined.merge_samples_(
            outputs, output_names, start_step(merged_prefix),
            options.ctg_short, options.command_line
        );
        finish_step(merged_prefix);
    }
    return {merged_prefix + ".collapse.gfa.gz"};
}

// The colinear hits of each query on each reference strand; a short path needs min_cov of it covered by its longest hit, or its colinear hits if both are short or colinear_cover
std::vector<GfaCtgCollapser::PathPair> GfaCtgCollapser::build_path_pairs_(
    std::vector<std::vector<PathHit>> hits,
    const std::vector<AlignedPath>& aligned_paths,
    uint32_t ctg_short,
    bool colinear_cover
) const {
    // A side stretch or an anchored contig is part of a component, not a short contig
    const auto is_short = [&](uint32_t id) {
        return ctg_short > 0 && aligned_paths[id].owner == UINT32_MAX && aligned_paths[id].sequence.size() <= ctg_short;
    };

    std::vector<PathPair> pairs;
    for (uint32_t qid = 0; qid < hits.size() && qid < aligned_paths.size(); ++qid) {
        const uint32_t query_len = static_cast<uint32_t>(aligned_paths[qid].sequence.size());
        std::map<std::pair<uint32_t, bool>, std::vector<PathHit>> pair_hits;
        for (PathHit& hit : hits[qid]) {
            if (hit.rid < aligned_paths.size()) pair_hits[{hit.rid, hit.reverse}].push_back(std::move(hit));
        }

        for (auto& item : pair_hits) {
            std::vector<PathHit>& candidates = item.second;
            const uint32_t rid = item.first.first;
            const uint64_t ref_len = aligned_paths[rid].sequence.size();
            std::vector<std::pair<uint32_t, uint32_t>> query_intervals, ref_intervals;
            query_intervals.reserve(candidates.size());
            ref_intervals.reserve(candidates.size());
            for (const PathHit& candidate : candidates) {
                query_intervals.emplace_back(candidate.raw_query_beg, candidate.raw_query_end);
                ref_intervals.emplace_back(candidate.ref_beg, candidate.ref_end);
            }
            const uint64_t support_span = std::min(
                interval_union_length(std::move(query_intervals)),
                interval_union_length(std::move(ref_intervals))
            );

            std::sort(candidates.begin(), candidates.end(), [](const PathHit& a, const PathHit& b) {
                const uint32_t a_len = std::min(a.ref_end - a.ref_beg, a.query_end - a.query_beg);
                const uint32_t b_len = std::min(b.ref_end - b.ref_beg, b.query_end - b.query_beg);
                if (a_len != b_len) return a_len > b_len;
                if (a.matches != b.matches) return a.matches > b.matches;
                if (a.mapq != b.mapq) return a.mapq > b.mapq;
                return std::tie(a.ref_beg, a.query_beg) < std::tie(b.ref_beg, b.query_beg);
            });

            const bool short_query = is_short(qid), short_reference = is_short(rid);
            PathPair pair;
            pair.qid = qid;
            pair.rid = rid;
            pair.short_component = short_query || short_reference;
            std::vector<std::pair<uint32_t, uint32_t>> chain_query, chain_ref;
            for (PathHit& candidate : candidates) {
                bool accepted = true, colinear = true;
                for (const PathHit& selected : pair.hits) {
                    if ((candidate.ref_beg < selected.ref_beg) != (candidate.query_beg < selected.query_beg)) {
                        colinear = false;
                        break;
                    }
                    const bool query_overlap = intervals_overlap_(
                        candidate.query_beg, candidate.query_end, selected.query_beg, selected.query_end
                    );
                    const bool ref_overlap = intervals_overlap_(
                        candidate.ref_beg, candidate.ref_end, selected.ref_beg, selected.ref_end
                    );
                    if (accepted && (query_overlap || ref_overlap)) {
                        MmWfaHit hit{
                            candidate.ref_beg, candidate.ref_end,
                            candidate.query_beg, candidate.query_end,
                            candidate.mapq, candidate.cigar
                        };
                        const MmWfaHit occupied{
                            selected.ref_beg, selected.ref_end,
                            selected.query_beg, selected.query_end,
                            selected.mapq, {}
                        };
                        if (!trim_small_overlap_(hit, occupied)) {
                            colinear = query_overlap && ref_overlap;
                            accepted = false;
                            if (!colinear) break;
                            continue;
                        }
                        candidate.ref_beg = hit.r_beg;
                        candidate.ref_end = hit.r_end;
                        candidate.query_beg = hit.q_beg;
                        candidate.query_end = hit.q_end;
                        candidate.cigar = std::move(hit.cigar);
                        candidate.ops = CIGAR::parse(candidate.cigar);
                        CIGAR::mask_short_matches(candidate.ops, static_cast<uint32_t>(params_.min_eq));
                        candidate.matches = CIGAR::match_len(candidate.cigar);
                        candidate.block_len = std::max(
                            candidate.ref_end - candidate.ref_beg,
                            candidate.query_end - candidate.query_beg
                        );
                        if (candidate.reverse) {
                            candidate.raw_query_beg = query_len - candidate.query_end;
                            candidate.raw_query_end = query_len - candidate.query_beg;
                        } else {
                            candidate.raw_query_beg = candidate.query_beg;
                            candidate.raw_query_end = candidate.query_end;
                        }
                    }
                }
                if (!colinear) continue;
                chain_query.emplace_back(candidate.query_beg, candidate.query_end);
                chain_ref.emplace_back(candidate.ref_beg, candidate.ref_end);
                if (!accepted || !CIGAR::has_match(candidate.ops)) continue;
                pair.query_beg = std::min(pair.query_beg, candidate.query_beg);
                pair.query_end = std::max(pair.query_end, candidate.query_end);
                pair.raw_query_beg = std::min(pair.raw_query_beg, candidate.raw_query_beg);
                pair.raw_query_end = std::max(pair.raw_query_end, candidate.raw_query_end);
                pair.ref_beg = std::min(pair.ref_beg, candidate.ref_beg);
                pair.ref_end = std::max(pair.ref_end, candidate.ref_end);
                pair.matches += candidate.matches;
                pair.block_len += candidate.block_len;
                pair.hits.push_back(std::move(candidate));
            }
            if (pair.hits.empty()) continue;

            const bool both_short = short_query && short_reference;
            const PathHit& best = pair.hits.front();
            const uint64_t covered = both_short || colinear_cover
                ? std::min(interval_union_length(std::move(chain_query)), interval_union_length(std::move(chain_ref)))
                : std::min(best.ref_end - best.ref_beg, best.query_end - best.query_beg);
            const uint64_t shorter = std::min<uint64_t>(query_len, ref_len);
            const uint64_t short_len = both_short ? shorter : short_query ? query_len : ref_len;
            if (pair.short_component && covered < collapser_params_.min_cov * short_len) continue;
            const double ctg_end = collapser_params_.ctg_end;
            const uint64_t query_tolerance = std::max<uint64_t>(10'000, query_len * ctg_end);
            const uint64_t ref_tolerance = std::max<uint64_t>(10'000, ref_len * ctg_end);
            const bool end_join = ctg_end > 0.0 && (
                (pair.query_beg <= query_tolerance && ref_len - pair.ref_end <= ref_tolerance) ||
                (query_len - pair.query_end <= query_tolerance && pair.ref_beg <= ref_tolerance)
            );
            pair.span = pair.short_component ? covered : support_span;
            pair.strong = pair.short_component || pair.span >= collapser_params_.ctg_cov * shorter || end_join;
            pairs.push_back(std::move(pair));
        }
    }
    return pairs;
}

// Placement: a contig goes to the target its longest hits cover min_cov of: one strand per reference, no base twice
std::vector<std::vector<GfaCtgCollapser::PathHit>> GfaCtgCollapser::select_placement_hits_(
    std::vector<std::vector<PathHit>> hits,
    const std::vector<AlignedPath>& aligned_paths
) const {
    std::vector<PathPair> pairs = build_path_pairs_(std::move(hits), aligned_paths, 0, false);
    std::sort(pairs.begin(), pairs.end(), [](const PathPair& a, const PathPair& b) {
        if (a.span != b.span) return a.span > b.span;
        if (a.matches != b.matches) return a.matches > b.matches;
        return std::tie(a.qid, a.rid) < std::tie(b.qid, b.rid);
    });
    std::vector<std::pair<uint32_t, PathHit*>> ranked;  // query, hit
    for (PathPair& pair : pairs) {
        for (PathHit& hit : pair.hits) ranked.emplace_back(pair.qid, &hit);
    }
    std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) {
        return a.second->raw_query_end - a.second->raw_query_beg > b.second->raw_query_end - b.second->raw_query_beg;
    });
    std::vector<std::map<uint32_t, std::vector<const PathHit*>>> kept(aligned_paths.size());  // query -> target -> its hits there
    for (const auto& [qid, hit] : ranked) {
        std::vector<const PathHit*>& here = kept[qid][aligned_paths[hit->rid].target];
        const bool conflict = std::any_of(here.begin(), here.end(), [&](const PathHit* other) {
            return (other->rid == hit->rid && other->reverse != hit->reverse) ||
                (other->raw_query_beg < hit->raw_query_end && hit->raw_query_beg < other->raw_query_end);
        });
        if (!conflict) here.push_back(hit);
    }
    std::vector<std::vector<PathHit>> selected(aligned_paths.size());
    for (uint32_t qid = 0; qid < aligned_paths.size(); ++qid) {
        const std::vector<const PathHit*>* chosen = nullptr;
        size_t covering = 0;  // targets whose hits kept cover min_cov of the query
        for (const auto& [target, hits] : kept[qid]) {
            uint64_t covered = 0;
            for (const PathHit* hit : hits) covered += hit->raw_query_end - hit->raw_query_beg;
            if (static_cast<double>(covered) / aligned_paths[qid].sequence.size() < collapser_params_.min_cov) continue;
            chosen = &hits;
            ++covering;
        }
        if (covering > 1) {
            warning_stream() << "  ! Contig " << aligned_paths[qid].name << " is covered by alignments to more than one component; not placed\n";
        } else if (chosen) {
            for (const PathHit* hit : *chosen) selected[qid].push_back(*hit);
        }
    }
    return selected;
}

// Sample mode: strong pairs join components, a short contig joins the one it fits best, and each query keeps its hits
// within its group, the backbones first and then the side stretches
std::vector<std::vector<GfaCtgCollapser::PathHit>> GfaCtgCollapser::select_sample_hits_(
    std::vector<std::vector<PathHit>> hits,
    const std::vector<AlignedPath>& aligned_paths,
    uint32_t ctg_short,
    bool colinear_cover
) const {
    const auto is_short = [&](uint32_t id) {  // as in build_path_pairs_
        return ctg_short > 0 && aligned_paths[id].owner == UINT32_MAX && aligned_paths[id].sequence.size() <= ctg_short;
    };
    std::vector<PathPair> pairs = build_path_pairs_(std::move(hits), aligned_paths, ctg_short, colinear_cover);
    std::sort(pairs.begin(), pairs.end(), [](const PathPair& a, const PathPair& b) {
        if (a.strong != b.strong) return a.strong > b.strong;
        if (a.short_component != b.short_component) return a.short_component < b.short_component;
        if (a.short_component && b.short_component) {
            const uint64_t lhs = a.matches * b.block_len;
            const uint64_t rhs = b.matches * a.block_len;
            if (lhs != rhs) return lhs > rhs;
        }
        if (a.span != b.span) return a.span > b.span;
        if (a.matches != b.matches) return a.matches > b.matches;
        return std::tie(a.qid, a.rid) < std::tie(b.qid, b.rid);
    });

    std::vector<uint32_t> component_groups(aligned_paths.size());
    for (uint32_t i = 0; i < component_groups.size(); ++i) component_groups[i] = i;

    // A side stretch stands for the backbone of its component in the groups, but binds no long backbones together
    const auto owner_of = [&](uint32_t id) { return aligned_paths[id].owner == UINT32_MAX ? id : aligned_paths[id].owner; };
    const auto stretch_pair = [&](const PathPair& pair) {
        return aligned_paths[pair.qid].owner != UINT32_MAX || aligned_paths[pair.rid].owner != UINT32_MAX;
    };
    for (const PathPair& pair : pairs) {
        if (pair.strong && !pair.short_component && !stretch_pair(pair)) {
            merge_component_groups(component_groups, pair.qid, pair.rid);
        }
    }

    const auto bound_path = [&](const PathPair& pair) {
        const bool short_query = is_short(pair.qid), short_reference = is_short(pair.rid);
        if (short_query != short_reference) return short_query ? pair.qid : pair.rid;
        return aligned_paths[pair.qid].sequence.size() <= aligned_paths[pair.rid].sequence.size() ? pair.qid : pair.rid;
    };
    struct RootScore {
        uint64_t span{0};
        uint64_t matches{0};
        uint64_t partner_len{0};
    };
    std::vector<std::unordered_map<uint32_t, RootScore>> short_scores(aligned_paths.size());
    for (const PathPair& pair : pairs) {
        if (!pair.short_component) continue;
        const uint32_t bound = bound_path(pair), partner = owner_of(bound == pair.qid ? pair.rid : pair.qid);
        RootScore& score = short_scores[bound][component_root(component_groups, partner)];
        score.span += pair.span;
        score.matches += pair.matches;
        score.partner_len = std::max<uint64_t>(score.partner_len, aligned_paths[partner].sequence.size());
    }

    std::vector<uint32_t> short_group(aligned_paths.size(), UINT32_MAX);
    static constexpr uint64_t SIMILAR_SUPPORT_PERCENT = 95;
    for (uint32_t component = 0; component < short_scores.size(); ++component) {
        RootScore best;
        for (const auto& item : short_scores[component]) {
            const uint64_t larger_span = std::max(item.second.span, best.span);
            const uint64_t smaller_span = std::min(item.second.span, best.span);
            const bool similar_span =
                larger_span == 0 || smaller_span * 100 >= larger_span * SIMILAR_SUPPORT_PERCENT;
            const bool better =
                short_group[component] == UINT32_MAX ||
                (!similar_span && item.second.span > best.span) ||
                (similar_span && item.second.partner_len > best.partner_len) ||
                (similar_span && item.second.partner_len == best.partner_len && item.second.span > best.span) ||
                (item.second.span == best.span && item.second.partner_len == best.partner_len &&
                 item.second.matches > best.matches) ||
                (item.second.span == best.span && item.second.partner_len == best.partner_len &&
                 item.second.matches == best.matches && item.first < short_group[component]);
            if (better) {
                short_group[component] = item.first;
                best = item.second;
            }
        }
    }

    for (const PathPair& pair : pairs) {
        if (!pair.short_component) continue;
        const uint32_t bound = bound_path(pair), partner = owner_of(bound == pair.qid ? pair.rid : pair.qid);
        if (component_root(component_groups, short_group[bound]) != component_root(component_groups, partner)) continue;
        merge_component_groups(component_groups, owner_of(pair.qid), owner_of(pair.rid));
    }

    std::vector<uint32_t> group_sizes(aligned_paths.size(), 0), long_sizes(aligned_paths.size(), 0);
    for (uint32_t component = 0; component < aligned_paths.size(); ++component) {
        const uint32_t root = component_root(component_groups, component);
        ++group_sizes[root];
        long_sizes[root] += !is_short(component);
    }
    std::vector<std::vector<uint32_t>> orphan_targets(aligned_paths.size());
    for (const PathPair& pair : pairs) {
        orphan_targets[owner_of(pair.qid)].push_back(owner_of(pair.rid));
        orphan_targets[owner_of(pair.rid)].push_back(owner_of(pair.qid));
    }
    for (uint32_t component = 0; component < aligned_paths.size(); ++component) {
        const uint32_t root = component_root(component_groups, component);
        if (aligned_paths[component].owner != UINT32_MAX || orphan_targets[component].empty()) continue;
        if (group_sizes[root] != 1 && (is_short(component) || long_sizes[root] != 1)) continue;

        uint32_t target_root = UINT32_MAX;
        bool ambiguous = false, long_target = false;
        for (uint32_t target : orphan_targets[component]) {
            const uint32_t candidate_root = component_root(component_groups, target);
            if (candidate_root == root) continue;
            if (target_root == UINT32_MAX) target_root = candidate_root;
            else if (target_root != candidate_root) {
                ambiguous = true;
                break;
            }
            long_target |= !is_short(target);
        }
        if (!ambiguous && target_root != UINT32_MAX && (group_sizes[root] == 1 || long_target)) {
            merge_component_groups(component_groups, target_root, component);
            group_sizes[target_root] += group_sizes[root];
            long_sizes[target_root] += long_sizes[root];
            group_sizes[root] = long_sizes[root] = 0;
        }
    }

    // The backbones take their hits first; the side stretches then add theirs where the query bases are free
    std::vector<std::vector<PathHit>> selected(aligned_paths.size());
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> taken(aligned_paths.size());  // query -> bases its hits hold
    ScopedIntervalIndex query_occupied, ref_occupied;
    for (const bool stretches : {false, true}) {
        for (PathPair& pair : pairs) {
            if (stretch_pair(pair) != stretches) continue;
            if (component_root(component_groups, owner_of(pair.qid)) != component_root(component_groups, owner_of(pair.rid))) continue;
            const uint64_t pair_key = (static_cast<uint64_t>(pair.qid) << 32) | pair.rid;
            for (PathHit& hit : pair.hits) {
                if (!interval_free(query_occupied, pair_key, hit.raw_query_beg, hit.raw_query_end) || !interval_free(ref_occupied, pair_key, hit.ref_beg, hit.ref_end)) continue;
                if (stretches && std::any_of(taken[pair.qid].begin(), taken[pair.qid].end(), [&](const auto& held) {
                    return held.first < hit.raw_query_end && hit.raw_query_beg < held.second;
                })) continue;
                add_interval(query_occupied, pair_key, hit.raw_query_beg, hit.raw_query_end);
                add_interval(ref_occupied, pair_key, hit.ref_beg, hit.ref_end);
                taken[pair.qid].emplace_back(hit.raw_query_beg, hit.raw_query_end);
                selected[pair.qid].push_back(std::move(hit));
            }
        }
    }

    for (std::vector<PathHit>& query_hits : selected) {
        std::sort(query_hits.begin(), query_hits.end(), [](const PathHit& a, const PathHit& b) {
            return std::tie(a.query_beg, a.query_end, a.rid) < std::tie(b.query_beg, b.query_end, b.rid);
        });
    }
    return selected;
}

// The sample with the longest component N50, or the one given; its N50 goes to reference_n50
uint32_t GfaCtgCollapser::select_reference_sample_(
    const std::vector<AlignedPath>& aligned_paths,
    uint64_t& reference_n50,
    uint32_t reference_sample
) {
    uint32_t sample_count = 0;
    for (const AlignedPath& aligned : aligned_paths) {
        sample_count = std::max(sample_count, aligned.sample + 1);
    }

    std::vector<std::vector<uint64_t>> lengths(sample_count);
    std::vector<uint64_t> totals(sample_count, 0);
    for (const AlignedPath& aligned : aligned_paths) {
        if (aligned.owner != UINT32_MAX && aligned.owner != aligned.id) continue;  // side stretches are no components
        const uint64_t length = aligned.sequence.size();
        lengths[aligned.sample].push_back(length);
        totals[aligned.sample] += length;
    }

    uint32_t best_sample = 0;
    uint64_t best_n50 = 0;
    for (uint32_t sample = 0; sample < sample_count; ++sample) {
        const uint64_t n50 = compute_n50(std::move(lengths[sample]));
        const bool best = reference_sample != UINT32_MAX
            ? sample == reference_sample
            : n50 > best_n50 || (n50 == best_n50 && totals[sample] > totals[best_sample]);
        if (best) {
            best_sample = sample;
            best_n50 = n50;
        }
    }
    reference_n50 = best_n50;
    return best_sample;
}

// Align the queries onto the references and keep the hits that join components (sample mode) or place contigs
std::vector<GfaCtgCollapser::BubbleAlignment> GfaCtgCollapser::align_queries_(
    const std::vector<AlignedPath>& aligned_paths,
    const std::vector<std::string>& sample_names,
    const std::string& prefix,
    uint32_t ctg_short,
    bool colinear_cover,
    const std::unordered_map<std::string, uint32_t>* query_targets,
    ContigTarget direction,
    uint32_t reference_sample
) {
    if (aligned_paths.empty()) return {};

    mm_idxopt_t index_options;
    mm_mapopt_t map_options;
    mm_set_opt(nullptr, &index_options, &map_options);
    if (mm_set_opt(params_.mm2_preset.c_str(), &index_options, &map_options) < 0) {
        error_stream() << "Invalid minimap2 preset: " << params_.mm2_preset << "\n";
        std::exit(1);
    }
    index_options.k = static_cast<short>(alignment_options_.chain.k);
    index_options.w = static_cast<short>(alignment_options_.chain.w);
    map_options.flag |= MM_F_CIGAR | MM_F_EQX;
    map_options.best_n = static_cast<short>(alignment_options_.anchor.max_kept);
    map_options.zdrop = alignment_options_.extend.dyn_zdrop;
    map_options.mid_occ_frac = alignment_options_.chain.mid_occ_frac;
    map_options.min_mid_occ = std::min(map_options.min_mid_occ, alignment_options_.chain.max_mid_occ - 1);
    map_options.max_mid_occ = alignment_options_.chain.max_mid_occ;
    map_options.mid_occ = 0;

    SAVE paf(prefix + ".paf.gz", threads_);
    SAVE paf_all(prefix + ".all.paf.gz", threads_);
    const auto save_hit = [&](SAVE& out, uint32_t qid, const PathHit& hit) {
        const AlignedPath& query = aligned_paths[qid];
        const AlignedPath& ref = aligned_paths[hit.rid];
        std::ostringstream line;
        line << query.name << '\t' << query.sequence.size() << '\t'
             << hit.raw_query_beg << '\t' << hit.raw_query_end << '\t'
             << (hit.reverse ? '-' : '+') << '\t' << ref.name << '\t' << ref.sequence.size() << '\t'
             << hit.ref_beg << '\t' << hit.ref_end << '\t' << hit.matches << '\t' << hit.block_len << '\t'
             << static_cast<unsigned>(hit.mapq) << "\ttp:A:P\tcg:Z:" << hit.cigar << '\n';
        out.save(line.str());
    };

    // The hits of each query on the references that pass mapq, match ratio, exact-match and length filters, by query id
    const auto map_queries = [&](const std::vector<const AlignedPath*>& references, std::vector<const AlignedPath*> queries) {
        std::vector<std::vector<PathHit>> hits(aligned_paths.size());
        std::stable_sort(queries.begin(), queries.end(), [](const AlignedPath* a, const AlignedPath* b) {
            return a->sequence.size() > b->sequence.size();
        });
        std::vector<const char*> ref_sequences, ref_names;
        ref_sequences.reserve(references.size());
        ref_names.reserve(references.size());
        for (const AlignedPath* ref : references) {
            ref_sequences.push_back(ref->sequence.c_str());
            ref_names.push_back(ref->name.c_str());
        }
        const int hpc = (index_options.flag & MM_I_HPC) ? 1 : 0;
        mm_idx_t* index = mm_idx_str(
            index_options.w, index_options.k, hpc, index_options.bucket_bits,
            static_cast<int>(references.size()), ref_sequences.data(), ref_names.data()
        );
        if (!index) {
            error_stream() << "Failed to build the minimap2 index of the component paths\n";
            std::exit(1);
        }
        mm_mapopt_t round_options = map_options;
        mm_mapopt_update(&round_options, index);

        ThreadPool pool(alignment_options_.align.threads);
        ProgressTracker progress(queries.size());
        pool.parallel_for(queries.size(), [&](size_t query_id) {
            const AlignedPath* query = queries[query_id];
            std::vector<PathHit>& result = hits[query->id];
            mm_mapopt_t query_options = round_options;
            mm_tbuf_t* buffer = mm_tbuf_init();
            int count = 0;
            mm_reg1_t* regs = mm_map(
                index, static_cast<int>(query->sequence.size()), query->sequence.c_str(),
                &count, buffer, &query_options, query->name.c_str()
            );
            result.reserve(count);
            for (int i = 0; i < count; ++i) {
                const mm_reg1_t& hit = regs[i];
                if (!hit.p || hit.rid < 0 || static_cast<size_t>(hit.rid) >= references.size()) continue;
                if (hit.mapq < params_.min_mapq || hit.parent != hit.id) continue;  // filter based on mapping quality
                const mm_extra_t* extra = static_cast<const mm_extra_t*>(hit.p);
                if (!extra || extra->n_cigar == 0) continue;

                PathHit candidate;
                candidate.rid = static_cast<uint32_t>(hit.rid);
                candidate.ref_beg = static_cast<uint32_t>(hit.rs);
                candidate.ref_end = static_cast<uint32_t>(hit.re);
                candidate.raw_query_beg = static_cast<uint32_t>(hit.qs);
                candidate.raw_query_end = static_cast<uint32_t>(hit.qe);
                candidate.reverse = hit.rev;
                candidate.query_beg = hit.rev ? static_cast<uint32_t>(query->sequence.size() - hit.qe) : candidate.raw_query_beg;
                candidate.query_end = hit.rev ? static_cast<uint32_t>(query->sequence.size() - hit.qs) : candidate.raw_query_end;
                candidate.matches = static_cast<uint32_t>(hit.mlen);
                candidate.block_len = static_cast<uint32_t>(hit.blen);
                candidate.mapq = hit.mapq;
                candidate.cigar = CIGAR::to_string(extra->cigar, extra->n_cigar);
                candidate.ops = CIGAR::parse(candidate.cigar);
                if (candidate.ops.empty() || CIGAR::match_ratio(candidate.cigar) < params_.min_match) continue;  // filter based on match ratio
                if (!CIGAR::mask_short_matches(candidate.ops, static_cast<uint32_t>(params_.min_eq))) continue;

                const AlignedPath& ref = *references[candidate.rid];
                if (query_targets && query->target != UINT32_MAX && (ref.target == query->target) != (direction == ContigTarget::into)) continue;
                const uint32_t span = std::max(
                    candidate.ref_end - candidate.ref_beg,
                    candidate.query_end - candidate.query_beg
                );
                const uint32_t aligned_len = aligned_length_(
                    candidate.ref_beg, candidate.ref_end,
                    candidate.query_beg, candidate.query_end
                );
                if (!keep_homologous_alignment_(
                    aligned_len, ref.sequence.size(), query->sequence.size()
                )) continue;
                const uint64_t shorter = std::min(ref.sequence.size(), query->sequence.size());
                if (shorter > 0 && static_cast<double>(span) / shorter < params_.min_ali_ratio) continue;  // filter based on alignment ratio
                candidate.rid = ref.id;
                result.push_back(std::move(candidate));
            }
            if (regs) {
                for (int i = 0; i < count; ++i) std::free(regs[i].p);
                std::free(regs);
            }
            mm_tbuf_destroy(buffer);
            progress.hit();
        });
        pool.stop();
        mm_idx_destroy(index);
        progress.finish();
        return hits;
    };

    // ------ References and queries ------
    stage_stream() << (query_targets ? "Aligning contigs to the component paths ...\n" : "Aligning to the reference with the longest components ...\n");
    std::vector<const AlignedPath*> references;
    std::vector<const AlignedPath*> queries;
    uint32_t max_sample = 0;
    const auto sample_name = [&](uint32_t sample) { return sample < sample_names.size() ? sample_names[sample] : "sample" + std::to_string(sample + 1); };
    std::string aligning;
    if (query_targets) {
        for (const AlignedPath& aligned : aligned_paths) {
            if (query_targets->contains(aligned.name)) queries.push_back(&aligned);
            else references.push_back(&aligned);
        }
        log_stream() << "  - Component paths and divergent stretches: " << references.size() << '\n';
        log_stream() << "  - Contigs to place: " << queries.size() << '\n';
    } else {
        for (const AlignedPath& aligned : aligned_paths) max_sample = std::max(max_sample, aligned.sample);
        std::vector<std::vector<const AlignedPath*>> samples(max_sample + 1);
        for (const AlignedPath& aligned : aligned_paths) samples[aligned.sample].push_back(&aligned);

        uint64_t reference_n50 = 0;
        reference_sample = select_reference_sample_(aligned_paths, reference_n50, reference_sample);
        references = samples[reference_sample];
        queries.reserve(aligned_paths.size() - references.size());
        uint32_t others = 0, other = 0;
        for (uint32_t sample = 0; sample <= max_sample; ++sample) {
            if (sample == reference_sample || samples[sample].empty()) continue;
            queries.insert(queries.end(), samples[sample].begin(), samples[sample].end());
            ++others, other = sample;
        }
        std::ostringstream n50_text;
        n50_text << std::fixed << std::setprecision(2) << static_cast<double>(reference_n50) / 1'000'000.0;
        log_stream() << "  - Reference: " << sample_name(reference_sample) << " (component N50: " << n50_text.str() << " Mb)\n";
        aligning = (others == 1 ? sample_name(other) : "the other " + std::to_string(others) + " samples") + " to " + sample_name(reference_sample);
    }
    if (references.empty() || queries.empty()) {
        log_stream() << "  - Alignments kept: 0\n";
        log_stream() << "  - Alignments after splitting at node borders: 0\n";
        return {};
    }
    if (!aligning.empty()) log_stream() << "  - Aligning " << aligning << '\n';

    // ------ The queries onto the references ------
    std::vector<std::vector<PathHit>> hits = map_queries(references, queries);
    for (uint32_t qid = 0; qid < hits.size(); ++qid) {
        for (const PathHit& hit : hits[qid]) save_hit(paf_all, qid, hit);
    }
    std::vector<std::vector<PathHit>> selected = query_targets
        ? select_placement_hits_(std::move(hits), aligned_paths)
        : select_sample_hits_(std::move(hits), aligned_paths, ctg_short, colinear_cover);
    const auto count_hits = [](const std::vector<std::vector<PathHit>>& per_query) {
        size_t count = 0;
        for (const std::vector<PathHit>& query_hits : per_query) count += query_hits.size();
        return count;
    };
    log_stream() << "  - Alignments kept: " << count_hits(selected) << '\n';

    // ------ Components left alone, onto those of each earlier sample ------
    if (!query_targets && max_sample > 1) {
        const auto owner_of = [&](uint32_t id) { return aligned_paths[id].owner == UINT32_MAX ? id : aligned_paths[id].owner; };
        std::vector<uint8_t> joined(aligned_paths.size(), 0);
        for (uint32_t qid = 0; qid < selected.size(); ++qid) {
            for (const PathHit& hit : selected[qid]) joined[owner_of(qid)] = joined[owner_of(hit.rid)] = 1;
        }
        std::vector<const AlignedPath*> alone;
        for (const AlignedPath& aligned : aligned_paths) {
            if (!joined[owner_of(aligned.id)]) alone.push_back(&aligned);
        }
        const size_t alone_components = std::count_if(alone.begin(), alone.end(), [](const AlignedPath* aligned) {
            return aligned->owner == UINT32_MAX;
        });
        log_stream() << "  - Components with no kept alignment: " << alone_components << '\n';
        if (alone_components > 1) {
            std::vector<std::vector<const AlignedPath*>> alone_samples(max_sample + 1);
            for (const AlignedPath* aligned : alone) alone_samples[aligned->sample].push_back(aligned);
            hits.assign(aligned_paths.size(), {});
            for (uint32_t sample = 0; sample < max_sample; ++sample) {
                std::erase_if(alone, [&](const AlignedPath* aligned) { return aligned->sample == sample; });
                if (alone_samples[sample].empty() || alone.empty()) continue;
                log_stream() << "  - Aligning the components left alone to those of " << sample_name(sample) << '\n';
                std::vector<std::vector<PathHit>> sample_hits = map_queries(alone_samples[sample], alone);
                for (const AlignedPath* query : alone) {
                    hits[query->id].insert(
                        hits[query->id].end(),
                        std::make_move_iterator(sample_hits[query->id].begin()),
                        std::make_move_iterator(sample_hits[query->id].end())
                    );
                }
            }
            for (uint32_t qid = 0; qid < hits.size(); ++qid) {
                for (const PathHit& hit : hits[qid]) save_hit(paf_all, qid, hit);
            }
            std::vector<std::vector<PathHit>> selected_alone = select_sample_hits_(std::move(hits), aligned_paths, ctg_short, colinear_cover);
            log_stream() << "  - Alignments kept among these components: " << count_hits(selected_alone) << '\n';
            for (uint32_t qid = 0; qid < selected_alone.size(); ++qid) {
                selected[qid].insert(
                    selected[qid].end(),
                    std::make_move_iterator(selected_alone[qid].begin()),
                    std::make_move_iterator(selected_alone[qid].end())
                );
            }
        }
    }

    // ------ The kept hits, split at node borders ------
    std::vector<BubbleAlignment> alignments;
    for (uint32_t qid = 0; qid < selected.size(); ++qid) {
        const AlignedPath& query = aligned_paths[qid];
        for (PathHit& hit : selected[qid]) {
            const AlignedPath& ref = aligned_paths[hit.rid];
            std::vector<BubbleAlignment> split = split_path_alignment_(
                ref, query, hit.reverse, hit.ref_beg, hit.query_beg, hit.mapq, hit.ops
            );
            alignments.insert(
                alignments.end(), std::make_move_iterator(split.begin()), std::make_move_iterator(split.end())
            );
            save_hit(paf, qid, hit);
        }
    }
    log_stream() << "  - Alignments after splitting at node borders: " << alignments.size() << "\n";
    return alignments;
}

void GfaCtgCollapser::apply_path_alignments_(const std::string& prefix) {
    initialize_cuts_();
    dedup_aligns_();
    const auto groups = build_align_groups_();
    build_propagate_prune_cuts_(groups);
    build_rulemap_(groups);
    SegReplace::Expander expander = build_SegReplace_();
    GfaPathCycleGuard(*this).filter_rules(paths_, expander);
    expander.save_map(prefix + ".collapse.map.gz", threads_);
    expand_and_rewire_edges_(expander);
    rewrite_paths_(expander);
    remove_unused_nodes_();
    append_component_paths_();
}

std::unordered_set<std::string> GfaCtgCollapser::place_contigs(
    const std::unordered_map<std::string, uint32_t>& components,
    ContigTarget direction,
    const std::string& prefix,
    const Windows* windows
) {
    bool have_component_paths = false;
    for (const GfaPath& path : paths_) {
        if (is_global_component_path(path.name)) {
            have_component_paths = true;
            break;
        }
    }
    if (!have_component_paths) rebuild_component_paths();

    {
        const std::vector<AlignedPath> aligned_paths = build_aligned_paths_({}, &components, windows);
        bubble_aligns_ = align_queries_(aligned_paths, {}, prefix, 0, false, &components, direction);
    }

    // Existing component paths were mapping references; rebuild them from rewritten sample paths.
    paths_.erase(
        std::remove_if(paths_.begin(), paths_.end(), [](const GfaPath& path) {
            return is_component_path(path.name);
        }),
        paths_.end()
    );
    if (bubble_aligns_.empty()) {
        append_component_paths_();
        return {};
    }
    apply_path_alignments_(prefix);

    // A contig is placed where the collapse merged it into nodes that other P lines walk
    std::vector<uint8_t> walked(nodes_.size(), 0);
    for (const GfaPath& path : paths_) {
        if (is_component_path(path.name) || components.contains(path.name)) continue;
        for (Vertex vertex : path.vertices) walked[vertex.node()] = 1;
    }
    std::unordered_set<std::string> placed;
    for (const GfaPath& path : paths_) {
        if (!components.contains(path.name)) continue;
        if (std::any_of(path.vertices.begin(), path.vertices.end(), [&](Vertex vertex) { return walked[vertex.node()]; })) placed.insert(path.name);
    }
    stage_stream() << "Summarizing the placement ...\n";
    log_stream() << "  - Contigs placed: " << placed.size() << " of " << components.size() << "\n";
    return placed;
}

void GfaCtgCollapser::merge_samples_(
    const std::vector<std::string>& files,
    const std::vector<std::string>& sample_names,
    const std::string& prefix,
    uint32_t ctg_short,
    const std::string& command_line
) {
    load_from_GFA(files);
    build_component_index(false);  // side stretches go with the backbones of their components
    {
        const std::vector<AlignedPath> aligned_paths = build_aligned_paths_(sample_names);
        const size_t stretches = std::count_if(aligned_paths.begin(), aligned_paths.end(), [](const AlignedPath& aligned) { return aligned.owner != UINT32_MAX; });
        stage_stream() << "Collecting the component paths of the samples ...\n";
        log_stream() << "  - Samples: " << sample_names.size() << "\n";
        log_stream() << "  - Component paths: " << aligned_paths.size() - stretches << '\n';
        log_stream() << "  - Divergent contig stretches (--ctg_side): " << stretches << "\n";
        bubble_aligns_ = align_queries_(aligned_paths, sample_names, prefix, ctg_short, true);  // across samples a short contig adds up its colinear hits
    }

    if (bubble_aligns_.empty()) {
        warning_stream() << "  ! No alignments between the samples; the sample graphs are written together without collapsing\n";
        append_component_paths_();
    } else {
        apply_path_alignments_(prefix);
    }
    drop_unmerged_contigs_();
    save_to_disk(prefix + ".collapse.gfa.gz", true, false, true, command_line);
    save_to_disk(prefix + ".collapse.noseq.gfa.gz", true, false, false, command_line);
}

// Drop the contigs shorter than --ctg_min_len that merged with no other contig, once the samples are merged
void GfaCtgCollapser::drop_unmerged_contigs_() {
    const uint32_t ctg_min_len = collapser_params_.ctg_min_len;
    if (ctg_min_len == 0 || paths_.empty()) return;

    const std::vector<uint32_t>& component_ids = node_components();
    std::unordered_map<uint32_t, std::vector<uint64_t>> contig_lens;
    for (const GfaPath& path : paths_) {
        if (is_component_path(path.name)) continue;
        uint64_t length = 0;
        for (Vertex vertex : path.vertices) length += nodes_[vertex.node()].length;
        contig_lens[component_ids[path.vertices.front().node()]].push_back(length);
    }
    std::unordered_set<uint32_t> dropped;
    uint64_t short_contigs = 0, dropped_bp = 0;
    for (const auto& [component, lens] : contig_lens) {
        short_contigs += std::count_if(lens.begin(), lens.end(), [&](uint64_t length) { return length < ctg_min_len; });
        if (lens.size() > 1 || lens.front() >= ctg_min_len) continue;
        dropped.insert(component);
        dropped_bp += lens.front();
    }
    for (uint32_t sid = 0; sid < nodes_.size(); ++sid) {
        if (!nodes_[sid].deleted && dropped.contains(component_ids[sid])) delete_node_(NodeId(sid));
    }
    rebuild_after_edits_();
    std::erase_if(paths_, [&](const GfaPath& path) { return nodes_[path.vertices.front().node()].deleted; });

    stage_stream() << "Dropping contigs under " << format_size_arg_(ctg_min_len) << " that merged with no other contig (--ctg_min_len) ...\n";
    log_stream() << "  - Short contigs merged and kept: " << short_contigs - dropped.size() << "\n";
    log_stream() << "  - Contigs dropped: " << dropped.size() << "\n";
    log_stream() << "  - Sequence dropped: " << std::fixed << std::setprecision(2) << static_cast<double>(dropped_bp) / 1'000'000.0 << " Mb\n";
}


/* ================================================================================================================
 *                                      CTG COLLAPSE DEBUG START
 * ================================================================================================================ */
void CtgCollapseDebugger::inputs(
    const std::vector<std::string>& hap1_files,
    const std::vector<std::string>& hap2_files,
    const std::vector<std::string>& sample_names
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Input pairs: " << hap1_files.size() << '\n';
    for (size_t i = 0; i < hap1_files.size(); ++i) {
        debug_stream() << "  - sample=" << sample_names[i] << " c1=" << hap1_files[i] << " c2=" << hap2_files[i] << '\n';
    }
}

void CtgCollapseDebugger::anchor_decision(
    const GfaCtgCollapser& collapser,
    const GfaCtgCollapser::Anchor& anchor,
    const char* decision
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Anchor " << decision
                   << ": read=" << (anchor.read_name ? *anchor.read_name : "?")
                   << " c1=" << collapser.nodes_[anchor.a_sid].name << ':' << anchor.a_beg << '-' << anchor.a_end
                   << " c2=" << collapser.nodes_[anchor.b_sid].name << ':' << anchor.b_beg << '-' << anchor.b_end
                   << " orientation=" << (anchor.reverse ? "reverse" : "forward") << '\n';
}

void CtgCollapseDebugger::blocks(
    const GfaCtgCollapser& collapser,
    const std::vector<GfaCtgCollapser::AnchorBlock>& blocks,
    const char* stage
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Anchor blocks (" << stage << "): " << blocks.size() << '\n';
    for (const auto& block : blocks) {
        debug_stream() << "  - c1=" << collapser.nodes_[block.a_sid].name << ':' << block.a_beg << '-' << block.a_end
                       << " c2=" << collapser.nodes_[block.b_sid].name << ':' << block.b_beg << '-' << block.b_end
                       << " orientation=" << (block.reverse ? "reverse" : "forward")
                       << " anchors=" << block.anchors << '\n';
    }
}

void CtgCollapseDebugger::pair_score(
    const GfaCtgCollapser& collapser,
    NodeId a_sid,
    NodeId b_sid,
    uint64_t anchors,
    uint64_t span,
    bool selected
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Contig pair: c1=" << collapser.nodes_[a_sid].name
                   << " c2=" << collapser.nodes_[b_sid].name
                   << " anchors=" << anchors
                   << " span=" << span
                   << " selected_by_either_side=" << (selected ? "yes" : "no") << '\n';
}

void CtgCollapseDebugger::block_decision(
    const GfaCtgCollapser& collapser,
    const GfaCtgCollapser::AnchorBlock& block,
    const char* decision
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Block " << decision
                   << ": c1=" << collapser.nodes_[block.a_sid].name << ':' << block.a_beg << '-' << block.a_end
                   << " c2=" << collapser.nodes_[block.b_sid].name << ':' << block.b_beg << '-' << block.b_end
                   << " orientation=" << (block.reverse ? "reverse" : "forward")
                   << " anchors=" << block.anchors << '\n';
}

void CtgCollapseDebugger::alignment(
    const GfaCtgCollapser& collapser,
    const GfaCtgCollapser::AnchorBlock& block,
    size_t alignment_count
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Block alignment: c1=" << collapser.nodes_[block.a_sid].name
                   << ':' << block.a_beg << '-' << block.a_end
                   << " c2=" << collapser.nodes_[block.b_sid].name
                   << ':' << block.b_beg << '-' << block.b_end
                   << " orientation=" << (block.reverse ? "reverse" : "forward")
                   << " results=" << alignment_count << '\n';
}

void CtgCollapseDebugger::print_paths(const GfaCtgCollapser& collapser) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "GFA paths: " << collapser.paths_.size() << '\n';
    for (const GfaPath& path : collapser.paths_) {
        std::ostringstream out;
        out << "  - " << path.name << ':';
        for (Vertex vertex : path.vertices) {
            out << ' ' << collapser.vertex_name(vertex);
        }
        debug_stream() << out.str() << '\n';
    }
}
/* ================================================================================================================
 *                                       CTG COLLAPSE DEBUG END
 * ================================================================================================================ */
