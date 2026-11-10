#include "gfa_gapfill.hpp"
#include "gfa_gapfill_logger.hpp"
#include "../include/ThreadPool.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"

#include <algorithm>
#include <array>
#include <deque>
#include <future>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

// A link the walk may take from a vertex: its haplotypes, and the keys that order it among the others
struct Branch {
    Vertex vertex{Vertex::none()};
    uint32_t distance{UINT32_MAX};  // links to the sink
    uint64_t added_bp{0};
    double source_weight{0.0};      // the most bp the walk so far took from one of its haplotypes
    bool preferred{false}, continuous{false};
    std::span<const uint32_t> source_ids;
};

// The bp a step added to the walk and to each of its haplotypes, undone when the walk steps back
struct Step {
    uint64_t added_bp{0};
    uint32_t previous_source{UINT32_MAX};
    std::span<const uint32_t> source_ids;
    double source_share{0.0};
};

struct Frame {
    Vertex vertex{Vertex::none()};
    std::vector<Branch> branches;
    size_t next{0};
    Step step;
};

// The haplotype of a link the walk follows: the one it took most bp from so far, the preferred one on a tie
uint32_t choose_source(std::span<const uint32_t> source_ids, const std::vector<double>& source_weight, uint32_t preferred) {
    uint32_t best = UINT32_MAX;
    for (uint32_t source_id : source_ids) {
        if (best == UINT32_MAX || source_weight[source_id] > source_weight[best] || (source_weight[source_id] == source_weight[best] && source_id == preferred)) best = source_id;
    }
    return best;
}

// A walk read on the window's strand: its anchors (window index, walk index), increasing on both
struct AnchoredWalk {
    std::span<const Vertex> vertices;
    bool reverse{false};                                 // read backwards, each vertex flipped
    std::vector<std::pair<uint32_t, uint32_t>> anchors;

    // The vertices strictly between the anchors at window indexes i and j, on the window's strand; false without both
    bool slice(uint32_t i, uint32_t j, std::vector<Vertex>& out) const {
        const auto find = [&](uint32_t w) { const auto it = std::lower_bound(anchors.begin(), anchors.end(), std::make_pair(w, 0u)); return it != anchors.end() && it->first == w ? it->second : UINT32_MAX; };
        const uint32_t a = find(i), b = find(j);
        if (a == UINT32_MAX || b == UINT32_MAX) return false;
        out.clear();
        for (uint32_t p = a + 1; p < b; ++p) out.push_back(reverse ? vertices[vertices.size() - 1 - p].flip() : vertices[p]);
        return true;
    }
};

// Anchors a walk from its matches (walk index, window index, same strand): the strand with more (a tie: the walk's own)
AnchoredWalk anchor_walk(std::span<const Vertex> vertices, const std::vector<std::array<uint32_t, 3>>& matches) {
    AnchoredWalk walk{vertices, false, {}};
    const size_t same = std::count_if(matches.begin(), matches.end(), [](const auto& m) { return m[2]; });
    walk.reverse = matches.size() - same > same;
    std::vector<std::pair<uint32_t, uint32_t>> order;  // (index on the read walk, window index)
    for (const auto& [p, i, forward] : matches) {
        if (static_cast<bool>(forward) != walk.reverse) order.emplace_back(walk.reverse ? static_cast<uint32_t>(vertices.size()) - 1 - p : p, i);
    }
    std::sort(order.begin(), order.end());
    for (const auto& [p, i] : order) {  // in walk order, a match whose window index passes the last kept one
        if (walk.anchors.empty() || i > walk.anchors.back().first) walk.anchors.emplace_back(i, p);
    }
    return walk;
}

}  // namespace

// ================================================= Node-level gap filling =================================================
size_t GfaGapfill::build_fills_(
    std::vector<Candidate>& candidates,
    std::vector<size_t>& selected
) const {
    log_stream() << "Building the chosen gap fills ...\n";

    // ------------------------------------------------ Stable sample order ------------------------------------------------
    std::sort(selected.begin(), selected.end(), [&](size_t a_id, size_t b_id) {
        const Candidate& a = candidates[a_id];
        const Candidate& b = candidates[b_id];
        const Fragment& al = fragments_[a.left];
        const Fragment& bl = fragments_[b.left];
        if (al.sample != bl.sample) return al.sample < bl.sample;
        if (al.hap != bl.hap) return al.hap < bl.hap;
        if (al.component != bl.component) return al.component < bl.component;
        return std::tie(al.layout_start, a.left, a.right, a_id) <
            std::tie(bl.layout_start, b.left, b.right, b_id);
    });

    // ------------------------------------------------ Group work and contigs by sample ------------------------------------------------
    struct SampleWork {
        size_t begin{0}, end{0};
        std::vector<uint32_t> fragments;
    };
    std::vector<SampleWork> work;
    std::unordered_map<std::string, size_t> work_by_sample;
    for (size_t begin = 0; begin < selected.size();) {
        const std::string& sample = fragments_[candidates[selected[begin]].left].sample;
        size_t end = begin + 1;
        while (end < selected.size() && fragments_[candidates[selected[end]].left].sample == sample) ++end;
        work_by_sample.emplace(sample, work.size());
        work.push_back({begin, end, {}});
        begin = end;
    }
    for (uint32_t fragment_id = 0; fragment_id < fragments_.size(); ++fragment_id) {
        const Fragment& fragment = fragments_[fragment_id];
        if (fragment.length < params_.min_contig || part_phase_.count(fragment.sample) || fragment.trio_parent) continue;  // --part_phase and trio fills copy or walk: they need none of the sample's contigs
        const auto found = work_by_sample.find(fragment.sample);
        if (found != work_by_sample.end()) work[found->second].fragments.push_back(fragment_id);
    }

    // ------------------------------------------------ Build the samples' fills in parallel ------------------------------------------------
    size_t built = 0;
    if (!work.empty()) {
        ThreadPool pool(std::min<size_t>(params_.threads, work.size()));
        ProgressTracker progress(work.size());
        std::vector<std::future<size_t>> futures;
        futures.reserve(work.size());
        for (size_t work_id = 0; work_id < work.size(); ++work_id) {
            futures.emplace_back(pool.submit([&, work_id] {
                SampleWork& item = work[work_id];
                const size_t count = build_sample_fills_(
                    candidates, selected, item.begin, item.end, item.fragments
                );
                progress.hit();
                return count;
            }));
        }
        for (std::future<size_t>& future : futures) built += future.get();
        progress.finish();
        pool.stop();
    }

    // ------------------------------------------------ Debug lines of the fills, in order ------------------------------------------------
    for (size_t id : selected) {
        const Candidate& candidate = candidates[id];
        if (!candidate.fill) continue;
        const Fragment& left = fragments_[candidate.left];
        GfaGapfillDebugger::candidate(
            paths_[left.path_id].name,
            paths_[fragments_[candidate.right].path_id].name,
            paths_[fragments_[candidate.bridge].path_id].name,
            left.component,
            candidate.left_boundary.phase.similarity,
            candidate.right_boundary.phase.similarity,
            candidate.left_boundary.phase.target_bp,
            candidate.left_boundary.phase.bridge_bp,
            candidate.right_boundary.phase.target_bp,
            candidate.right_boundary.phase.bridge_bp,
            candidate.homolog_span,
            candidate.phase_score
        );
        std::vector<std::string> walk_vertices;
        if (DEBUG_ENABLED) {
            walk_vertices.reserve(candidate.fill->vertices.size());
            for (Vertex vertex : candidate.fill->vertices) walk_vertices.push_back(vertex_name(vertex));
        }
        GfaGapfillDebugger::node_walk(
            paths_[left.path_id].name,
            paths_[fragments_[candidate.right].path_id].name,
            paths_[fragments_[candidate.fill->taken_from].path_id].name,
            candidate.fill->length,
            candidate.fill->left_cut,
            candidate.fill->right_cut,
            walk_vertices
        );
    }

    std::cerr << '\n';
    return selected.size() - built;
}

// One sample's fills in order, hap1 first so that a hap2 fill sees hap1's joins; returns how many it built
size_t GfaGapfill::build_sample_fills_(
    std::vector<Candidate>& candidates,
    const std::vector<size_t>& selected,
    size_t begin,
    size_t end,
    const std::vector<uint32_t>& sample_fragments
) const {
    // ------------------------------------------------ Kept ranges: each joined contig up to its source, from its sink ------------------------------------------------
    std::vector<uint32_t> kept_from(fragments_.size(), 0), kept_to(fragments_.size(), UINT32_MAX);
    for (size_t i = begin; i < end; ++i) {
        const Candidate& candidate = candidates[selected[i]];
        kept_to[candidate.left] = candidate.left_boundary.target_pos;
        kept_from[candidate.right] = candidate.right_boundary.target_pos;
    }
    size_t built = 0;

    // ------------------------------------------------ The other haplotype's walks: hap1 is filled first, so a hap2 target sees hap1 cut to its kept ranges and hap1's joins, a hap1 target sees hap2 whole ------------------------------------------------
    const auto collect_other_walks = [&](size_t i) {
        const Fragment& left = fragments_[candidates[selected[i]].left];
        const bool cut = left.hap == 2;
        OtherWalks other_walks;
        for (uint32_t fragment_id : sample_fragments) {
            const Fragment& fragment = fragments_[fragment_id];
            if (fragment.hap == left.hap || fragment.component != left.component) continue;
            const uint32_t last = static_cast<uint32_t>(fragment.vertices.size()) - 1;
            const uint32_t from = cut ? kept_from[fragment_id] : 0, to = cut ? std::min(kept_to[fragment_id], last) : last;
            if (from <= to) other_walks.pieces.push_back({fragment_id, from, to});
        }
        for (size_t k = begin; k < i && cut; ++k) {
            const Candidate& earlier = candidates[selected[k]];
            if (!earlier.fill || fragments_[earlier.left].hap != 1 || fragments_[earlier.left].component != left.component) continue;
            const uint32_t right_last = std::min(kept_to[earlier.right], static_cast<uint32_t>(fragments_[earlier.right].vertices.size()) - 1);
            other_walks.joins.push_back({earlier.left, kept_from[earlier.left], earlier.right, right_last, &earlier.fill->vertices});
        }
        return other_walks;
    };

    // ------------------------------------------------ Each fill: a copy of a phased bridge (a trio haplotype's or another --part_phase sample's), a trio haplotype's walk, or the bridge with alleles chosen against the other haplotype ------------------------------------------------
    for (size_t i = begin; i < end; ++i) {
        Candidate& candidate = candidates[selected[i]];
        const Fragment& left = fragments_[candidate.left];
        const Fragment& bridge = fragments_[candidate.bridge];
        const bool copied = (left.trio_parent && full_phase_.count(bridge.sample)) || part_phase_.count(left.sample);
        uint32_t taken_from = candidate.bridge;
        std::vector<Vertex> vertices;
        if (copied) vertices.assign(bridge.vertices.begin() + candidate.left_boundary.bridge_pos, bridge.vertices.begin() + candidate.right_boundary.bridge_pos + 1);
        else if (left.trio_parent) vertices = walk_trio_fill_(candidate, taken_from);
        else vertices = choose_fill_alleles_(candidate, collect_other_walks(i));
        if (vertices.empty()) {
            candidate.status = Candidate::NO_PATH;
            continue;
        }
        candidate.fill = build_fill_path_(candidate, std::move(vertices), copied, taken_from);
        ++built;
    }
    return built;
}

// A fill from its walk: the sequence, and the stretch between the boundary nodes of the two contigs it joins
std::shared_ptr<GfaGapfill::FillPath> GfaGapfill::build_fill_path_(const Candidate& candidate, std::vector<Vertex> vertices, bool copied, uint32_t taken_from) const {
    const Vertex source = fragments_[candidate.left].vertices[candidate.left_boundary.target_pos];
    const Vertex sink = fragments_[candidate.right].vertices[candidate.right_boundary.target_pos];
    auto fill = std::make_shared<FillPath>();
    fill->vertices = std::move(vertices);
    fill->copied = copied;
    fill->taken_from = taken_from;
    for (Vertex vertex : fill->vertices) fill->length += nodes_[vertex.node()].length;
    fill->sequence = get_path_sequence(fill->vertices);
    if (fill->sequence == "*") fill->sequence.clear();
    fill->left_cut = source == sink ? fill->length : nodes_[source.node()].length;
    fill->right_cut = source == sink ? fill->length : fill->length - nodes_[sink.node()].length;
    return fill;
}

// A trio haplotype's fill: the stretch of the parent's contig that carries the target's sequence on both sides on one unitig (taken_from: that contig), else a walk from the left contig's boundary node to the right one's along links its parent's haplotypes walk, following one haplotype as long as it can; empty without one within --max_depth, --max_gap and --max_states
std::vector<Vertex> GfaGapfill::walk_trio_fill_(const Candidate& candidate, uint32_t& taken_from) const {
    const Fragment& left = fragments_[candidate.left];
    const Fragment& right = fragments_[candidate.right];
    const Fragment& bridge = fragments_[candidate.bridge];
    const Vertex source = left.vertices[candidate.left_boundary.target_pos];
    const Vertex sink = right.vertices[candidate.right_boundary.target_pos];
    if (source == sink) return {source};

    // ------------------------------------------------ The parent's unitig across the gap: its contig is more like the target than the parent's other contigs on both sides ------------------------------------------------
    const std::string& parent_sample = params_.trio[left.trio_parent - 1];
    const auto find_closest_parent_contig = [&](const Fragment& target, uint32_t pos, bool before) {
        std::vector<std::pair<uint32_t, uint32_t>> contigs;
        uint64_t window = before ? target.path_bp[pos] : target.length - target.path_bp[pos + 1];
        for (uint32_t id = 0; id < fragments_.size(); ++id) {
            const Fragment& contig = fragments_[id];
            const uint32_t k = contig.eligible && contig.sample == parent_sample && contig.component == target.component ? contig.index_of(target.vertices[pos]) : UINT32_MAX;
            if (k == UINT32_MAX) continue;
            const uint32_t utg = find_fragment_utg_(id, contig.path_bp[k], contig.path_bp[k + 1]);
            uint32_t j = k;
            if (utg == NO_UTG) window = 0;
            else if (before) {
                while (j > 0 && contig.path_bp[k] - contig.path_bp[j] < window && find_fragment_utg_(id, contig.path_bp[j - 1], contig.path_bp[k + 1]) == utg) --j;
                window = std::min(window, contig.path_bp[k] - contig.path_bp[j]);
            } else {
                while (j + 1 < contig.vertices.size() && contig.path_bp[j + 1] - contig.path_bp[k + 1] < window && find_fragment_utg_(id, contig.path_bp[k], contig.path_bp[j + 2]) == utg) ++j;
                window = std::min(window, contig.path_bp[j + 1] - contig.path_bp[k + 1]);
            }
            contigs.emplace_back(id, k);
        }
        std::vector<uint64_t> missing(contigs.size(), 0);
        for (size_t c = 0; c < contigs.size(); ++c) {
            const Fragment& contig = fragments_[contigs[c].first];
            const uint32_t k = contigs[c].second;
            const auto walks = [&](Vertex vertex) {
                const uint32_t i = contig.index_of(vertex);
                return i != UINT32_MAX && (before ? i < k && contig.path_bp[k] - contig.path_bp[i + 1] < window : i > k && contig.path_bp[i] - contig.path_bp[k + 1] < window);
            };
            if (before) {
                const uint64_t edge = target.path_bp[pos] - window;
                for (uint32_t v = pos; v > 0 && target.path_bp[v] > edge; --v) missing[c] += walks(target.vertices[v - 1]) ? 0 : target.path_bp[v] - std::max(target.path_bp[v - 1], edge);
            } else {
                const uint64_t edge = target.path_bp[pos + 1] + window;
                for (uint32_t v = pos + 1; v < target.vertices.size() && target.path_bp[v] < edge; ++v) missing[c] += walks(target.vertices[v]) ? 0 : std::min(target.path_bp[v + 1], edge) - target.path_bp[v];
            }
        }
        const auto fewest = std::min_element(missing.begin(), missing.end());
        return contigs.size() > 1 && std::count(missing.begin(), missing.end(), *fewest) == 1 ? contigs[fewest - missing.begin()].first : UINT32_MAX;
    };
    const uint32_t carrier = find_closest_parent_contig(left, candidate.left_boundary.target_pos, true);
    if (carrier != UINT32_MAX && carrier == find_closest_parent_contig(right, candidate.right_boundary.target_pos, false)) {
        const Fragment& contig = fragments_[carrier];
        const uint32_t from = contig.index_of(source), to = contig.index_of(sink);
        if (from < to && find_fragment_utg_(carrier, contig.path_bp[from], contig.path_bp[to + 1]) != NO_UTG && contig.path_bp[to] - contig.path_bp[from + 1] <= params_.max_gap) {
            taken_from = carrier;
            return {contig.vertices.begin() + from, contig.vertices.begin() + to + 1};
        }
    }

    // ------------------------------------------------ Preferred haplotype: the bridge's own, or the one most of its inner bp carry ------------------------------------------------
    uint32_t preferred = source_ids_.at(bridge.sample + ".hap" + std::to_string(bridge.hap));
    std::vector<double> bridge_weight(sample_names().size(), 0.0);
    for (uint32_t pos = candidate.left_boundary.bridge_pos + 1; pos < candidate.right_boundary.bridge_pos; ++pos) {
        std::vector<uint32_t> source_ids;
        for (uint32_t source_id : node_sample_ids(bridge.vertices[pos].node())) {
            if (source_scope_.count(source_id)) source_ids.push_back(source_id);
        }
        if (source_ids.empty()) continue;
        const double share = static_cast<double>(bridge.path_bp[pos + 1] - bridge.path_bp[pos]) / source_ids.size();
        for (uint32_t source_id : source_ids) bridge_weight[source_id] += share;
    }
    for (uint32_t source_id = 0; source_id < bridge_weight.size(); ++source_id) {
        if (bridge_weight[source_id] > bridge_weight[preferred]) preferred = source_id;
    }

    // ------------------------------------------------ Links to the sink: back from it, within the topological ranks between the ends ------------------------------------------------
    const uint32_t source_rank = vertex_topo_rank(source), sink_rank = vertex_topo_rank(sink);
    if (source_rank > sink_rank) return {};
    uint64_t states = 0;
    std::unordered_map<Vertex, uint32_t> sink_distance;
    sink_distance.reserve(1024);
    std::queue<Vertex> pending;
    sink_distance.emplace(sink, 0);
    pending.push(sink);
    while (!pending.empty()) {
        const Vertex vertex = pending.front();
        pending.pop();
        const uint32_t distance = sink_distance[vertex];
        if (distance >= params_.max_depth) continue;
        std::vector<Vertex> predecessors;
        for (const GfaArc& arc : out_arcs(vertex.flip())) {
            if (++states > params_.max_states) return {};
            const Vertex previous = arc.target.flip();
            const uint32_t rank = vertex_topo_rank(previous);
            if (rank < source_rank || rank > sink_rank) continue;
            predecessors.push_back(previous);
        }
        std::sort(predecessors.begin(), predecessors.end());
        predecessors.erase(std::unique(predecessors.begin(), predecessors.end()), predecessors.end());
        for (Vertex previous : predecessors) {
            if (sink_distance.emplace(previous, distance + 1).second) pending.push(previous);
        }
    }
    if (!sink_distance.count(source)) return {};

    // ------------------------------------------------ Walk: depth first, the branches of a vertex ordered once, every one kept for stepping back ------------------------------------------------
    std::vector<double> source_weight(sample_names().size(), 0.0);
    std::vector<Vertex> path{source};
    std::unordered_set<NodeId> path_nodes{source.node()};
    std::vector<Frame> stack{{source, {}, 0, {}}};
    uint64_t path_bp = 0;
    uint32_t active_source = UINT32_MAX;
    const auto step_back = [&]() {
        Step& step = stack.back().step;
        for (uint32_t source_id : step.source_ids) source_weight[source_id] -= step.source_share;
        path_bp -= step.added_bp;
        active_source = step.previous_source;
        path_nodes.erase(path.back().node());
        path.pop_back();
        stack.pop_back();
    };
    while (!stack.empty()) {
        Frame& frame = stack.back();
        if (frame.vertex == sink) return path;
        const uint32_t depth = static_cast<uint32_t>(path.size() - 1);

        // ------------------------------------------------ Branches: links its parent's haplotypes walk, within the limits ------------------------------------------------
        if (frame.branches.empty() && frame.next == 0) {
            std::vector<Vertex> targets;
            for (const GfaArc& arc : out_arcs(frame.vertex)) {
                if (++states > params_.max_states) return {};
                const Vertex next = arc.target;
                if (!sink_distance.count(next) || depth + 1 + sink_distance[next] > params_.max_depth || path_nodes.count(next.node())) continue;
                targets.push_back(next);
            }
            std::sort(targets.begin(), targets.end());
            targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
            for (Vertex next : targets) {
                const uint64_t added = next == sink ? 0 : node_length(next.node());
                if (added > params_.max_gap - path_bp) continue;
                const auto found = link_sources_.find(link_key(frame.vertex, next));
                if (found == link_sources_.end() || std::none_of(found->second.begin(), found->second.end(), [&](uint32_t source_id) { return source_parents_[source_id] & left.trio_parent; })) continue;
                Branch branch{next, sink_distance[next], added, 0.0, false, false, found->second};
                for (uint32_t source_id : branch.source_ids) {
                    branch.source_weight = std::max(branch.source_weight, source_weight[source_id]);
                    branch.preferred |= source_id == preferred;
                    branch.continuous |= source_id == active_source;
                }
                frame.branches.push_back(std::move(branch));
            }
            std::sort(frame.branches.begin(), frame.branches.end(), [](const Branch& a, const Branch& b) {
                if (a.source_weight != b.source_weight) return a.source_weight > b.source_weight;
                if (a.continuous != b.continuous) return a.continuous > b.continuous;
                if (a.preferred != b.preferred) return a.preferred > b.preferred;
                if (a.distance != b.distance) return a.distance < b.distance;
                return a.vertex < b.vertex;
            });
        }

        // ------------------------------------------------ Step on the next branch, or back ------------------------------------------------
        if (frame.next >= frame.branches.size()) {
            step_back();
            continue;
        }
        Branch branch = std::move(frame.branches[frame.next++]);
        Step step{branch.added_bp, active_source, {}, 0.0};
        if (branch.vertex != sink) {
            step.source_ids = branch.source_ids;
            step.source_share = static_cast<double>(branch.added_bp) / step.source_ids.size();
            for (uint32_t source_id : step.source_ids) source_weight[source_id] += step.source_share;
            if (!std::binary_search(step.source_ids.begin(), step.source_ids.end(), active_source)) active_source = choose_source(step.source_ids, source_weight, preferred);
        }
        path_bp += step.added_bp;
        path.push_back(branch.vertex);
        path_nodes.insert(branch.vertex.node());
        stack.push_back({branch.vertex, {}, 0, std::move(step)});
    }
    return {};
}

// The bridge between the boundaries with, where the other haplotype's allele is known, the best other supported allele
std::vector<Vertex> GfaGapfill::choose_fill_alleles_(const Candidate& candidate, const OtherWalks& other_walks) const {
    const Fragment& left = fragments_[candidate.left];
    const Fragment& bridge = fragments_[candidate.bridge];
    const std::vector<Vertex> window(bridge.vertices.begin() + candidate.left_boundary.bridge_pos, bridge.vertices.begin() + candidate.right_boundary.bridge_pos + 1);
    std::map<std::vector<Vertex>, std::string> spelled;
    const auto spell = [&](const std::vector<Vertex>& vertices) -> const std::string& {
        const auto [it, added] = spelled.emplace(vertices, std::string());
        if (added && !vertices.empty()) it->second = get_path_sequence(vertices);
        return it->second;
    };
    const auto bp = [&](const std::vector<Vertex>& vertices) { uint64_t sum = 0; for (Vertex v : vertices) sum += nodes_[v.node()].length; return sum; };
    const auto match_fragment = [&](const Fragment& fragment, uint32_t first, uint32_t last) {  // matches of the window on fragment.vertices[first, last]
        std::vector<std::array<uint32_t, 3>> matches;
        for (uint32_t i = 0; i < window.size(); ++i) {
            const auto it = std::lower_bound(fragment.vertex_index.begin(), fragment.vertex_index.end(), std::make_pair(window[i].node().forward(), 0u));
            if (it != fragment.vertex_index.end() && it->first.node() == window[i].node() && it->second >= first && it->second <= last) {
                matches.push_back({it->second - first, i, it->first == window[i]});
            }
        }
        return matches;
    };

    // ------------------------------------------------ Voters: the component's sample contigs (no co-assembly) in P-name order ------------------------------------------------
    std::vector<uint32_t> voters;
    for (uint32_t id = 0; id < fragments_.size(); ++id) {
        if (fragments_[id].component == left.component && !is_coassembly_sample(fragments_[id].sample)) voters.push_back(id);
    }
    std::sort(voters.begin(), voters.end(), [&](uint32_t a, uint32_t b) { return paths_[fragments_[a].path_id].name < paths_[fragments_[b].path_id].name; });
    std::vector<std::pair<uint32_t, AnchoredWalk>> voter_walks;
    for (uint32_t id : voters) {
        const Fragment& fragment = fragments_[id];
        AnchoredWalk walk = anchor_walk(fragment.vertices, match_fragment(fragment, 0, static_cast<uint32_t>(fragment.vertices.size()) - 1));
        if (walk.anchors.size() >= 2) voter_walks.emplace_back(id, std::move(walk));
    }

    // ------------------------------------------------ Alleles between two window indexes: the window's slice first, then each voter's, by sequence ------------------------------------------------
    struct Allele {
        std::string sequence;
        std::set<std::string> samples;                   // the target excluded
        std::set<std::pair<std::string, uint8_t>> haps;  // the target included
        std::vector<Vertex> vertices;                    // the first slice seen
    };
    const auto collect_alleles = [&](uint32_t s, uint32_t e) {
        const std::vector<Vertex> own(window.begin() + s + 1, window.begin() + e);
        std::vector<Allele> alleles{{spell(own), {}, {}, own}};
        std::unordered_map<std::string, size_t> by_sequence{{alleles[0].sequence, 0}};
        std::vector<Vertex> slice;
        for (const auto& [id, walk] : voter_walks) {
            if (!walk.slice(s, e, slice)) continue;
            const auto [it, added] = by_sequence.emplace(spell(slice), alleles.size());
            if (added) alleles.push_back({it->first, {}, {}, slice});
            Allele& allele = alleles[it->second];
            allele.haps.emplace(fragments_[id].sample, fragments_[id].hap);
            if (fragments_[id].sample != left.sample) allele.samples.insert(fragments_[id].sample);
        }
        return alleles;
    };

    // ------------------------------------------------ Sites: deviations another sequence of >= 2 samples fills, merged where they share an anchor ------------------------------------------------
    std::set<std::pair<uint32_t, uint32_t>> deviations;
    for (const auto& [id, walk] : voter_walks) {
        for (size_t k = 1; k < walk.anchors.size(); ++k) {
            const auto [i1, p1] = walk.anchors[k - 1];
            const auto [i2, p2] = walk.anchors[k];
            if (i2 - i1 > 1 || p2 - p1 > 1) deviations.emplace(i1, i2);
        }
    }
    std::vector<std::pair<uint32_t, uint32_t>> sites;
    for (const auto& [i, j] : deviations) {
        const std::vector<Allele> alleles = collect_alleles(i, j);
        if (std::none_of(alleles.begin() + 1, alleles.end(), [](const Allele& a) { return a.samples.size() >= 2; })) continue;
        if (!sites.empty() && i <= sites.back().second) sites.back().second = std::max(sites.back().second, j);
        else sites.emplace_back(i, j);
    }

    // ------------------------------------------------ The other haplotype's walks: contig pieces through their index; each join as left kept part + fill + right kept part, cut to the stretch the window meets ------------------------------------------------
    std::vector<AnchoredWalk> other_anchored;
    for (const auto& [id, first, last] : other_walks.pieces) {
        const Fragment& fragment = fragments_[id];
        other_anchored.push_back(anchor_walk({fragment.vertices.data() + first, last - first + 1}, match_fragment(fragment, first, last)));
    }
    std::unordered_map<NodeId, uint32_t> window_index;
    for (uint32_t i = 0; i < window.size(); ++i) window_index.emplace(window[i].node(), i);
    std::deque<std::vector<Vertex>> joined;
    for (const OtherWalks::Join& join : other_walks.joins) {
        const Fragment& before = fragments_[join.left];
        const Fragment& after = fragments_[join.right];
        const uint32_t source = before.index_of(join.fill->front()), sink = after.index_of(join.fill->back());
        uint32_t from = source, to = sink;
        for (const auto& match : match_fragment(before, join.left_first, source)) from = std::min(from, join.left_first + match[0]);
        for (const auto& match : match_fragment(after, sink, join.right_last)) to = std::max(to, sink + match[0]);
        std::vector<Vertex>& walk = joined.emplace_back(before.vertices.begin() + from, before.vertices.begin() + source);
        walk.insert(walk.end(), join.fill->begin(), join.fill->end());
        walk.insert(walk.end(), after.vertices.begin() + sink + 1, after.vertices.begin() + to + 1);
        std::vector<std::array<uint32_t, 3>> matches;
        for (uint32_t p = 0; p < walk.size(); ++p) {
            const auto it = window_index.find(walk[p].node());
            if (it != window_index.end()) matches.push_back({p, it->second, walk[p] == window[it->second]});
        }
        other_anchored.push_back(anchor_walk(walk, matches));
    }

    // ------------------------------------------------ bp two node lists do not share: each holds a node once, so the heaviest common subsequence is the heaviest increasing one ------------------------------------------------
    const auto count_diff_bp = [&](const std::vector<Vertex>& a, const std::vector<Vertex>& b) {
        std::unordered_map<Vertex, uint32_t> position;
        for (uint32_t i = 0; i < b.size(); ++i) position.emplace(b[i], i);
        std::vector<uint64_t> best(b.size() + 1, 0);  // Fenwick tree of prefix maxima over positions on b
        uint64_t shared = 0;
        for (Vertex vertex : a) {
            const auto it = position.find(vertex);
            if (it == position.end()) continue;
            uint64_t before = 0;
            for (uint32_t k = it->second; k > 0; k -= k & -k) before = std::max(before, best[k]);
            const uint64_t here = before + nodes_[vertex.node()].length;
            for (uint32_t k = it->second + 1; k <= b.size(); k += k & -k) best[k] = std::max(best[k], here);
            shared = std::max(shared, here);
        }
        return bp(a) + bp(b) - 2 * shared;
    };

    // ------------------------------------------------ Choice per site, last to first: the other haplotype's allele, then the best other one the fill can take ------------------------------------------------
    std::vector<Vertex> fill = window;
    std::unordered_set<NodeId> fill_nodes;
    for (Vertex vertex : fill) fill_nodes.insert(vertex.node());
    uint64_t inner_bp = bp(window) - nodes_[window.front().node()].length - (window.size() > 1 ? nodes_[window.back().node()].length : 0);
    std::vector<Vertex> slice;
    for (auto site = sites.rbegin(); site != sites.rend(); ++site) {
        const auto [s, e] = *site;
        std::vector<std::vector<Vertex>> other_slices;
        for (const AnchoredWalk& other : other_anchored) {
            if (other.slice(s, e, slice)) other_slices.push_back(slice);
        }
        if (other_slices.empty()) continue;
        const std::vector<Allele> alleles = collect_alleles(s, e);
        std::vector<size_t> supported;
        for (size_t k = 0; k < alleles.size(); ++k) {
            if (k == 0 || alleles[k].samples.size() >= 2) supported.push_back(k);
        }
        std::set<std::string> other_sequences;
        for (const std::vector<Vertex>& other : other_slices) other_sequences.insert(spell(other));
        auto other_allele = std::find_if(supported.begin(), supported.end(), [&](size_t k) { return other_sequences.count(alleles[k].sequence); });
        if (other_allele == supported.end()) {
            const auto key = [&](size_t k) {
                uint64_t diff = UINT64_MAX;
                for (const std::vector<Vertex>& other : other_slices) diff = std::min(diff, count_diff_bp(other, alleles[k].vertices));
                return std::tuple<uint64_t, bool, const std::string&>(diff, k != 0, alleles[k].sequence);
            };
            other_allele = std::min_element(supported.begin(), supported.end(), [&](size_t a, size_t b) { return key(a) < key(b); });
        }
        std::vector<size_t> choices;
        for (size_t k : supported) {
            if (k != *other_allele && alleles[k].samples.size() >= 2) choices.push_back(k);
        }
        const auto rank = [&](size_t k) {
            return std::make_tuple(-static_cast<int64_t>(alleles[k].samples.size()), -static_cast<int64_t>(alleles[k].haps.size()),
                                   alleles[k].vertices.empty() ? std::string() : vertex_name(alleles[k].vertices.front()));
        };
        std::stable_sort(choices.begin(), choices.end(), [&](size_t a, size_t b) { return rank(a) < rank(b); });
        const std::vector<Vertex> own(window.begin() + s + 1, window.begin() + e);
        for (Vertex vertex : own) fill_nodes.erase(vertex.node());
        const uint64_t base_bp = inner_bp - bp(own);
        const auto take = std::find_if(choices.begin(), choices.end(), [&](size_t k) {
            return k == 0 || ((candidate.coassembled || base_bp + bp(alleles[k].vertices) <= params_.max_gap) &&
                              std::none_of(alleles[k].vertices.begin(), alleles[k].vertices.end(), [&](Vertex v) { return fill_nodes.count(v.node()); }));
        });
        const std::vector<Vertex>& chosen = take == choices.end() || *take == 0 ? own : alleles[*take].vertices;
        for (Vertex vertex : chosen) fill_nodes.insert(vertex.node());
        inner_bp = base_bp + bp(chosen);
        fill.erase(fill.begin() + s + 1, fill.begin() + e);
        fill.insert(fill.begin() + s + 1, chosen.begin(), chosen.end());
    }
    return fill;
}
