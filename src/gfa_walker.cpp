#include "../include/gfa_walker.hpp"
#include "../include/gfa_walker_logger.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <queue>
#include <string_view>


static bool vertex_has_sample(const GfaGraph& graph, Vertex vertex, uint32_t sample) {
    if (sample == UINT32_MAX) return true;
    const auto& samples = graph.node_sample_ids(vertex.node());
    return std::binary_search(samples.begin(), samples.end(), sample);
}


/* ================================================================================================================
 *                                      GREEDY BRANCH TRACKER START
 * ================================================================================================================ */
GreedyBranchTracker::GreedyBranchTracker(uint32_t stall_rounds)
    : stall_rounds_(stall_rounds)
{
    stall_counts_.reserve(64);
    closed_branches_.reserve(64);
}

bool GreedyBranchTracker::disabled() const {
    return stall_rounds_ == 0;
}

bool GreedyBranchTracker::has_branch(uint64_t branch) const {
    return branch != NO_BRANCH;
}

uint32_t GreedyBranchTracker::last_stall() const {
    return last_stall_;
}

uint64_t GreedyBranchTracker::make_branch(Vertex src, Vertex next) const {
    return arc_key(src, next);
}

void GreedyBranchTracker::remove_closed(Vertex src, std::vector<Vertex>& cand) const {
    if (disabled()) return;

    size_t keep = 0;
    for (Vertex w : cand) {
        if (closed_branches_.find(make_branch(src, w)) == closed_branches_.end()) {
            cand[keep++] = w;
        }
    }
    cand.resize(keep);
}

uint32_t GreedyBranchTracker::stall(uint64_t branch) {
    if (disabled()) return last_stall_;
    if (!has_branch(branch)) return last_stall_;

    uint32_t& count = stall_counts_[branch];
    ++count;
    last_stall_ = count;

    if (count >= stall_rounds_) {
        closed_branches_.insert(branch);
    }

    return last_stall_;
}

void GreedyBranchTracker::reset(uint64_t branch) {
    if (disabled()) return;
    if (!has_branch(branch)) return;
    stall_counts_[branch] = 0;
    last_stall_ = 0;
}
/* ================================================================================================================
 *                                       GREEDY BRANCH TRACKER END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                        GREEDY DFS CONTEXT START
 * ================================================================================================================ */
GreedyDfsContext::GreedyDfsContext(
    const GfaGraph& graph,
    Vertex src,
    Vertex sink,
    const std::unordered_set<Vertex>& region_set,
    bool skip_complement,
    uint32_t required_sample,
    const GfaWalkerLogger& log
)
    : graph_(graph),
      log_(log),
      src_(src),
      sink_(sink),
      region_set_(region_set),
      skip_complement_(skip_complement),
      required_sample_(required_sample)
{
    const uint32_t V = static_cast<uint32_t>(graph_.vertex_count());

    src_rank_ = graph_.vertex_topo_rank(src_);
    sink_rank_ = graph_.vertex_topo_rank(sink_);

    use_topo_filter_ = graph_.topo_index().size() >= V && src_rank_ != UINT32_MAX && sink_rank_ != UINT32_MAX;

    if (src_rank_ > sink_rank_) {
        std::swap(src_rank_, sink_rank_);
    }

    build_sink_reachable_();
}

bool GreedyDfsContext::use_topo_filter() const {
    return use_topo_filter_;
}

uint32_t GreedyDfsContext::src_rank() const {
    return src_rank_;
}

uint32_t GreedyDfsContext::sink_rank() const {
    return sink_rank_;
}

bool GreedyDfsContext::in_topo_window(Vertex v) const {
    if (!use_topo_filter_) return true;

    const uint32_t r = graph_.vertex_topo_rank(v);
    return r != UINT32_MAX && r >= src_rank_ && r <= sink_rank_;
}

void GreedyDfsContext::build_sink_reachable_() {
    if (region_set_.empty()) return;

    std::queue<Vertex> q;
    sink_reachable_.reserve(region_set_.size() + 2);

    sink_reachable_.insert(sink_);
    q.push(sink_);

    while (!q.empty()) {
        const Vertex v = q.front();
        q.pop();

        for (const GfaArc* a : graph_.in_arcs(v)) {
            if (skip_complement_ && a->complement) continue;

            const Vertex u = a->source;
            if (u != src_ && region_set_.find(u) == region_set_.end()) continue;
            if (!in_topo_window(u)) continue;

            const NodeId sid = u.node();
            if (graph_.node_deleted(sid)) continue;
            if (!vertex_has_sample(graph_, u, required_sample_)) continue;

            if (sink_reachable_.insert(u).second) {
                q.push(u);
            }
        }
    }
}

std::string GreedyDfsContext::reject_reason_(Vertex from, Vertex w, const std::unordered_set<NodeId>& on_path_seg) const {
    if (w == from) return "self-loop";
    if (!in_topo_window(w)) return "outside-topo-window";

    if (!region_set_.empty() && w != sink_ && region_set_.find(w) == region_set_.end()) {
        return "outside-region";
    }

    if (!sink_reachable_.empty() && sink_reachable_.find(w) == sink_reachable_.end()) {
        return "cannot-reach-sink";
    }

    const NodeId sid = w.node();
    if (graph_.node_deleted(sid)) return "deleted-node";
    if (!vertex_has_sample(graph_, w, required_sample_)) return "different-sample";
    if (on_path_seg.find(sid) != on_path_seg.end()) return "cycle-on-path";

    return "";
}

bool GreedyDfsContext::valid_next(Vertex from, Vertex w, const std::unordered_set<NodeId>& on_path_seg) const {
    return reject_reason_(from, w, on_path_seg).empty();
}

bool GreedyDfsContext::path_has_new_node(const std::vector<Vertex>& path, const std::unordered_set<Vertex>& covered) const {
    for (Vertex v : path) {
        if (covered.find(v) == covered.end()) return true;
    }

    return false;
}

std::vector<Vertex> GreedyDfsContext::collect_candidates(
    Vertex from,
    const std::unordered_set<NodeId>& on_path_seg,
    const std::unordered_set<Vertex>& covered,
    const std::unordered_map<uint64_t, uint32_t>& edge_try_count
) const {
    std::vector<Vertex> cand;
    auto arcs = graph_.out_arcs(from);
    const size_t arc_count = std::ranges::distance(arcs);
    cand.reserve(arc_count);

    log_.greedy_expand(from, on_path_seg.size() > 0 ? on_path_seg.size() - 1 : 0, arc_count);

    std::unordered_set<Vertex> seen_target;
    seen_target.reserve(arc_count * 2 + 1);

    for (const GfaArc& a : arcs) {
        if (skip_complement_ && a.complement) {
            continue;
        }

        const Vertex w = a.target;

        if (!seen_target.insert(w).second) {
            log_.greedy_skip(from, w, "duplicate-target");
            continue;
        }

        const std::string reason = reject_reason_(from, w, on_path_seg);
        if (!reason.empty()) {
            log_.greedy_skip(from, w, reason);
            continue;
        }

        const NodeId sid = w.node();
        const auto it_try = edge_try_count.find(arc_key(from, w));
        const uint32_t tries = it_try == edge_try_count.end() ? 0u : it_try->second;

        cand.push_back(w);
        log_.greedy_candidate(
            w,
            graph_.node_length(sid),
            covered.find(w) != covered.end(),
            tries
        );
    }

    sort_candidates_(from, cand, covered, edge_try_count);
    log_.greedy_sorted_candidates(cand, from, covered, edge_try_count);

    return cand;
}

void GreedyDfsContext::sort_candidates_(
    Vertex from,
    std::vector<Vertex>& cand,
    const std::unordered_set<Vertex>& covered,
    const std::unordered_map<uint64_t, uint32_t>& edge_try_count
) const {
    std::sort(cand.begin(), cand.end(),
        [&](Vertex a, Vertex b) {
            const bool sa = graph_.intersect_node_sample(from.node(), a.node());
            const bool sb = graph_.intersect_node_sample(from.node(), b.node());
            if (sa != sb) return sa > sb;

            const auto ita = edge_try_count.find(arc_key(from, a));
            const auto itb = edge_try_count.find(arc_key(from, b));

            const uint32_t ta = ita == edge_try_count.end() ? 0u : ita->second;
            const uint32_t tb = itb == edge_try_count.end() ? 0u : itb->second;
            if (ta != tb) return ta < tb;

            const bool ua = covered.find(a) == covered.end();
            const bool ub = covered.find(b) == covered.end();
            if (ua != ub) return ua > ub;

            const uint32_t oa = graph_.get_arc_ow(from, a);
            const uint32_t ob = graph_.get_arc_ow(from, b);
            if (oa != ob) return oa > ob;

            const uint32_t la = graph_.node_length(a.node());
            const uint32_t lb = graph_.node_length(b.node());
            if (la != lb) return la > lb;

            return a < b;
        }
    );
}
/* ================================================================================================================
 *                                        GREEDY DFS CONTEXT END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                            GFA WALKER START
 * ================================================================================================================ */
GfaWalker::GfaWalker(const GfaGraph& graph)
    : graph_(graph)
{}

uint64_t GfaWalker::hash_vec_(const std::vector<Vertex>& vec) {
    uint64_t h = 14695981039346656037ULL;
    for (Vertex v : vec) {
        h ^= static_cast<uint64_t>(v.id());
        h *= 1099511628211ULL;
    }
    return h;
}

std::vector<std::vector<Vertex>> GfaWalker::enumerate_paths_greedy_DFS(
    Vertex src,
    Vertex sink,
    const std::unordered_set<Vertex>& region_set,
    uint32_t max_depth,
    uint32_t max_paths,
    bool skip_complement,
    bool& hit_limits,
    uint64_t max_states,
    uint32_t stall_rounds,
    uint32_t required_sample
) const {
    std::vector<std::vector<Vertex>> out;
    hit_limits = false;

    const uint32_t V = static_cast<uint32_t>(graph_.vertex_count());
    if (V == 0 || src.id() >= V || sink.id() >= V) return out;
    if (!vertex_has_sample(graph_, src, required_sample) || !vertex_has_sample(graph_, sink, required_sample)) return out;

    if (src == sink) {
        out.push_back({src});
        return out;
    }

    GfaWalkerLogger log(graph_);
    GreedyDfsContext ctx(graph_, src, sink, region_set, skip_complement, required_sample, log);

    log.greedy_header(
        src,
        sink,
        max_depth,
        max_paths,
        max_states,
        stall_rounds,
        ctx.use_topo_filter(),
        ctx.src_rank(),
        ctx.sink_rank(),
        region_set.size()
    );

    std::unordered_set<Vertex> covered;
    covered.reserve(region_set.size() + 8);
    covered.insert(src);

    std::unordered_set<uint64_t> seen_path;
    seen_path.reserve(64);

    std::unordered_map<uint64_t, uint32_t> edge_try_count;
    edge_try_count.reserve(256);

    GreedyBranchTracker branches(stall_rounds);

    uint64_t dfs_states = 0;
    uint32_t round_id = 0;

    while (true) {
        if (max_paths > 0 && out.size() >= max_paths) break;

        log.greedy_round(round_id, out.size(), covered.size(), branches.last_stall(), dfs_states);
        ++round_id;

        std::vector<Vertex> path;
        path.reserve(max_depth + 1);
        path.push_back(src);

        std::unordered_set<NodeId> on_path_seg;
        on_path_seg.reserve(max_depth + 1);
        on_path_seg.insert(src.node());

        std::vector<GreedyFrame> stack;
        stack.reserve(max_depth + 1);
        stack.push_back(GreedyFrame{src, {}, 0});

        bool reached_sink = false;
        uint64_t branch = GreedyBranchTracker::NO_BRANCH;

        log.greedy_start(src);

        auto pop_node = [&]() {
            const Vertex v = stack.back().v;
            stack.pop_back();

            if (path.size() > 1) {
                on_path_seg.erase(path.back().node());
                path.pop_back();
            }

            (void)v;
        };

        while (!stack.empty()) {
            if (++dfs_states > max_states) {
                hit_limits = true;
                log.greedy_discard(path, "exceed max_states", branches.last_stall() + 1);
                return out;
            }

            GreedyFrame& fr = stack.back();
            const Vertex v = fr.v;
            const uint32_t depth = static_cast<uint32_t>(path.size() - 1);

            if (v == sink) {
                reached_sink = true;
                break;
            }

            if (depth >= max_depth) {
                log.greedy_backtrack(v, "reach max_depth");
                pop_node();
                continue;
            }

            if (fr.cand.empty() && fr.next == 0) {
                fr.cand = ctx.collect_candidates(v, on_path_seg, covered, edge_try_count);

                if (v == src) {
                    branches.remove_closed(src, fr.cand);
                }

                if (fr.cand.empty()) {
                    log.greedy_backtrack(v, "dead end");
                    pop_node();
                    continue;
                }
            }

            if (v == src && branches.has_branch(branch)) {
                log.greedy_backtrack(v, "branch exhausted");
                stack.clear();
                continue;
            }

            if (fr.next >= fr.cand.size()) {
                log.greedy_backtrack(v, "all candidates tried");
                pop_node();
                continue;
            }

            const Vertex w = fr.cand[fr.next++];

            if (!ctx.valid_next(v, w, on_path_seg)) {
                log.greedy_skip(v, w, "stale-candidate");
                continue;
            }

            log.greedy_choose(w, fr.next, fr.cand.size());

            if (v == src) {
                branch = branches.make_branch(src, w);
            }

            ++edge_try_count[arc_key(v, w)];

            path.push_back(w);
            on_path_seg.insert(w.node());
            stack.push_back(GreedyFrame{w, {}, 0});
        }

        const bool has_new_node = ctx.path_has_new_node(path, covered);

        for (Vertex v : path) {
            covered.insert(v);
        }

        if (!branches.has_branch(branch)) {
            break;
        }

        if (!reached_sink) {
            log.greedy_discard(path, "did not reach sink", branches.stall(branch));
            continue;
        }

        const uint64_t hv = hash_vec_(path);
        if (!seen_path.insert(hv).second) {
            log.greedy_discard(path, "duplicate path", branches.stall(branch));
            continue;
        }

        out.push_back(path);
        log.greedy_record(path, out.size(), has_new_node);

        if (has_new_node) {
            branches.reset(branch);
        } else {
            branches.stall(branch);
        }
    }

    log.greedy_summary(out.size(), covered.size(), dfs_states, round_id);
    return out;
}

std::vector<std::vector<Vertex>> GfaWalker::open_walk(
    Vertex src,
    const std::unordered_set<Vertex>& region_set,
    uint32_t max_depth,
    bool skip_complement,
    uint64_t max_states,
    uint64_t walk_bp,
    const std::unordered_set<NodeId>* blocked_nodes,
    uint32_t required_sample
) const {
    std::vector<std::vector<Vertex>> out;

    const uint64_t V = graph_.vertex_count();
    if (V == 0 || src.id() >= V || walk_bp == 0) return out;
    if (!vertex_has_sample(graph_, src, required_sample)) return out;

    const uint32_t depth_limit = max_depth == 0 ? static_cast<uint32_t>(std::min<uint64_t>(V, UINT32_MAX)) : max_depth;

    GfaWalkerLogger log(graph_);
    log.open_header(src, walk_bp, depth_limit, max_states);

    std::vector<Vertex> path;
    path.reserve(std::min<size_t>(depth_limit + uint64_t(1), 64));
    path.push_back(src);

    std::unordered_set<NodeId> used_seg;
    used_seg.reserve(std::min<size_t>(depth_limit + uint64_t(1), 64) + (blocked_nodes ? blocked_nodes->size() : 0));

    if (blocked_nodes) {
        used_seg.insert(blocked_nodes->begin(), blocked_nodes->end());
    }
    used_seg.insert(src.node());

    Vertex cur = src;
    uint32_t steps = 0;
    uint64_t total_bp = 0;
    uint64_t examined_arcs = 0;

    auto has_continuation = [&](Vertex from, bool& guard_hit) {
        const NodeId from_sid = from.node();

        for (const GfaArc& arc : graph_.out_arcs(from)) {
            if (max_states > 0 && examined_arcs >= max_states) {
                guard_hit = true;
                return false;
            }
            ++examined_arcs;

            if (skip_complement && arc.complement) continue;

            const Vertex next = arc.target;
            if (next == from || next.id() >= V) continue;
            if (!region_set.empty() && !region_set.count(next)) continue;

            const NodeId sid = next.node();
            if (sid == from_sid || graph_.node_deleted(sid) || used_seg.count(sid)) continue;
            if (!vertex_has_sample(graph_, next, required_sample)) continue;

            return true;
        }

        return false;
    };

    while (total_bp < walk_bp && steps < depth_limit) {
        Vertex best = Vertex::none();
        uint32_t best_len = 0;
        uint32_t best_ow = 0;
        bool best_same_sample = false;
        bool best_dead_end = true;
        bool guard_hit = false;

        for (const GfaArc& arc : graph_.out_arcs(cur)) {
            if (max_states > 0 && examined_arcs >= max_states) {
                guard_hit = true;
                break;
            }
            ++examined_arcs;

            if (skip_complement && arc.complement) continue;

            const Vertex next = arc.target;
            if (next == cur || next.id() >= V) continue;

            if (!region_set.empty() && !region_set.count(next)) continue;

            const NodeId sid = next.node();
            if (graph_.node_deleted(sid) || used_seg.count(sid)) continue;
            if (!vertex_has_sample(graph_, next, required_sample)) continue;

            const uint32_t len = graph_.node_length(sid);
            const bool dead_end = !has_continuation(next, guard_hit);
            if (guard_hit) break;

            if (best != Vertex::none()) {
                if (dead_end && !best_dead_end) continue;
                if (dead_end == best_dead_end && len < best_len) continue;
            }

            const uint32_t ow = arc.ow > 0 && arc.ow != INT32_MAX ? static_cast<uint32_t>(arc.ow) : 0u;
            const bool same_sample = graph_.intersect_node_sample(cur.node(), next.node());

            const bool better =
                best == Vertex::none() ||
                (best_dead_end && !dead_end) ||
                (dead_end == best_dead_end && len > best_len) ||
                (dead_end == best_dead_end && len == best_len && same_sample > best_same_sample) ||
                (dead_end == best_dead_end && len == best_len && same_sample == best_same_sample && ow > best_ow) ||
                (dead_end == best_dead_end && len == best_len && same_sample == best_same_sample && ow == best_ow && next < best);

            if (better) {
                best = next;
                best_len = len;
                best_ow = ow;
                best_same_sample = same_sample;
                best_dead_end = dead_end;
            }
        }

        if (guard_hit || best == Vertex::none()) break;

        log.open_step(cur, best);

        total_bp += best_len > best_ow ? uint64_t(best_len - best_ow) : 0;

        cur = best;
        path.push_back(best);
        used_seg.insert(best.node());
        ++steps;
    }

    log.open_summary(path, total_bp);
    out.push_back(std::move(path));

    return out;
}

// Up to bp bases that follow the vertex along its open walk; nodes without sequence add none
std::string GfaWalker::get_sequence_after(Vertex from, uint32_t bp) const {
    std::string out;
    for (const std::vector<Vertex>& walk : open_walk(from, {}, 0, false, 0, bp)) {
        for (size_t i = 1; i < walk.size() && out.size() < bp; ++i) {
            out += graph_.get_oriented_sequence(walk[i], graph_.get_arc_ow(walk[i - 1], walk[i]), bp - static_cast<uint32_t>(out.size()));
        }
    }
    return out;
}
/* ================================================================================================================
 *                                            GFA WALKER END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                           P-PATH WALKER START
 * ================================================================================================================ */
GfaPathWalker::GfaPathWalker(const GfaGraph& graph)
    : graph_(graph)
{
    const auto& paths = graph_.paths();
    const size_t node_count = graph_.node_count();
    if (paths.empty()) return;

    const bool have_contig_path = std::any_of(paths.begin(), paths.end(), [](const GfaPath& path) {
        return !path.vertices.empty() && path.vertices.size() <= UINT32_MAX &&
            !is_component_path(path.name);
    });
    if (!have_contig_path) return;

    offsets_.assign(node_count + 1, 0);

    // Component paths are generated backbones, not original contigs.
    for (const GfaPath& path : paths) {
        if (is_component_path(path.name) || path.vertices.size() > UINT32_MAX) continue;
        for (Vertex vertex : path.vertices) {
            if (vertex.node() < node_count) ++offsets_[vertex.node() + 1];
        }
    }
    for (size_t i = 1; i < offsets_.size(); ++i) offsets_[i] += offsets_[i - 1];

    positions_.resize(offsets_.back());
    std::vector<uint64_t> next = offsets_;

    for (size_t path_id = 0; path_id < paths.size(); ++path_id) {
        const GfaPath& path = paths[path_id];
        if (is_component_path(path.name) || path.vertices.size() > UINT32_MAX) continue;

        for (size_t position = 0; position < path.vertices.size(); ++position) {
            const NodeId segment = path.vertices[position].node();
            if (segment >= node_count) continue;
            positions_[next[segment]++] = {
                static_cast<uint32_t>(path_id),
                static_cast<uint32_t>(position)
            };
        }
    }
}

Vertex GfaPathWalker::vertex_at_(const Cursor& cursor) const
{
    const auto& paths = graph_.paths();
    if (!cursor.valid() || cursor.path_id >= paths.size()) return Vertex::none();

    const GfaPath& path = paths[cursor.path_id];
    if (cursor.position >= path.vertices.size()) return Vertex::none();

    const Vertex vertex = path.vertices[cursor.position];
    return cursor.reverse ? vertex.flip() : vertex;
}

bool GfaPathWalker::advance_(Cursor& cursor) const
{
    if (!cursor.valid() || cursor.path_id >= graph_.paths().size()) return false;
    const size_t path_size = graph_.paths()[cursor.path_id].vertices.size();

    if (!cursor.reverse) {
        if (cursor.position + 1 >= path_size) return false;
        ++cursor.position;
    } else {
        if (cursor.position == 0) return false;
        --cursor.position;
    }
    return true;
}

bool GfaPathWalker::valid_step_(Vertex from, Vertex to) const
{
    for (const GfaArc& arc : graph_.out_arcs(from)) {
        if (arc.target == to) return true;
    }
    return false;
}

std::vector<GfaPathWalker::Cursor> GfaPathWalker::locate(Vertex vertex) const
{
    std::vector<Cursor> out;
    const NodeId segment = vertex.node();
    if (segment + 1 >= offsets_.size()) return out;

    out.reserve(offsets_[segment + 1] - offsets_[segment]);
    for (uint64_t i = offsets_[segment]; i < offsets_[segment + 1]; ++i) {
        Cursor cursor{positions_[i].path_id, positions_[i].position, false};
        const Vertex stored = vertex_at_(cursor);
        if (stored == Vertex::none()) continue;
        cursor.reverse = stored != vertex;
        if (vertex_at_(cursor) == vertex) out.push_back(cursor);
    }
    return out;
}

bool GfaPathWalker::preceded_by(const Cursor& cursor, Vertex vertex) const
{
    Cursor previous = cursor;
    previous.reverse = !previous.reverse;
    if (!advance_(previous)) return false;
    previous.reverse = cursor.reverse;
    return vertex_at_(previous) == vertex;
}

bool GfaPathWalker::next(Cursor& cursor, Vertex& vertex) const
{
    if (!advance_(cursor)) return false;
    vertex = vertex_at_(cursor);
    return vertex != Vertex::none();
}

std::vector<std::vector<Vertex>> GfaPathWalker::paths_between(
    Vertex source,
    Vertex sink,
    uint32_t max_paths
) const {
    const std::vector<Cursor> sources = locate(source);
    std::vector<Cursor> sinks = locate(sink);
    if (sources.empty() || sinks.empty()) return {};

    if (source == sink) return {{source}};

    auto cursor_less = [](const Cursor& a, const Cursor& b) {
        if (a.path_id != b.path_id) return a.path_id < b.path_id;
        if (a.reverse != b.reverse) return a.reverse < b.reverse;
        return a.position < b.position;
    };
    std::sort(sinks.begin(), sinks.end(), cursor_less);

    std::vector<std::vector<Vertex>> out;
    out.reserve(std::min<size_t>(sources.size(), max_paths > 0 ? max_paths : sources.size()));

    for (Cursor cursor : sources) {
        Cursor key{cursor.path_id, 0, cursor.reverse};
        auto first = std::lower_bound(sinks.begin(), sinks.end(), key, cursor_less);

        key.position = UINT32_MAX;
        auto last = std::upper_bound(sinks.begin(), sinks.end(), key, cursor_less);
        if (first == last) continue;

        auto target = last;
        if (!cursor.reverse) {
            target = std::upper_bound(
                first, last, cursor.position,
                [](uint32_t position, const Cursor& item) {
                    return position < item.position;
                }
            );
            if (target == last) continue;
        } else {
            target = std::lower_bound(
                first, last, cursor.position,
                [](const Cursor& item, uint32_t position) {
                    return item.position < position;
                }
            );
            if (target == first) continue;
            --target;
        }

        std::vector<Vertex> path{source};
        bool valid = true;
        while (cursor.position != target->position) {
            Vertex vertex = Vertex::none();
            if (!next(cursor, vertex) || graph_.node_deleted(vertex.node())) {
                valid = false;
                break;
            }
            if (!valid_step_(path.back(), vertex)) {
                valid = false;
                break;
            }
            path.push_back(vertex);
        }

        if (!valid || path.back() != sink) continue;
        if (std::find(out.begin(), out.end(), path) != out.end()) continue;

        out.push_back(std::move(path));
        if (max_paths > 0 && out.size() >= max_paths) break;
    }
    return out;
}

std::vector<Vertex> GfaPathWalker::extend(Cursor& cursor, uint64_t walk_bp) const
{
    const Vertex source = vertex_at_(cursor);
    if (source == Vertex::none() || walk_bp == 0) return {};

    std::vector<Vertex> path{source};
    uint64_t added_bp = 0;

    while (true) {
        Cursor next = cursor;
        if (!advance_(next)) break;

        const Vertex vertex = vertex_at_(next);
        if (vertex == Vertex::none()) break;

        const NodeId segment = vertex.node();
        if (graph_.node_deleted(segment)) break;
        if (!valid_step_(path.back(), vertex)) break;

        const uint32_t length = graph_.node_length(segment);
        const uint32_t overlap = graph_.get_arc_ow(path.back(), vertex);
        added_bp += length - std::min(length, overlap);

        cursor = next;
        path.push_back(vertex);
        if (added_bp >= walk_bp) break;
    }

    return path;
}
/* ================================================================================================================
 *                                            P-PATH WALKER END
 * ================================================================================================================ */
