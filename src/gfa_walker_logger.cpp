#include "../include/gfa_walker_logger.hpp"

#include "../include/logger.hpp"


GfaWalkerLogger::GfaWalkerLogger(const GfaGraph& graph, bool enabled)
    : graph_(graph),
      enabled_(enabled)
{}

bool GfaWalkerLogger::enabled() const {
    return enabled_;
}

std::string GfaWalkerLogger::indent(int level) const {
    return std::string(level * 2, ' ');
}

void GfaWalkerLogger::path(const std::vector<Vertex>& p, int level, const std::string& title) const {
    if (!enabled_) return;

    debug_stream() << indent(level) << title << "\n";
    for (Vertex v : p) {
        debug_stream() << indent(level + 1) << graph_.node_name(v.node()) << "\n";
    }
}

void GfaWalkerLogger::greedy_header(
    Vertex src,
    Vertex sink,
    uint32_t max_depth,
    uint32_t max_paths,
    uint64_t max_states,
    uint32_t stall_rounds,
    bool use_topo,
    uint32_t src_rank,
    uint32_t sink_rank,
    size_t region_size
) const {
    if (!enabled_) return;

    debug_stream() << "=========================================\n";
    debug_stream() << "Enumerate greedy DFS paths\n";
    debug_stream() << indent(1) << "src       : " << graph_.node_name(src.node()) << "\n";
    debug_stream() << indent(1) << "sink      : " << graph_.node_name(sink.node()) << "\n";
    debug_stream() << indent(1) << "max_depth : " << max_depth << "\n";
    debug_stream() << indent(1) << "max_paths : " << max_paths << "\n";
    debug_stream() << indent(1) << "max_states : " << max_states << "\n";
    debug_stream() << indent(1) << "stall_rounds : " << stall_rounds << "\n";
    debug_stream() << indent(1) << "region_sz : " << region_size << "\n";

    if (use_topo) {
        debug_stream() << indent(1) << "topo_win  : " << src_rank << " .. " << sink_rank << "\n";
    }
}

void GfaWalkerLogger::greedy_round(
    uint32_t round,
    size_t path_count,
    size_t covered_count,
    uint32_t stall_count,
    uint64_t dfs_states
) const {
    if (!enabled_) return;

    debug_stream() << "\n";
    debug_stream() << indent(1) << "round " << round << "\n";
    debug_stream() << indent(2) << "path_count   : " << path_count << "\n";
    debug_stream() << indent(2) << "covered      : " << covered_count << "\n";
    debug_stream() << indent(2) << "stall_count  : " << stall_count << "\n";
    debug_stream() << indent(2) << "dfs_states   : " << dfs_states << "\n";
}

void GfaWalkerLogger::greedy_start(Vertex src) const {
    if (!enabled_) return;
    debug_stream() << indent(2) << "start greedy DFS from " << graph_.node_name(src.node()) << "\n";
}

void GfaWalkerLogger::greedy_expand(Vertex v, size_t depth, size_t out_arcs) const {
    if (!enabled_) return;
    debug_stream() << indent(2) << "expand " << graph_.node_name(v.node()) << "  depth=" << depth << "  out_arcs=" << out_arcs << "\n";
}

void GfaWalkerLogger::greedy_candidate(Vertex w, uint32_t len, bool used, uint32_t edge_try) const {
    if (!enabled_) return;
    debug_stream() << indent(3) << "candidate " << graph_.node_name(w.node()) << "  len=" << len << "  used=" << (used ? "yes" : "no") << "  edge_try=" << edge_try << "\n";
}

void GfaWalkerLogger::greedy_skip(Vertex from, Vertex to, const std::string& reason) const {
    if (!enabled_) return;
    debug_stream() << indent(3) << "skip " << graph_.node_name(from.node()) << " -> " << graph_.node_name(to.node()) << "  reason=" << reason << "\n";
}

uint32_t GfaWalkerLogger::edge_try_(
    Vertex from,
    Vertex to,
    const std::unordered_map<uint64_t, uint32_t>& edge_try_count
) const {
    const auto it = edge_try_count.find(arc_key(from, to));
    return it == edge_try_count.end() ? 0u : it->second;
}

void GfaWalkerLogger::greedy_sorted_candidates(
    const std::vector<Vertex>& cand,
    Vertex from,
    const std::unordered_set<Vertex>& covered,
    const std::unordered_map<uint64_t, uint32_t>& edge_try_count
) const {
    if (!enabled_ || cand.empty()) return;

    debug_stream() << indent(2) << "sorted candidates:\n";

    for (Vertex v : cand) {
        const NodeId sid = v.node();
        debug_stream() << indent(3) << graph_.node_name(sid) << "  len=" << graph_.node_length(sid) << "  used=" << (covered.find(v) != covered.end() ? "yes" : "no") << "  edge_try=" << edge_try_(from, v, edge_try_count) << "\n";
    }
}

void GfaWalkerLogger::greedy_choose(Vertex w, size_t rank, size_t total) const {
    if (!enabled_) return;
    debug_stream() << indent(2) << "choose candidate: " << graph_.node_name(w.node()) << "  rank=" << rank << "/" << total << "\n";
}

void GfaWalkerLogger::greedy_backtrack(Vertex v, const std::string& reason) const {
    if (!enabled_) return;
    debug_stream() << indent(2) << reason << " at " << graph_.node_name(v.node()) << ", backtrack\n";
}

void GfaWalkerLogger::greedy_record(const std::vector<Vertex>& p, size_t path_id, bool has_new_node) const {
    if (!enabled_) return;

    debug_stream() << indent(2) << "record unique path #" << path_id << "  len=" << p.size() << "  new_node=" << (has_new_node ? "yes" : "no") << "\n";
    path(p, 3, "full path:");
}

void GfaWalkerLogger::greedy_discard(const std::vector<Vertex>& p, const std::string& reason, uint32_t next_stall) const {
    if (!enabled_) return;

    debug_stream() << indent(2) << "path discarded, " << reason << "\n";
    path(p, 3, "discarded path:");
    debug_stream() << indent(2) << "stall_count -> " << next_stall << "\n";
}

void GfaWalkerLogger::greedy_summary(size_t path_count, size_t covered_count, uint64_t dfs_states, uint32_t rounds) const {
    if (!enabled_) return;

    debug_stream() << "\n";
    debug_stream() << "  Greedy enumeration finished\n";
    debug_stream() << indent(2) << "total paths : " << path_count << "\n";
    debug_stream() << indent(2) << "covered     : " << covered_count << "\n";
    debug_stream() << indent(2) << "dfs_states  : " << dfs_states << "\n";
    debug_stream() << indent(2) << "rounds      : " << rounds << "\n";
    debug_stream() << "=========================================\n";
}

void GfaWalkerLogger::open_header(Vertex src, uint64_t walk_bp, uint32_t max_depth, uint64_t max_states) const {
    if (!enabled_) return;

    debug_stream() << "=========================================\n";
    debug_stream() << "Open greedy walk\n";
    debug_stream() << indent(1) << "src       : " << graph_.node_name(src.node()) << "\n";
    debug_stream() << indent(1) << "walk_bp   : " << walk_bp << "\n";
    debug_stream() << indent(1) << "max_depth : " << max_depth << "\n";
    debug_stream() << indent(1) << "arc_guard : " << max_states << "\n";
}

void GfaWalkerLogger::open_step(Vertex from, Vertex to) const {
    if (!enabled_) return;
    debug_stream() << indent(1) << "step: " << graph_.node_name(from.node()) << " -> " << graph_.node_name(to.node()) << "\n";
}

void GfaWalkerLogger::open_summary(const std::vector<Vertex>& p, uint64_t bp) const {
    if (!enabled_) return;

    debug_stream() << "  Open walk finished\n";
    debug_stream() << indent(2) << "bp   : " << bp << "\n";
    debug_stream() << indent(2) << "nodes: " << p.size() << "\n";
    path(p, 2, "path:");
    debug_stream() << "=========================================\n";
}
