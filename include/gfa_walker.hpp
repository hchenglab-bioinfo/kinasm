#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "gfa_parser.hpp"

class GfaWalkerLogger;

struct GreedyFrame {
    Vertex v{Vertex::none()};
    std::vector<Vertex> cand;
    size_t next{0};
};


/* ================================================================================================================
 *                                      GREEDY BRANCH TRACKER START
 * ================================================================================================================ */
class GreedyBranchTracker {
public:
    static constexpr uint64_t NO_BRANCH = UINT64_MAX;

    explicit GreedyBranchTracker(uint32_t stall_rounds);

    bool disabled() const;
    bool has_branch(uint64_t branch) const;
    uint32_t last_stall() const;

    uint64_t make_branch(Vertex src, Vertex next) const;
    void remove_closed(Vertex src, std::vector<Vertex>& cand) const;
    uint32_t stall(uint64_t branch);
    void reset(uint64_t branch);

private:
    uint32_t stall_rounds_{0};
    uint32_t last_stall_{0};
    std::unordered_map<uint64_t, uint32_t> stall_counts_;
    std::unordered_set<uint64_t> closed_branches_;
};
/* ================================================================================================================
 *                                       GREEDY BRANCH TRACKER END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                        GREEDY DFS CONTEXT START
 * ================================================================================================================ */
class GreedyDfsContext {
public:
    GreedyDfsContext(
        const GfaGraph& graph,
        Vertex src,
        Vertex sink,
        const std::unordered_set<Vertex>& region_set,
        bool skip_complement,
        uint32_t required_sample,
        const GfaWalkerLogger& log
    );

    bool use_topo_filter() const;
    uint32_t src_rank() const;
    uint32_t sink_rank() const;

    bool in_topo_window(Vertex v) const;
    bool valid_next(Vertex from, Vertex w, const std::unordered_set<NodeId>& on_path_seg) const;
    bool path_has_new_node(const std::vector<Vertex>& path, const std::unordered_set<Vertex>& covered) const;

    std::vector<Vertex> collect_candidates(
        Vertex from,
        const std::unordered_set<NodeId>& on_path_seg,
        const std::unordered_set<Vertex>& covered,
        const std::unordered_map<uint64_t, uint32_t>& edge_try_count
    ) const;

private:
    std::string reject_reason_(Vertex from, Vertex w, const std::unordered_set<NodeId>& on_path_seg) const;
    void build_sink_reachable_();

    void sort_candidates_(
        Vertex from,
        std::vector<Vertex>& cand,
        const std::unordered_set<Vertex>& covered,
        const std::unordered_map<uint64_t, uint32_t>& edge_try_count
    ) const;

private:
    const GfaGraph& graph_;
    const GfaWalkerLogger& log_;
    Vertex src_{Vertex::none()};
    Vertex sink_{Vertex::none()};
    const std::unordered_set<Vertex>& region_set_;
    bool skip_complement_{false};
    uint32_t required_sample_{UINT32_MAX};

    bool use_topo_filter_{false};
    uint32_t src_rank_{UINT32_MAX};
    uint32_t sink_rank_{UINT32_MAX};

    std::unordered_set<Vertex> sink_reachable_;
};
/* ================================================================================================================
 *                                         GREEDY DFS CONTEXT END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                            GFA WALKER START
 * ================================================================================================================ */
class GfaWalker {
public:
    explicit GfaWalker(const GfaGraph& graph);

    std::vector<std::vector<Vertex>> enumerate_paths_greedy_DFS(
        Vertex src,
        Vertex sink,
        const std::unordered_set<Vertex>& region_set,
        uint32_t max_depth,
        uint32_t max_paths,
        bool skip_complement,
        bool& hit_limits,
        uint64_t max_states,
        uint32_t stall_rounds = 2,
        uint32_t required_sample = UINT32_MAX
    ) const;

    std::vector<std::vector<Vertex>> open_walk(
        Vertex src,
        const std::unordered_set<Vertex>& region_set,
        uint32_t max_depth,
        bool skip_complement,
        uint64_t max_states,
        uint64_t walk_bp,
        const std::unordered_set<NodeId>* blocked_nodes = nullptr,
        uint32_t required_sample = UINT32_MAX
    ) const;

    std::string get_sequence_after(Vertex from, uint32_t bp) const;

private:
    static uint64_t hash_vec_(const std::vector<Vertex>& vec);

private:
    const GfaGraph& graph_;
};
/* ================================================================================================================
 *                                            GFA WALKER END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                           P-PATH WALKER START
 * ================================================================================================================ */
class GfaPathWalker {
public:
    struct Cursor {
        uint32_t path_id{UINT32_MAX};
        uint32_t position{UINT32_MAX};
        bool reverse{false};

        bool valid() const { return path_id != UINT32_MAX; }
    };

    explicit GfaPathWalker(const GfaGraph& graph);

    bool empty() const { return positions_.empty(); }
    std::vector<Cursor> locate(Vertex vertex) const;
    bool preceded_by(const Cursor& cursor, Vertex vertex) const;
    bool next(Cursor& cursor, Vertex& vertex) const;

    std::vector<std::vector<Vertex>> paths_between(
        Vertex source,
        Vertex sink,
        uint32_t max_paths
    ) const;

    std::vector<Vertex> extend(Cursor& cursor, uint64_t walk_bp) const;

private:
    struct Position {
        uint32_t path_id{UINT32_MAX};
        uint32_t position{UINT32_MAX};
    };

    Vertex vertex_at_(const Cursor& cursor) const;
    bool advance_(Cursor& cursor) const;
    bool valid_step_(Vertex from, Vertex to) const;

private:
    const GfaGraph& graph_;
    std::vector<uint64_t> offsets_;  // node -> range in positions_
    std::vector<Position> positions_;
};
/* ================================================================================================================
 *                                            P-PATH WALKER END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                       SOURCE-AWARE WALKER START
 * ================================================================================================================ */
class GfaSourceWalker {
public:
    struct Options {
        // Sample IDs come from GfaGraph::sample_names(); source_scope excludes non-haplotype SN labels.
        uint32_t preferred_source{UINT32_MAX};
        const std::unordered_set<uint32_t>* source_scope{nullptr};
        const std::unordered_map<uint64_t, std::vector<uint32_t>>* transition_sources{nullptr}; // oriented P-path edge -> source IDs
        const std::vector<uint8_t>* soft_blocked{nullptr};  // dense flags indexed by node
        uint8_t soft_block_flags{1};  // a node whose flags equal these is tried last
        const std::vector<uint8_t>* allowed_sources{nullptr};  // dense flags indexed by source ID
        uint8_t allowed_flags{0};  // a link is walked only when one of its sources has one of these flags
        uint32_t max_depth{4096};
        uint64_t max_bp{UINT64_MAX}, max_states{1000000};
        bool skip_complement{false};
    };

    struct Result {
        std::vector<Vertex> vertices;  // source and sink included
        uint64_t states{0};
        bool truncated{false};

        explicit operator bool() const { return !vertices.empty(); }
    };

    explicit GfaSourceWalker(const GfaGraph& graph);
    Result walk(Vertex source, Vertex sink, const Options& options) const;
    Result walk(Vertex source, Vertex sink) const { return walk(source, sink, Options{}); }

private:
    const GfaGraph& graph_;
};
/* ================================================================================================================
 *                                        SOURCE-AWARE WALKER END
 * ================================================================================================================ */
