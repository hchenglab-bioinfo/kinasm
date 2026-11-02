#pragma once
#include <algorithm>
#include <cctype>
#include <compare>
#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "gfa_parser_AUX.hpp"


class Vertex;

// A node (S line): its index in GfaGraph::nodes_
class NodeId {
public:
    NodeId() = default;
    constexpr explicit NodeId(uint32_t index) : index_(index) {}
    static constexpr NodeId none() { return NodeId(UINT32_MAX); }

    constexpr operator uint32_t() const { return index_; }
    constexpr Vertex forward() const;

private:
    uint32_t index_{0};
};

// A node on one strand, id = node << 1 | reverse: both strands of a node are neighbours in sorted order
class Vertex {
public:
    Vertex() = default;
    constexpr Vertex(NodeId node, bool reverse) : id_(uint32_t(node) << 1 | uint32_t(reverse)) {}
    static constexpr Vertex from_id(uint32_t id) { Vertex v; v.id_ = id; return v; }
    static constexpr Vertex none() { return from_id(UINT32_MAX); }

    constexpr NodeId   node() const       { return NodeId(id_ >> 1); }
    constexpr bool     is_reverse() const { return id_ & 1u; }
    constexpr char     strand() const     { return is_reverse() ? '-' : '+'; }
    constexpr Vertex   flip() const       { return from_id(id_ ^ 1u); }
    constexpr uint32_t id() const         { return id_; }

    constexpr auto operator<=>(const Vertex&) const = default;

private:
    uint32_t id_{0};
};

constexpr Vertex NodeId::forward() const { return Vertex(*this, false); }

// Key of the arc from -> to: from << 32 | to
constexpr uint64_t arc_key(Vertex from, Vertex to) { return uint64_t(from.id()) << 32 | to.id(); }

// One key for both strands of a link
constexpr uint64_t link_key(Vertex from, Vertex to) { return std::min(arc_key(from, to), arc_key(to.flip(), from.flip())); }

// The same walk read on the other strand
inline void reverse_walk(std::vector<Vertex>& walk) {
    std::reverse(walk.begin(), walk.end());
    for (Vertex& v : walk) v = v.flip();
}

template <> struct std::hash<NodeId> { size_t operator()(NodeId node) const noexcept { return uint32_t(node); } };
template <> struct std::hash<Vertex> { size_t operator()(Vertex v) const noexcept { return v.id(); } };

// Hash of a node name that also takes a string_view, so lookups need no string copy
struct NodeNameHash {
    using is_transparent = void;
    size_t operator()(std::string_view name) const noexcept { return std::hash<std::string_view>{}(name); }
};

// Node name -> node
using NodeNameMap = std::unordered_map<std::string, NodeId, NodeNameHash, std::equal_to<>>;

// A node (S line)
struct GfaNode {
    std::string name;
    std::string sequence{"*"};
    uint32_t    length{0};
    bool        deleted{false};
    bool        is_complex{false};

    std::vector<uint32_t> sample_ids;  // sorted unique ids

    GfaAux aux;
};

// A stretch of the original contig that a P line spells with other sequence (P line tag CE:Z)
struct ContigEdit {
    uint64_t begin{0}, end{0};  // contig bp replaced
    uint64_t length{0};         // bp put in their place
    int64_t shift{0};           // bp the edits before it add, so it starts at path bp begin - TB + shift
};

// A stretch of the original contig on one unitig of the sample (P line tag UT:Z)
struct UtgBlock {
    uint64_t begin{0}, end{0};  // contig bp
    std::string utg;            // e.g. "utg000123l"
};

// A path (P line)
struct GfaPath {
    std::string name;                      // e.g. "3C.h1tg000001l"
    std::vector<Vertex> vertices;
    std::string sample;                    // sample with the haplotype, e.g. "3C.hap1"
    uint64_t trimmed_bp{0};                // bp cut off the start of the contig (P line tag TB:i)
    uint64_t trimmed_end_bp{0};            // bp cut off the end of the contig (P line tag TE:i)
    std::string contig;                    // the original contig when the P line is named otherwise: moved or cut out (P line tag OC:Z)
    std::vector<ContigEdit> contig_edits;  // edited contig stretches, by position (P line tag CE:Z)
    std::vector<UtgBlock> utg_blocks;      // unitig blocks, by position (P line tag UT:Z)
};

// Sample msfix gives the co-assembly of a region (coasm12: P lines coasm12.h1tg000001l): a bridge, never a sample
inline std::string coassembly_sample(uint32_t region) { return "coasm" + std::to_string(region); }
inline bool is_coassembly_sample(const std::string& sample) {
    return sample.size() > 5 && sample.starts_with("coasm") && std::all_of(sample.begin() + 5, sample.end(), [](unsigned char c) { return std::isdigit(c); });
}
inline bool is_coassembly_name(const std::string& name) { return is_coassembly_sample(name.substr(0, name.find('.'))); }  // a P line or SN

// Backbone P lines: "component<N>" for the whole graph (global), "<sample>.component<N>" for one sample
inline bool is_global_component_path(const std::string& name) {
    return name.size() > 9 && name.starts_with("component") && std::all_of(name.begin() + 9, name.end(), [](unsigned char c) { return std::isdigit(c); });
}
inline bool is_component_path(const std::string& name) {
    const size_t marker = name.rfind(".component");
    return is_global_component_path(name) || (marker != std::string::npos && marker + 10 < name.size() && std::all_of(name.begin() + marker + 10, name.end(), [](unsigned char c) { return std::isdigit(c); }));
}

// A read placed on a node (A line)
struct GfaAlignment {
    NodeId unitig_node_id;
    uint32_t position_on_unitig{0};
    bool read_is_rev{false};
    std::string read_name;
    uint32_t read_start_pos{0}, read_end_pos{0};
    std::string optional_tags;
};

/* An arc: one strand of a link (L line); the arc added for the other strand is flagged complement,
   and a hairpin v -> v.flip() with ov == ow is its own complement
            |<--- lv --->|<-- ov -->|
    source: ------------------------>
                         ||overlap|||
                 target: -------------------------->
                         |<-- ow -->|<---- lw ---->|
*/
struct GfaArc {
    Vertex   source;
    uint32_t lv{0};
    Vertex   target;
    int32_t  ov{INT32_MAX}, ow{INT32_MAX};  // INT32_MAX until known
    uint32_t link_id{0};                    // slot in GfaGraph::link_aux_
    bool     complement{false};
    bool     deleted{false};

    auto operator<=>(const GfaArc&) const = default;  // all fields in order: equal arcs are identical, so the sorted order is fixed
};

// Graph order of a vertex (build_topo_index)
struct GfaTopoIndex {
    uint32_t scc_id{UINT32_MAX};     // strongly connected component (SCC) of the vertex
    uint32_t topo_rank{UINT32_MAX};  // order of the SCC in the condensed DAG (smaller = earlier)
    uint32_t scc_size{0};            // vertices in the SCC
    bool in_cycle{false};            // the SCC has more than one vertex, or the vertex links to itself
};
