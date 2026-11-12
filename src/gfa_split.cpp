#include "../include/gfa_split.hpp"

#include <algorithm>
#include <vector>

#include "../include/logger.hpp"
#include "../include/save.hpp"

// One GFA (and its noseq copy) per connected component: the lines of every component are gathered in one pass
uint32_t GfaSplitter::split_by_components(
    const std::string& prefix,
    bool write_paths,
    bool write_align,
    bool skip_complement
) {
    build_component_index(skip_complement);

    stage_stream() << "Splitting the graph into one GFA per component ...\n";

    // ------ Lines of each component, in file order ------
    struct ComponentLines {
        std::vector<uint32_t> nodes, arcs, paths, alignments;
    };
    std::vector<ComponentLines> components;
    const std::vector<uint32_t>& component_of = node_components();  // UINT32_MAX for deleted nodes

    for (uint32_t sid = 0; sid < nodes_.size(); ++sid) {
        const uint32_t cid = component_of[sid];
        if (cid == UINT32_MAX) continue;
        if (cid >= components.size()) components.resize(cid + 1);
        components[cid].nodes.push_back(sid);
    }
    for (uint32_t i = 0; i < arcs_.size(); ++i) {
        const GfaArc& arc = arcs_[i];
        if (arc.deleted || arc.complement) continue;
        const uint32_t cid = component_of[arc.source.node()];
        if (cid != UINT32_MAX && component_of[arc.target.node()] == cid) components[cid].arcs.push_back(i);
    }
    for (uint32_t i = 0; write_paths && i < paths_.size(); ++i) {
        const std::vector<Vertex>& vertices = paths_[i].vertices;
        if (vertices.empty()) continue;
        const uint32_t cid = component_of[vertices.front().node()];
        if (cid != UINT32_MAX && std::all_of(vertices.begin(), vertices.end(), [&](Vertex v) { return component_of[v.node()] == cid; })) components[cid].paths.push_back(i);
    }
    for (uint32_t i = 0; write_align && i < alignments_.size(); ++i) {
        const uint32_t cid = component_of[alignments_[i].unitig_node_id];
        if (cid != UINT32_MAX) components[cid].alignments.push_back(i);
    }

    // ------ Write ------
    uint32_t written = 0;
    for (uint32_t cid = 0; cid < components.size(); ++cid) {
        const ComponentLines& lines = components[cid];
        if (lines.nodes.empty()) continue;
        for (const bool write_seq : {true, false}) {
            SAVE saver(prefix + ".comp" + std::to_string(cid) + (write_seq ? ".gfa.gz" : ".noseq.gfa.gz"), threads_);
            saver.save(graph_header_(""));
            for (uint32_t sid : lines.nodes) write_node_line_(saver, nodes_[sid], write_seq);
            for (uint32_t i : lines.arcs) write_link_line_(saver, arcs_[i]);
            for (uint32_t i : lines.paths) write_path_line_(saver, paths_[i]);
            for (uint32_t i : lines.alignments) write_alignment_line_(saver, alignments_[i]);
        }
        ++written;
    }

    log_stream() << "  - Components written: " << written << " / " << components.size() << "\n";
    return written;
}
