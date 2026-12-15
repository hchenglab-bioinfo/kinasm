#pragma once
#include <cstdint>
#include <initializer_list>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <variant>
#include <vector>

#include "gfa_parser_types.hpp"

class SAVE;
namespace gfa_name_check { class FileRenamePlan; }

// A tag a GFA writer puts on its lines: the line type, the tag and what it holds
struct GfaTagNote {
    const char* line;
    const char* tag;
    const char* meaning;
};

// GFA header lines: version, program, command line, then a comment for each tag the file uses
std::string gfa_header(const std::string& command_line, std::initializer_list<GfaTagNote> tags);
std::string infer_graph_sample(const std::string& path);
bool parse_haplotype_name(const std::string& name, std::string& sample, uint8_t& hap);
std::string gfa_sample_name_from_p_path(const std::string& name);

/* ================================================================================================================
 *                                              GFA GRAPH START
 * ================================================================================================================ */
class GfaGraph {
public:
    // ======== Load and save ========
    void load_from_GFA(
        const std::vector<std::string>& filenames,
        const std::vector<std::string>& sample_names = {},
        bool read_links = true,
        const std::vector<uint32_t>& duplicate_groups = {}
    );
    void save_to_disk(const std::string& filename, bool write_paths, bool write_align, bool write_seq, const std::string& command_line = "") const;
    void set_forbid_overlap(bool forbid) { forbid_overlap_ = forbid; }
    void set_need_sequence(bool need)    { need_sequence_ = need; }
    void set_threads(uint32_t threads)   { threads_ = threads; }
    uint32_t threads() const             { return threads_; }

    // ======== Nodes ========
    size_t node_count() const   { return nodes_.size(); }
    size_t vertex_count() const { return nodes_.size() * 2; }
    const GfaNode* find_node(NodeId node) const   { return node < nodes_.size() ? &nodes_[node] : nullptr; }
    const std::string& node_name(NodeId node) const;
    uint32_t node_length(NodeId node) const       { return node < nodes_.size() ? nodes_[node].length : 0; }
    bool node_deleted(NodeId node) const          { return node < nodes_.size() ? nodes_[node].deleted : true; }
    bool node_is_complex(NodeId node) const       { return node < nodes_.size() && !nodes_[node].deleted && nodes_[node].is_complex; }
    const std::vector<uint32_t>& node_sample_ids(NodeId node) const;
    NodeId node_id(std::string_view name) const;
    std::vector<std::string> node_names() const;
    std::string vertex_name(Vertex v) const       { return node_name(v.node()) + v.strand(); }

    // ======== Arcs ========
    const std::vector<GfaArc>& arcs() const { return arcs_; }
    auto out_arcs(Vertex v) const { return arc_block_(v) | std::views::filter([](const GfaArc& arc) { return !arc.deleted; }); }
    std::vector<const GfaArc*> in_arcs(Vertex v) const;
    size_t count_links() const;
    static std::string format_overlap_field(int32_t ov, int32_t ow);

    // ======== Paths and reads ========
    const std::vector<GfaPath>& paths() const           { return paths_; }
    const std::vector<GfaAlignment>& alignments() const { return alignments_; }

    // ======== Sequences ========
    std::string get_oriented_sequence(Vertex v, uint32_t ow = 0, uint32_t len = UINT32_MAX) const;
    std::string get_path_sequence(const std::vector<Vertex>& walk) const;
    std::vector<uint32_t> get_path_overlaps(const std::vector<Vertex>& walk) const;
    uint32_t get_arc_ow(Vertex from, Vertex to) const;

    // ======== Components and topology ========
    void build_component_index(bool skip_complement = false);
    const std::vector<uint32_t>& node_components() const { return node_components_; }
    uint32_t node_component(NodeId node) const;
    uint32_t component_size(uint32_t component) const;

    void build_topo_index(bool skip_complement = false);
    const std::vector<GfaTopoIndex>& topo_index() const { return topo_index_; }
    uint32_t vertex_topo_rank(Vertex v) const;
    bool vertex_in_cycle(Vertex v) const;

    void detect_complex_regions(uint16_t cx_branch_deg, uint16_t cx_hub_deg, uint32_t cx_min_nodes, uint32_t cx_min_branches, bool skip_complement = false);
    void mark_nodes_complex(const std::vector<NodeId>& nodes);

    // ======== Samples ========
    const std::vector<std::string>& sample_names() const { return sample_id_to_name_; }
    static void merge_sample_ids_into(std::vector<uint32_t>& dst, const std::vector<uint32_t>& src);
    static void merge_variant_tags_into(GfaAux& dst, const GfaAux& src);
    bool intersect_node_sample(NodeId a, NodeId b) const;
    bool same_node_sample(NodeId a, NodeId b) const;

protected:
    // ======== Building, editing and writing ========
    static std::string graph_header_(const std::string& command_line);

    NodeId add_node_(const std::string& name, const std::string& sequence, const std::vector<uint32_t>& sample_ids = {});
    bool delete_node_(NodeId node);
    std::string slice_sequence_(NodeId node, uint32_t beg, uint32_t end, bool reverse) const;

    GfaArc& add_arc_(Vertex from, Vertex to, int32_t ov, int32_t ow);
    std::vector<size_t> out_arc_ids_(Vertex v, bool skip_self = false) const;
    std::vector<size_t> in_arc_ids_(Vertex v, bool skip_self = false) const;

    void rebuild_after_edits_();
    void purge_deleted_arcs_();

    void write_node_line_(SAVE& saver, const GfaNode& node, bool write_seq) const;
    void write_link_line_(SAVE& saver, const GfaArc& arc) const;
    void write_path_line_(SAVE& saver, const GfaPath& path) const;
    void write_alignment_line_(SAVE& saver, const GfaAlignment& alignment) const;

    uint32_t SN_id_or_add_(const std::string& name);
    std::string sample_ids_to_csv_(const std::vector<uint32_t>& ids) const;
    size_t register_node_names_(const std::vector<std::string>& filenames, const std::vector<std::string>& sample_names, const std::vector<uint32_t>& duplicate_groups, bool namespace_all,
                                std::vector<gfa_name_check::FileRenamePlan>& plans, std::vector<std::string>& file_samples);

    // ======== Graph data ========
    std::vector<GfaNode> nodes_;
    NodeNameMap name_to_id_map_;
    std::unordered_map<std::string, NodeId> original_name_to_id_;
    bool track_original_names_{false};
    uint64_t total_node_length_{0};
    uint32_t threads_{1};                                       // threads that read and parse the input lines and compress the .gz outputs

    std::vector<std::string> sample_id_to_name_;                // sample id -> sample name (S line SN tags and -n/--name)
    std::unordered_map<std::string, uint32_t> sample_name_to_id_;

    std::vector<GfaArc> arcs_;                                  // sorted by source vertex after loading or rebuilding
    std::vector<GfaAux> link_aux_;                              // tags of each link, indexed by GfaArc::link_id
    std::vector<GfaPath> paths_;
    std::vector<GfaAlignment> alignments_;

private:
    std::span<const GfaArc> arc_block_(Vertex v) const {
        if (size_t(v.id()) + 1 >= arc_offsets_.size()) return {};
        return {arcs_.data() + arc_offsets_[v.id()], arcs_.data() + arc_offsets_[v.id() + 1]};
    }

    struct LineBatch;
    struct NodeRecord;
    struct LinkRecord;
    struct LineError;
    using ParsedLine = std::variant<std::monostate, NodeRecord, LinkRecord, GfaPath, GfaAlignment, LineError>;

    bool input_node_names_need_namespace_(const std::vector<std::string>& filenames, const std::vector<uint32_t>& duplicate_groups) const;
    void load_gfa_file_(const std::string& filename, const gfa_name_check::FileRenamePlan& plan, const std::string& sample_name, bool read_links);
    std::vector<ParsedLine> parse_batch_(const LineBatch& batch, const gfa_name_check::FileRenamePlan& plan) const;
    ParsedLine parse_s_line_(std::string_view line, uint64_t line_no) const;
    ParsedLine parse_l_line_(std::string_view line, uint64_t line_no) const;
    ParsedLine parse_p_line_(std::string_view line, uint64_t line_no) const;
    ParsedLine parse_a_line_(std::string_view line, uint64_t line_no) const;
    void add_parsed_lines_(std::vector<ParsedLine>& lines, const std::string& filename, const std::string& sample_name);
    void add_node_record_(NodeRecord& node, const std::string& sample_name);
    void add_link_record_(LinkRecord& link);
    std::vector<uint32_t> parse_sample_csv_(std::string_view csv);

    void finalize_();
    void delete_empty_nodes_();
    void sort_arcs_();
    void index_arcs_();
    void fill_missing_overlaps_();
    void add_complement_arcs_();
    void update_arc_lengths_();
    void print_graph_stats_() const;

    bool forbid_overlap_{false};
    bool need_sequence_{false};
    bool has_overlap_{false};
    std::vector<uint32_t> arc_offsets_;      // arcs_[arc_offsets_[v], arc_offsets_[v + 1]) leave vertex v
    std::vector<uint32_t> node_components_;  // node -> component
    std::vector<uint32_t> component_sizes_;  // component -> nodes
    std::vector<GfaTopoIndex> topo_index_;   // vertex -> SCC and graph order
};
/* ================================================================================================================
 *                                               GFA GRAPH END
 * ================================================================================================================ */
