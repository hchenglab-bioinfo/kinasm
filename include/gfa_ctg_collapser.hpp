#pragma once

#include "gfa_collapser.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class CtgCollapseDebugger;
class CtgRepeatNormalizer;

// Backbone P lines of the collapse: "component<N>" for the whole graph, "<sample>.component<N>" for one sample
bool is_global_component_path(const std::string& name);
bool is_component_path(const std::string& name);

/* ================================================================================================================
 *                                        CTG COLLAPSER START
 * ================================================================================================================ */
class GfaCtgCollapser : public GfaCollapser {
public:
    using GfaCollapser::GfaCollapser;

    void load_haplotypes(
        const std::vector<std::string>& hap1_files,
        const std::vector<std::string>& hap2_files,
        const std::vector<std::string>& sample_names,
        uint32_t min_contig_len,
        bool map_original_names = false
    );

    void merge_haplotypes(
        const std::vector<std::string>& vcf_files,
        const std::string& prefix,
        double min_anchor_coverage,
        uint32_t short_contig_len,
        bool anchor_only
    );

    std::vector<std::string> build_ctg_graph(const CollapseOpts& options) const;

    void rebuild_component_paths();

    // Normalize repeat-only bubbles from the final contig P-lines.
    size_t normalize_repeat_paths(const CollapseOpts& options, BubbleOpts bubble_options);

    // Where place_contigs sends a contig, given a component: into it, or anywhere but there
    enum class ContigTarget { into, away_from };
    // Windows on the layout of a component (bp along its backbone): backbones and side stretches are cut to them alike
    struct Windows {
        std::unordered_map<std::string, std::pair<int64_t, int64_t>> queries;  // contig to place -> [begin, end)
        std::unordered_map<std::string, std::pair<int64_t, bool>> layout;  // contig P line -> origin, and whether it runs against the layout: base x lies at origin + x, or at origin - 1 - x
    };

    // Places extra contigs, used in the misassembled contig ends and co-assembled contigs.
    std::unordered_set<std::string> place_contigs(
        const std::unordered_map<std::string, uint32_t>& components,
        ContigTarget direction,
        const std::string& prefix,
        const Windows* windows = nullptr
    );

private:
    friend class CtgCollapseDebugger;
    friend class CtgRepeatNormalizer;

    struct SegmentOrigin {
        uint32_t sample{UINT32_MAX};
        uint8_t hap{0};
    };

    struct Anchor {
        uint32_t a_sid{0}, b_sid{0};
        uint32_t a_beg{0}, a_end{0};
        uint32_t b_beg{0}, b_end{0};
        bool reverse{false};
        const std::string* read_name{nullptr};
    };

    struct AnchorBlock {
        uint32_t a_sid{0}, b_sid{0};
        uint32_t a_beg{0}, a_end{0};
        uint32_t b_beg{0}, b_end{0};
        uint32_t anchors{0};
        bool reverse{false};
    };

    struct Backbone {
        std::string name;
        uint32_t sid{0};
    };

    struct ReadOccurrence {
        const GfaAlignment* hap1{nullptr};
        const GfaAlignment* hap2{nullptr};
        uint32_t hap1_count{0};
        uint32_t hap2_count{0};
    };

    struct PathPiece {
        uint32_t vertex{0};
        uint32_t beg{0}, end{0};
    };

    // A path to align: a backbone, a slice of one, a side stretch, or a contig to place
    struct AlignedPath {
        std::string name;
        std::string sequence;
        std::vector<PathPiece> pieces;
        uint32_t id{0};
        uint32_t sample{0};
        uint32_t target{UINT32_MAX};  // its component, or its slice when the placement has windows
        uint32_t owner{UINT32_MAX};  // a side stretch: the backbone it branches off (none when cut to windows)
    };

    struct PathHit {
        uint32_t rid{0};
        uint32_t ref_beg{0}, ref_end{0};
        uint32_t query_beg{0}, query_end{0};
        uint32_t raw_query_beg{0}, raw_query_end{0};
        uint32_t matches{0}, block_len{0};
        uint8_t mapq{0};
        bool reverse{false};
        std::string cigar;
        std::vector<CIGAR::COp> ops;
    };

    // The hits of a query on one strand of a reference
    struct PathPair {
        uint32_t qid{0};
        uint32_t rid{0};
        uint32_t query_beg{UINT32_MAX}, query_end{0};
        uint32_t raw_query_beg{UINT32_MAX}, raw_query_end{0};
        uint32_t ref_beg{UINT32_MAX}, ref_end{0};
        uint64_t span{0};
        uint64_t matches{0};
        uint64_t block_len{0};
        bool short_component{false};
        bool strong{false};  // sample mode: it joins the two components
        std::vector<PathHit> hits;
    };

    std::vector<SegmentOrigin> origins_;
    std::vector<Backbone> backbones_;
    std::vector<std::string> sample_names_;

    static std::string file_prefix_(const std::string& path);
    static uint32_t alignment_span_(const GfaAlignment& alignment, uint32_t segment_len);
    static bool intervals_overlap_(uint32_t a_beg, uint32_t a_end, uint32_t b_beg, uint32_t b_end);

    void index_origins_(const std::vector<std::string>& sample_names);
    void filter_short_contigs_(uint32_t min_contig_len);
    void namespace_segment_names_(const std::string& prefix);
    void initialize_backbones_();

    // One A-line placement expressed as a coordinate-map row.
    struct ReadPlacement {
        std::string node, read;
        uint32_t node_beg{0}, read_beg{0}, read_end{0};
        bool reverse{false};
    };
    void collect_read_placements_(const std::string& utg_file, const std::string& name_prefix, std::vector<ReadPlacement>& rows) const;
    static void save_read_map_(std::vector<ReadPlacement>& rows, const std::string& file);
    
    std::vector<Anchor> collect_unique_shared_anchors_() const;
    std::vector<AnchorBlock> build_anchor_blocks_(std::vector<Anchor> anchors) const;
    std::vector<AnchorBlock> select_nonconflicting_blocks_(
        std::vector<AnchorBlock> blocks,
        uint32_t short_contig_len
    ) const;
    std::vector<AnchorBlock> filter_spanning_blocks_(
        std::vector<AnchorBlock> blocks,
        double min_coverage
    ) const;
    void align_unanchored_contigs_(
        const std::vector<AnchorBlock>& blocks,
        uint32_t short_contig_len,
        const std::string& prefix
    );
    std::vector<AnchorBlock> build_alignment_regions_(
        const std::vector<AnchorBlock>& anchors,
        bool anchor_only
    ) const;
    std::vector<BubbleAlignment> align_block_(const AnchorBlock& block);
    void align_regions_(const std::vector<AnchorBlock>& regions);
    void rebuild_backbone_paths_(const SegReplace::Expander& expander);
    std::vector<GfaPath> build_component_paths_(
        const std::vector<size_t>& path_ids,
        const std::string& name_prefix,
        size_t* component_count = nullptr,
        uint64_t* removed_cycle_edges = nullptr
    ) const;
    void append_component_paths_();
    void merge_samples_(
        const std::vector<std::string>& files,
        const std::vector<std::string>& sample_names,
        const std::string& prefix,
        uint32_t short_contig_len,
        const std::string& command_line
    );
    std::vector<AlignedPath> build_aligned_paths_(
        const std::vector<std::string>& sample_names,
        const std::unordered_map<std::string, uint32_t>* query_targets = nullptr,
        const Windows* windows = nullptr
    ) const;
    void spell_path_(const GfaPath& path, AlignedPath& aligned, size_t first = 0, size_t last = SIZE_MAX) const;
    static uint32_t best_reference_sample_(
        const std::vector<AlignedPath>& aligned_paths,
        uint64_t& reference_n50
    );
    std::vector<BubbleAlignment> align_queries_(
        const std::vector<AlignedPath>& aligned_paths,
        const std::vector<std::string>& sample_names,
        const std::string& prefix,
        uint32_t short_contig_len,
        const std::unordered_map<std::string, uint32_t>* query_targets = nullptr,
        ContigTarget direction = ContigTarget::away_from
    );
    void apply_path_alignments_(const std::string& prefix);
    std::vector<PathPair> build_path_pairs_(
        std::vector<std::vector<PathHit>> hits,
        const std::vector<AlignedPath>& aligned_paths,
        uint32_t short_contig_len
    ) const;
    std::vector<std::vector<PathHit>> select_sample_hits_(
        std::vector<std::vector<PathHit>> hits,
        const std::vector<AlignedPath>& aligned_paths,
        uint32_t short_contig_len
    ) const;
    std::vector<std::vector<PathHit>> select_placement_hits_(
        std::vector<std::vector<PathHit>> hits,
        const std::vector<AlignedPath>& aligned_paths
    ) const;
    std::vector<BubbleAlignment> split_path_alignment_(
        const AlignedPath& ref,
        const AlignedPath& query,
        bool query_reverse,
        uint32_t ref_beg,
        uint32_t query_beg,
        uint8_t mapq,
        const std::vector<CIGAR::COp>& ops
    ) const;
};
/* ================================================================================================================
 *                                         CTG COLLAPSER END
 * ================================================================================================================ */

/* ================================================================================================================
 *                                      CTG REPEAT NORMALIZER START
 * ================================================================================================================ */
class CtgRepeatNormalizer {
public:
    CtgRepeatNormalizer(
        GfaCtgCollapser& graph,
        const CollapseOpts& options,
        BubbleOpts bubble_options
    );

    size_t run();

private:
    struct Occurrence {
        uint32_t path{0};
        uint32_t pos{0};
    };

    struct PathAnnotation {
        std::vector<uint8_t> repeat;
        bool valid{false};
    };

    struct Edit {
        uint32_t path{0};
        uint32_t begin{0}, end{0};
        std::vector<PathSegment> replacement;
    };

    struct Candidate {
        uint64_t length{0};
        std::vector<Edit> edits;
        std::vector<uint64_t> alternative_edges;
        std::vector<uint32_t> removed_nodes;
        std::vector<uint32_t> template_nodes;
        std::vector<uint32_t> sample_ids;
    };

    GfaCtgCollapser& graph_;
    const uint32_t min_repeat_len_;
    const uint32_t max_repeat_period_;
    const uint32_t max_repeat_mismatch_;
    BubbleOpts bubble_options_;

    std::vector<PathAnnotation> annotations_;
    std::unordered_map<uint32_t, std::vector<Occurrence>> starts_;
    std::vector<uint32_t> path_occurrences_;

    static bool is_component_path_(const std::string& name);
    static uint32_t path_vertex_(const PathSegment& segment);

    PathAnnotation annotate_path_(size_t path_id) const;
    void annotate_paths_();
    void index_bubble_starts_(const std::vector<GfaBubble::Bubble>& bubbles);
    bool build_candidate_(const GfaBubble::Bubble& bubble, Candidate& candidate) const;
    size_t apply_candidates_(std::vector<Candidate> candidates);
};
/* ================================================================================================================
 *                                       CTG REPEAT NORMALIZER END
 * ================================================================================================================ */

/* ================================================================================================================
 *                                      CTG COLLAPSE DEBUG START
 * ================================================================================================================ */
class CtgCollapseDebugger {
public:
    static void inputs(
        const std::vector<std::string>& hap1_files,
        const std::vector<std::string>& hap2_files,
        const std::vector<std::string>& sample_names
    );
    static void anchor_decision(
        const GfaCtgCollapser& collapser,
        const GfaCtgCollapser::Anchor& anchor,
        const char* decision
    );
    static void blocks(
        const GfaCtgCollapser& collapser,
        const std::vector<GfaCtgCollapser::AnchorBlock>& blocks,
        const char* stage
    );
    static void pair_score(
        const GfaCtgCollapser& collapser,
        uint32_t a_sid,
        uint32_t b_sid,
        uint64_t anchors,
        uint64_t span,
        bool selected
    );
    static void block_decision(
        const GfaCtgCollapser& collapser,
        const GfaCtgCollapser::AnchorBlock& block,
        const char* decision
    );
    static void alignment(
        const GfaCtgCollapser& collapser,
        const GfaCtgCollapser::AnchorBlock& block,
        size_t alignment_count
    );
    static void paths(const GfaCtgCollapser& collapser);
};
/* ================================================================================================================
 *                                       CTG COLLAPSE DEBUG END
 * ================================================================================================================ */
