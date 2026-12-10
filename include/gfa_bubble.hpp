#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <ostream>
#include <queue>
#include <stack>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <mutex>

#include "logger.hpp"
#include "CommandOptions.hpp"
#include "gfa_parser.hpp"
#include "gfa_walker.hpp"
#include "gfa_bubble_types.hpp"
#include "gfa_bubble_logger.hpp"
#include "minimizer_dna.hpp"

#include "bloom_filter.hpp"

#include "gfa_name.hpp"
#include "seq_utils.hpp"
#include "save.hpp"


namespace GfaBubble {

class HomologousPathEnumerator;

class GfaBubbleFinder {

    friend class HomologousPathEnumerator;

public:
    GfaBubbleFinder(const GfaGraph& graph, BubbleOpts params);
    
    void find_bubbles();
    void filter_nested_bubbles();
    const std::vector<Bubble>& get_bubbles() const noexcept { return bubbles_; }
    void save_bubble_as_gfa(const std::string& output_file, const uint32_t min_bubble_len, const uint32_t min_bubble_nodes, bool write_seq = true, const std::string& command_line = "") const;
    std::vector<MosaicSite> save_bubble_as_vcf(
        const std::string& output_prefix,
        const std::vector<ReferencePath>& reference_paths,
        const std::unordered_map<std::string, std::string>& child_parents = {}
    ) const;
    void print_bubbles() const;

    void find_homologous_paths();
    const std::vector<HomologousPath>& get_homologous_paths() const { return homologous_paths_; }
    void print_homologous_paths() const;
    void label_path_clusters();

    std::vector<NodeId> collect_orientation_conflict_nodes() const;

    static std::vector<Vertex> trim_path_cluster_anchors(const std::vector<Vertex>& path, Type type);

private:
    bool is_strict_source_(Vertex vtx, std::vector<Vertex>& tgt) const;  // Collect first‑step targets of v (unique by segment id)
    void collect_strict_sources_tips_();
    bool is_strict_sink_(Vertex vtx, Vertex w) const;  // Check whether w is a strict sink

    bool find_common_nearest_sink_(Vertex source, const std::vector<Vertex>& seeds, uint64_t bfs_limit, Vertex& best_sink, std::unordered_set<Vertex>& region_set);
    std::vector<std::vector<Vertex>> enumerate_bubble_paths_(
        Vertex source,
        Vertex sink,
        const std::unordered_set<Vertex>& region_set,
        uint32_t max_depth,
        bool& hit_limits
    ) const;
    std::vector<std::vector<Vertex>> enumerate_vcf_paths_(
        Vertex source,
        Vertex sink,
        const std::unordered_set<Vertex>& region_set,
        uint32_t max_depth,
        bool& hit_limits
    ) const;

    Bubble detect_closed_bubble_from_source_(Vertex src, uint64_t bfs_limit);
    GfaBubble::BubbleBranchPairs_ build_bubble_branch_pairs_() const;

    std::vector<Vertex> collect_sources_for_homo_() const;
    std::vector<minimizerdna::Sketch> build_source_mm_library_(const std::vector<Vertex>& sources) const;
    std::vector<NodeGroupEntry> cluster_sources_by_mm_(const std::vector<Vertex>& sources, const std::vector<minimizerdna::Sketch>& node_sketches) const;
    std::vector<NodeGroupEntry> dedup_adjacent_source_groups_(std::vector<NodeGroupEntry> groups) const;
    std::vector<HomoTask_> build_homo_tasks_(std::vector<NodeGroupEntry> groups) const;
    void sort_and_dedup_homologous_paths_(const HomologousParam& same_params, const HomologousParam& diff_params);
    void filter_diff_source_context_();
    HomologousPath detect_homologous_paths_from_sources_(const std::vector<Vertex>& srcs, const HomologousParam& params, const GfaBubble::BubbleBranchPairs_& bubble_pairs) const;

private:
    const BubbleOpts params_;
    const GfaGraph&   graph_;
    const GfaPathWalker path_walker_;
    const uint32_t    DEPTH_MARGIN_ = 50;  // Margin added to BFS max sink depth to limit DFS path enumeration

    // minimizer settings for homologous-path containment and path clustering
    const minimizerdna::Options mm_opt_;

private:
    std::vector<Vertex> sources_, tips_;
    std::vector<Bubble> bubbles_;
    GfaBubble::BubbleBranchPairs_ bubble_branch_pairs_;
    std::vector<HomologousPath> homologous_paths_;
};


/* ================================================================================================================
 *                                         HOMOLOGOUS PATH ENUMERATION START
 * ================================================================================================================ */
class HomologousPathEnumerator {
public:
    using PathSketch = fastbloom::BloomSketch<minimizerdna::Sketch>;

    HomologousPathEnumerator(
        const GfaBubbleFinder& finder,
        const std::vector<Vertex>& srcs,
        const HomologousParam& params,
        const BubbleBranchPairs_& bubble_pairs
    );

    HomologousPath run();

private:
    static constexpr uint8_t PATH_DEAD   = 0;  // stop moving and don't participate in similarity checks
    static constexpr uint8_t PATH_ACTIVE = 1;  // movable
    static constexpr uint8_t PATH_FROZEN = 2;  // stop moving, but still participate in similarity checks

    bool share_one_bubble_group_(const std::vector<Vertex>& vs) const;
    bool prepare_starts_();
    bool initialize_states_();
    bool bootstrap_();

    bool path_at_end_(size_t i) const;
    bool extend_path_(size_t i, bool include_current);

    std::pair<double, double> pair_containments_(size_t i, size_t j) const;
    bool pair_eligible_(size_t i, size_t j) const;
    bool pair_supported_(size_t i, size_t j, const std::pair<double, double>& c) const;

    bool pair_can_still_change_(
        size_t i,
        size_t j,
        const std::vector<uint8_t>& still_supported,
        const std::vector<uint8_t>& need_move
    ) const;

    bool compute_pair_stats_(double& min_hi, double& max_hi);

    void collect_alive_active_(std::vector<size_t>& alive_idx, std::vector<size_t>& active_idx) const;

    bool plan_moves_(
        const std::vector<size_t>& alive_idx,
        std::vector<uint8_t>& need_move,
        std::vector<uint8_t>& still_supported
    );

    bool extend_needed_paths_(
        const std::vector<size_t>& active_idx,
        const std::vector<uint8_t>& need_move,
        std::vector<uint8_t>& can_move,
        std::vector<Vertex>& next_vtxs,
        std::vector<uint64_t>& next_bp,
        std::vector<std::unique_ptr<PathSketch>>& next_sketch,
        std::vector<std::unique_ptr<std::unordered_set<Vertex>>>& next_visited,
        std::vector<std::unique_ptr<std::unordered_set<NodeId>>>& next_visited_seg,
        std::vector<std::unique_ptr<std::vector<Vertex>>>& next_walks,
        std::vector<GfaPathWalker::Cursor>& next_cursors
    );

    bool evaluate_next_state_(
        const std::vector<size_t>& alive_idx,
        const std::vector<uint8_t>& can_move,
        const std::vector<std::unique_ptr<PathSketch>>& next_sketch,
        std::vector<uint8_t>& next_supported,
        double& next_min_hi,
        double& next_max_hi
    ) const;

    void commit_next_state_(
        const std::vector<size_t>& active_idx,
        const std::vector<uint8_t>& can_move,
        const std::vector<Vertex>& next_vtxs,
        const std::vector<uint64_t>& next_bp,
        std::vector<std::unique_ptr<PathSketch>>& next_sketch,
        std::vector<std::unique_ptr<std::unordered_set<Vertex>>>& next_visited,
        std::vector<std::unique_ptr<std::unordered_set<NodeId>>>& next_visited_seg,
        std::vector<std::unique_ptr<std::vector<Vertex>>>& next_walks,
        const std::vector<GfaPathWalker::Cursor>& next_cursors,
        double next_min_hi,
        double next_max_hi
    );

    void kill_unsupported_(
        const std::vector<size_t>& alive_idx,
        const std::vector<uint8_t>& supported
    );

    void update_path_intersections_();
    bool all_active_paths_intersected_() const;

    HomologousPath emit_result_();

private:
    uint32_t max_depth_;   // 10 x --max_depth
    uint64_t max_states_;  // 10 x --max_states

    const GfaBubbleFinder& finder_;
    const GfaGraph& graph_;
    HomologousPathEnumeratorLogger log_;

    const std::vector<Vertex>& srcs_;
    const HomologousParam& params_;
    const BubbleBranchPairs_& bubble_pairs_;

    HomologousPath out_;

    std::vector<Vertex> starts_;
    std::vector<Vertex> owners_;
    bool use_p_paths_{false};
    bool use_fixed_samples_{false};
    std::vector<GfaPathWalker::Cursor> path_cursors_;
    std::vector<uint32_t> required_samples_;

    std::vector<Vertex> cur_;
    std::vector<Vertex> ends_;
    std::vector<uint64_t> acc_bp_;
    std::vector<uint8_t> active_;
    std::vector<uint8_t> keep_;
    std::vector<uint8_t> reached_end_;
    std::vector<std::unordered_set<Vertex>> visited_;
    std::vector<std::unordered_set<NodeId>> visited_seg_;
    std::vector<std::vector<Vertex>> walks_;
    std::vector<PathSketch> sketches_;

    std::vector<size_t> intersection_scan_pos_;
    std::vector<uint8_t> paths_intersected_;
};
/* ================================================================================================================
 *                                          HOMOLOGOUS PATH ENUMERATION END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                         HOMOLOGOUS PATH DEDUPLICATION START
 * ================================================================================================================ */
class HomologousPathDeduplicator {
public:
    HomologousPathDeduplicator(
        const GfaGraph& graph,
        const HomologousParam& same_params,
        const HomologousParam& diff_params
    );

    void run(std::vector<HomologousPath>& paths) const;

private:
    struct Candidate {
        uint64_t size{0};
        Vertex tie_vertex{Vertex::none()};
        HomologousPath hp;
    };

    struct RunState {
        uint32_t last_pos{UINT32_MAX};
        uint32_t last_old_pos{UINT32_MAX};
        uint32_t cur_beg{0};
        uint32_t cur_len{0};
        uint32_t best_beg{0};
        uint32_t best_len{0};
    };

    struct CoveredRun {
        uint32_t group_id{UINT32_MAX};
        uint32_t path_id{UINT32_MAX};
        uint32_t beg{0};
        uint32_t len{0};

        uint32_t end() const { return beg + len; }
    };

    struct TrimPlan {
        uint32_t group_id{UINT32_MAX};
        std::vector<CoveredRun> runs;

        bool valid() const {
            return group_id != UINT32_MAX && !runs.empty();
        }
    };

    struct NodeHit {
        uint32_t group_id{UINT32_MAX};
        uint32_t path_id{UINT32_MAX};
        uint32_t pos{UINT32_MAX};
    };

private:
    uint64_t group_size_(const HomologousPath& hp) const;
    Vertex tie_vertex_(const HomologousPath& hp) const;
    uint64_t path_bp_(const std::vector<Vertex>& path) const;

    const HomologousParam& params_for_(Type type) const;

    static bool candidate_better_(const Candidate& a, const Candidate& b);

    std::vector<CoveredRun> covered_runs_for_path_(
        const std::vector<Vertex>& path,
        uint32_t path_id,
        const std::unordered_map<NodeId, std::vector<NodeHit>>& node_index
    ) const;

    bool find_trim_plan_(
        const HomologousPath& hp,
        const std::unordered_map<NodeId, std::vector<NodeHit>>& node_index,
        TrimPlan& plan
    ) const;

    bool build_trimmed_piece_(
        const HomologousPath& hp,
        const TrimPlan& plan,
        bool keep_prefix,
        HomologousPath& out
    ) const;

    bool append_trimmed_path_(
        const HomologousPath& old_hp,
        size_t i,
        const std::vector<Vertex>& path,
        HomologousPath& out
    ) const;

    bool passes_thresholds_(
        const HomologousPath& hp
    ) const;

    void index_group_(
        const HomologousPath& hp,
        uint32_t group_id,
        std::unordered_map<NodeId, std::vector<NodeHit>>& node_index
    ) const;

private:
    const GfaGraph& graph_;
    const HomologousParam& same_params_;
    const HomologousParam& diff_params_;
};
/* ================================================================================================================
 *                                          HOMOLOGOUS PATH DEDUPLICATION END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                         PATH CLUSTERING START
 * ================================================================================================================ */
class PathClusterer {
public:
    PathClusterer(const GfaGraph& graph, double path_sim, uint32_t kmer, uint32_t window);

    std::vector<uint32_t> cluster(const std::vector<std::vector<Vertex>>& paths, Type type) const;

private:
    const GfaGraph& graph_;
    const double path_sim_;
    const uint32_t kmer_;
    const uint32_t window_;
};
/* ================================================================================================================
 *                                         PATH CLUSTERING END
 * ================================================================================================================ */


/* ================================================================================================================
 *                                         BUBBLE WRITER START
 * ================================================================================================================ */
class ContigPathIndex;
class ReferencePathIndex;
struct ReferencePlace;

class BubbleWriter {
public:
    BubbleWriter(
        const GfaGraph& graph,
        const std::vector<Bubble>& bubbles,
        const std::vector<HomologousPath>& homologous_paths
    );

    void save_gfa(
        const std::string& output_file,
        uint32_t min_bubble_len,
        uint32_t min_bubble_nodes,
        bool write_seq = true,
        const std::string& command_line = ""
    ) const;

    std::vector<MosaicSite> save_vcf(
        const std::string& output_prefix,
        const std::vector<ReferencePath>& reference_paths,
        const BubbleOpts& params,
        const std::unordered_map<std::string, std::string>& child_parents
    ) const;

private:
    std::vector<VcfRecord> collect_vcf_records_(
        const ReferencePathIndex& reference_index,
        const ContigPathIndex& contig_paths,
        bool keep_nested
    ) const;
    void add_vcf_record_(
        const Bubble& bb,
        const std::string& chrom,
        const ReferencePlace& place,
        const ContigPathIndex& contig_paths,
        std::vector<VcfRecord>& vcf_records
    ) const;
    static std::unordered_set<NodeId> collect_inner_nodes_(const Bubble& bb);
    bool is_open_bubble_(const Bubble& bb) const;
    static void select_vcf_records_(std::vector<VcfRecord>& records);
    std::string node_variant_types_(NodeId sid) const;
    std::string collect_variant_types_(const std::unordered_set<NodeId>& segments) const;

    static std::string join_strings_(const std::vector<std::string>& values, std::string_view separator);
    std::string path_name_(const std::vector<Vertex>& path, NodeId skip_a = NodeId::none(), NodeId skip_b = NodeId::none()) const;
    static std::string overlap_string_(const std::vector<uint32_t>& overlaps);
    uint64_t path_span_(const std::vector<Vertex>& path, const std::vector<uint32_t>& overlaps) const;

    static bool first_base_all_same_(const std::string& ref, const std::vector<std::string>& alleles);
    static bool can_trim_prefix_(const std::string& ref, const std::vector<std::string>& alleles, size_t at);
    static bool can_trim_suffix_(const std::string& ref, const std::vector<std::string>& alleles);
    static std::string path_root_(const std::string& path_name);
    std::vector<std::string> sample_gt_tokens_(const std::vector<std::string>& path_gt_tokens, const std::vector<std::vector<uint32_t>>& path_sample_ids, const std::vector<std::vector<uint32_t>>& path_utgs, size_t sample_count, std::string& sample_uts) const;
    static bool same_vcf_allele_(const VcfRecord& a, const VcfRecord& b);
    static std::string vcf_info_text_(std::string_view value, bool replace_comma = true);
    static std::string vcf_record_string_(const VcfRecord& record, bool has_utg_blocks);
    static void normalize_vcf_record_(std::vector<VcfRecord>& records, size_t index);

    const GfaGraph& graph_;
    const std::vector<Bubble>& bubbles_;
    const std::vector<HomologousPath>& homologous_paths_;
};

std::vector<ReferencePath> collect_reference_paths(const GfaGraph& graph, const std::string& sample, uint8_t hap);
/* ================================================================================================================
 *                                         BUBBLE WRITER END
 * ================================================================================================================ */

} // namespace GfaBubble
