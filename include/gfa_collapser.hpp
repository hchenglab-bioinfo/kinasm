#pragma once
#include <vector>
#include <string>
#include <cstdint>
#include <unordered_set>
#include <utility>

#include "gfa_parser.hpp"
#include "logger.hpp"
#include "CIGAR.hpp"
#include "gfa_augment.hpp"
#include "gfa_bubble.hpp"
#include "path_pair_split.hpp"
#include "seg_replace.hpp"
#include "progress_tracker.hpp"
#include "options.hpp"


class GfaPathCycleGuard;

class GfaCollapser : public GfaAugmenter {

public:
    explicit GfaCollapser(CollapseOpts params)
        : GfaAugmenter(params),
          collapser_params_(std::move(params)),
          mm_opt_{
              /*k=*/collapser_params_.homo_k,
              /*w=*/collapser_params_.homo_w,
              /*seek_reverse=*/false,
              /*seed=*/0x8a5cd789635d2dffULL
          }
    {}

    /**
     * @brief Merge linear chains in a de-overlap graph.
     * 
     *  Example:
     *
     *   Before: X -> A -> B -> C -> D -> Y
     *    After: X -> (A-B-C-D) -> Y
     *
     * Overlap graphs are not supported. If any active arc has positive overlap, this step is skipped.
    */
    void merge_linear_chains();

    void normalize_homopolymer_bubbles(
        const std::vector<GfaBubble::Bubble>& bubbles,
        uint32_t max_path_len
    );

    void disable_repeat_mask() {
        collapser_params_.repeat_mask_min_len = 0;
        collapser_params_.repeat_mask_max_period = 0;
        collapser_params_.repeat_mask_max_mismatch = 0;
    }

    /**
     * @brief Collapse homologous sequences within bubbles/paths into a single node.
     * @date 2026-04-03
     * @version 0.1.3
     * 
     * @param bubbles          list of bubbles detected in the graph
     * @param homologous_paths list of homologous paths detected in the graph
     * @param prefix           prefix for output files
     */
    void collapse_homologous_seq(
        const std::vector<GfaBubble::Bubble>& bubbles, 
        const std::vector<GfaBubble::HomologousPath>& homologous_paths, 
        const std::string& prefix
    );

protected:

    CollapseOpts collapser_params_;
    const minimizerdna::Options mm_opt_;     // minimizer settings for the containment of two homologous paths (--min_cov)

    static uint32_t aligned_length_(
        uint32_t beg_a, uint32_t end_a,
        uint32_t beg_b, uint32_t end_b
    ) noexcept;

    bool keep_homologous_alignment_(
        uint32_t aligned_len,
        uint64_t ref_len,
        uint64_t qry_len
    ) const noexcept;

    void filter_short_homologous_alignments_(
        std::vector<BubbleAlignment>& alignments,
        uint64_t ref_len,
        uint64_t qry_len
    ) const;

private:
    friend class GfaPathCycleGuard;

    /* -------------------------------------------- merge_linear_chains -------------------------------------------- */
    /**
     * @brief Extend from a starting vertex to build a linear chain (unitig).
     *
     *   - each internal node has indegree = 1 and outdegree = 1
     *   - extension stops when branching or dead-end is encountered, or where a P line ends
     *
     * @param start          starting vertex ID
     * @param path_end       1 at each vertex where a P line ends: its last step, and its first step flipped
     * @param chain          output vector of vertex IDs forming the chain
     * @param edge_idx_seq   output indices of arcs used in the chain
     *
     * @return true if a valid chain (length >= 2) is found, false otherwise
     */
    bool try_build_chain_(
        Vertex start,
        const std::vector<uint8_t>& path_end,
        std::vector<Vertex>& chain,
        std::vector<size_t>& edge_idx_seq
    );

    /* -------------------------------------------- collapse bubbles -------------------------------------------- */
    std::vector<BubbleAlignment> align_subpaths_(
        const std::vector<Vertex>& subA,
        const std::vector<Vertex>& subB,
        const path_pair_split::Span& spanA,
        const path_pair_split::Span& spanB
    );

    std::vector<BubbleAlignment> align_paths_(
        const std::vector<std::vector<Vertex>>& paths,
        const std::vector<uint32_t>& clusters,
        GfaBubble::Type path_type,
        const bool skip_same_start,
        path_pair_split::ComparedIndex& compared,
        uint32_t idx = UINT32_MAX
    );

    struct AlignmentCandidate_ {
        bool homologous{false};
        size_t source_index{0};
        GfaBubble::Type type{GfaBubble::Type::Normal};
        bool skip_same_start{false};
        uint32_t idx{UINT32_MAX};
        uint64_t priority{0};
        std::vector<NodeId> conflict_nodes;
    };

    std::vector<AlignmentCandidate_> build_alignment_candidates_(
        const std::vector<GfaBubble::Bubble>& bubbles,
        const std::vector<GfaBubble::HomologousPath>& homologous_paths
    ) const;

    std::vector<std::vector<size_t>> group_alignment_candidates_(
        const std::vector<AlignmentCandidate_>& candidates
    ) const;

    std::vector<BubbleAlignment> align_candidate_group_(
        const std::vector<size_t>& group,
        const std::vector<AlignmentCandidate_>& candidates,
        const std::vector<GfaBubble::Bubble>& bubbles,
        const std::vector<GfaBubble::HomologousPath>& homologous_paths
    );

    void reset_collapse_cuts_();

    // Align the paths of bubbles and homologous path sets to find the regions to cut
    void homologous_align_(
        const std::vector<GfaBubble::Bubble>& bubbles, 
        const std::vector<GfaBubble::HomologousPath>& homologous_paths
    );
};

/* ================================================================================================================
 *                                         PATH CYCLE GUARD START
 * ================================================================================================================ */
class GfaPathCycleGuard {
public:
    explicit GfaPathCycleGuard(GfaCollapser& graph);

    size_t filter_path_rules(SegReplace::Expander& expander) const;
    size_t filter_rules(const std::vector<GfaPath>& paths, SegReplace::Expander& expander) const;

private:
    struct ExpandedStep {
        SegReplace::Seg interval{0};
        SegReplace::Seg owner{0};
        bool replaced{false};
    };

    struct PathScan {
        std::vector<ExpandedStep> steps;
        std::vector<SegReplace::Seg> bad_rules;
    };

    struct CycleIndex {
        std::vector<uint32_t> component;
        std::vector<uint8_t> cyclic;
    };

    GfaCollapser& graph_;

    size_t filter_(const std::vector<const GfaPath*>& paths, SegReplace::Expander& expander) const;
    std::unordered_set<SegReplace::Seg, SegReplace::U128Hash, SegReplace::U128Eq> find_bad_rules_(const std::vector<const GfaPath*>& paths, const SegReplace::Expander& expander) const;
    PathScan scan_path_(const GfaPath& path, const SegReplace::Expander& expander) const;
    static CycleIndex find_cycles_(uint32_t node_count, const std::vector<uint64_t>& edges);
};
/* ================================================================================================================
 *                                          PATH CYCLE GUARD END
 * ================================================================================================================ */
