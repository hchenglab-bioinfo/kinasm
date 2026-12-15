#pragma once

#include "gfa_parser.hpp"
#include "gfa_bubble_types.hpp"
#include "gfa_origin.hpp"
#include "CommandOptions.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct ContigMove;

class GfaGapfill;
class GfaGapfillMisassembly;

// Contig name written by gapfill and msfix: h<hap><kind><6-digit number>l, e.g. h1gf000001l.
std::string numbered_contig_name(uint8_t hap, const char* kind, size_t number);

// A number written with digits decimals, e.g. 1.23 for (1.234, 2).
std::string format_decimal(double value, int digits);


/* =================================================================================================================
 *                                             GAP BOUNDARY START
 * ================================================================================================================= */
// Finds ordered shared-node anchors and caches local graph evidence.
class GfaGapfillBoundary {
public:
    struct PhaseSupport {
        uint64_t target_bp{0};   // Bubble bp examined on the target contig.
        uint64_t bridge_bp{0};   // Bubble bp examined on the bridge contig.
        uint64_t shared_bp{0};   // Bubble bp shared by both local paths.
        double similarity{-1.0}; // shared_bp / min(target_bp, bridge_bp); -1 if unavailable.
        uint32_t same_sites{0}, opposite_sites{0}; // --part_phase: phase sites where the bridge has the target's allele, or the other contig's
        uint64_t sites_bp{0};  // --part_phase: from the gap end to the farthest phase site counted
        uint32_t sites() const { return same_sites + opposite_sites; }
        double share() const { return sites() == 0 ? 0.0 : static_cast<double>(same_sites) / sites(); }  // the share that agrees with the bridge; 0 without sites
    };

    struct Boundary {
        uint32_t target_pos{0}; // Outermost ordered shared node in the target contig.
        uint32_t bridge_pos{0}; // Same oriented node in the spanning bridge.
        uint64_t target_cut_bp{0}; // Base coordinate where left/right contig is cut.
        uint64_t bridge_cut_bp{0}; // Base coordinate where bridge is cut on this side.
        PhaseSupport phase; // Phase support around this boundary.
    };

    explicit GfaGapfillBoundary(const GfaGapfill& gapfill) : gapfill_(gapfill) {}

    // Cache ordered anchors and all inexpensive evidence used by candidate selection.
    bool prepare(uint32_t left, uint32_t right, uint32_t bridge, Boundary& left_boundary, Boundary& right_boundary) const;
    // Test whether a bridge spans a target pair without running base alignment.
    bool spans(uint32_t left, uint32_t right, uint32_t bridge) const;
    // Inspect one known overlap boundary for debug output.
    Boundary inspect(uint32_t target, uint32_t target_pos, uint32_t bridge, uint32_t bridge_pos, bool before) const;
    // --part_phase: count the nearest --phase_sites phase sites from a gap end inward, where the bridge has the target's allele or the other one, the two samples each having both.
    void count_phase_sites(uint32_t target, uint32_t target_pos, uint32_t bridge, uint32_t stop_pos, const std::vector<uint32_t>& target_others, const std::vector<uint32_t>& bridge_others, bool before, PhaseSupport& phase) const;

private:
    const GfaGapfill& gapfill_;

    // Anchor discovery and graph-order validation.
    bool find_anchors_(uint32_t left, uint32_t right, uint32_t bridge, Boundary& left_boundary, Boundary& right_boundary) const;
    bool is_cycle_free_(uint32_t left, uint32_t right, uint32_t bridge, const Boundary& left_boundary, const Boundary& right_boundary) const;

    // Local phase evidence extending inward from the final graph boundary.
    std::pair<uint32_t, uint32_t> phase_region_(uint32_t fragment, uint32_t pos, bool before) const;
    PhaseSupport phase_similarity_(uint32_t target, uint32_t target_pos, uint32_t bridge, uint32_t bridge_pos, bool before) const;

};
/* =================================================================================================================
 *                                              GAP BOUNDARY END
 * ================================================================================================================= */


class GfaGapfill : public GfaGraph {
public:
    struct VcfOutput {
        std::string vcf, mosaic;                                     // the VCF file, and the stem of the mosaic graphs ("" without --mosaic_freq)
        std::vector<GfaBubble::ReferencePath> reference_paths;       // contigs that give its positions
        std::unordered_map<std::string, std::string> child_parents;  // trio runs: child haplotype -> its parent, for the denovo MT
    };

    struct MisassemblyContig {
        std::string name, sample, source, side;
        uint8_t hap{0};
        uint32_t source_component{UINT32_MAX};
    };

    explicit GfaGapfill(GapfillOpts options);
    ~GfaGapfill() = default;

    size_t gapfill(const std::vector<GfaBubble::Bubble>& bubbles);
    std::vector<MisassemblyContig> prepare_misassemblies();
    void prepare_haplotypes();
    void set_misassemblies(const std::vector<MisassemblyContig>& records, const std::unordered_set<std::string>& relocated);
    std::vector<VcfOutput> save_samples(const std::string& command_line);
    static void save_misassemblies(const std::string& file, const std::vector<MisassemblyContig>& records, const std::unordered_set<std::string>& relocated);
    static void load_misassemblies(const std::string& file, std::vector<MisassemblyContig>& records, std::unordered_set<std::string>& relocated);
    void print_summary(size_t selected) const;

    // ------ Output files ------
    // The files of one haplotype of a sample or the primary; a graph is <stem>.gfa.gz and <stem>.noseq.gfa.gz; "" = not written
    struct HapFiles { std::string graph, low_graph, vcf, mosaic; };
    // Every file the fill stage writes, named once: the reports, then (sample or primary, hap) -> its files
    struct OutputFiles { std::string tsv, relocations; std::map<std::pair<std::string, uint8_t>, HapFiles> haps; };
    static OutputFiles name_outputs(const GapfillOpts& opts);
    static std::vector<std::string> list_outputs(const GapfillOpts& opts);

protected:
    friend class GfaGapfillBoundary;
    friend class GfaGapfillMisassembly;

    /* Graph layout records used to order contigs without reference coordinates. */
    struct LayoutAnchor {
        NodeId segment;                 // graph node
        uint32_t length{0};
        uint64_t offset{0};             // position on contig
    };

    struct LayoutContig {
        uint32_t id{0}, component{0};  // fragment and component
        uint64_t bp{0};  // contig length
        int64_t start{0};  // layout position
        bool reverse{false};  // need reverse
        bool laid{false};  // laid on a backbone or by graph propagation
        bool guessed{false};  // laid after the others at a guessed place: no shared node ties it to them
        std::vector<LayoutAnchor> anchors;
    };

    // Normalized input P path with graph, phase and output state cached once.
    struct Fragment {
        size_t path_id{0};  // original P path id
        std::string sample;  // sample name
        uint32_t component{UINT32_MAX};  // graph component
        uint8_t hap{0};  // haplotype
        uint64_t length{0};  // path length
        int64_t layout_start{0};  // position after layout
        bool reverse{false};  // path was reversed
        bool eligible{true};  // long enough for gapfill
        bool redundant{false};  // covered by a selected gap
        bool guessed{false};  // laid after the others at a guessed place: no shared node ties it to them
        int32_t relocation{-1};  // relocation record id
        uint8_t trio_parent{0};  // trio parent of its sequence (1 father, 2 mother, 0 none), the only parent it is filled from
        uint32_t haploid_chr{0};  // a carrier's contig: its --haploid_ref record, 1-based (odd on hap1, even on hap2); 0 none
        uint32_t ref_chr{0};  // the --haploid_ref record most of it lies on, in any sample: a bridge of another record never fills it
        bool haploid_shared{false};  // most of it ties records of both haplotypes (e.g. PAR): placed by the copies around it
        std::vector<Vertex> vertices;  // oriented path nodes
        std::vector<std::pair<Vertex, uint32_t>> vertex_index;  // oriented vertex -> its index on the path, sorted
        std::vector<uint32_t> bubble_positions;  // bubble node positions
        std::vector<uint64_t> path_bp;  // cumulative bp along the layout (vertices order)
        std::vector<uint64_t> bubble_bp;  // cumulative bubble bp

        // A stretch along the layout as bp of the original contig (reads.map; through its P line: TB, CE), and a contig bp back (begin: it begins a stretch)
        ContigRange layout_to_contig_range(const GfaPath& path, uint64_t begin, uint64_t end) const { return reverse ? path_to_contig_range(path, length - end, length - begin) : path_to_contig_range(path, begin, end); }
        uint64_t contig_to_layout_bp(const GfaPath& path, uint64_t bp, bool begin) const { return reverse ? length - contig_to_path_bp(path, bp, !begin) : contig_to_path_bp(path, bp, begin); }
        // Where it ends after layout
        int64_t layout_end() const { return layout_start + static_cast<int64_t>(length); }

        // The index of an oriented vertex on the path; UINT32_MAX when the path does not walk it
        uint32_t index_of(Vertex vertex) const {
            const auto it = std::lower_bound(vertex_index.begin(), vertex_index.end(), std::make_pair(vertex, 0u));
            return it != vertex_index.end() && it->first == vertex ? it->second : UINT32_MAX;
        }
    };

    struct PathOverlap {
        uint64_t bp{0};  // Total overlapping base between two contig
        uint32_t nodes{0};  // Total overlapping nodes between two contig
        uint32_t a_begin{UINT32_MAX}, a_end{0};  // Overlapping node range on contig A
        uint32_t b_begin{UINT32_MAX}, b_end{0};  // Overlapping node range on contig B
    };
    using OverlapIndex = std::vector<std::unordered_map<uint32_t, PathOverlap>>;

    struct OverlapSupport {
        uint64_t shared_bp{0}; // shared node bp
        uint64_t overlap_bp{0}; // shorter covered region
        double similarity{0.0}; // shared_bp / overlap_bp
    };

    /* Candidate records keep all evidence from graph anchors through final selection. */
    using Boundary = GfaGapfillBoundary::Boundary;

    // Node-level sequence selected between the two Boundary anchors.
    struct FillPath {
        std::vector<Vertex> vertices;   // complete source-to-sink walk
        std::string sequence;           // walk sequence
        uint64_t length{0}, left_cut{0}, right_cut{0}; // full walk and copied interval
        bool copied{false};             // a plain copy of the bridge (trio or --part_phase), not a walk or an allele choice
        uint32_t taken_from{0};         // the contig the sequence comes from: the bridge, or the parent's contig a trio fill takes on one unitig
    };

    // The other haplotype's walks a fill avoids: its contigs >= --min_contig (cut to their kept ranges once it is filled) and its joins made before
    struct OtherWalks {
        struct Join {
            uint32_t left, left_first, right, right_last;  // the joined contigs and the ends of their kept ranges
            const std::vector<Vertex>* fill;               // the fill walk, from the left contig's source to the right one's sink
        };
        std::vector<std::array<uint32_t, 3>> pieces;  // fragment id, first and last vertex index kept
        std::vector<Join> joins;                      // each read as the left kept part, the fill and the right kept part
    };

    struct Candidate {
        // Why a candidate was kept or dropped.
        enum Status : uint8_t {
            PENDING,             // not selected yet
            KEPT,                // selected
            NO_PATH,             // no trio walk within --max_depth, --max_gap and --max_states
            LOW_PHASE,           // --part_phase: the bridges do not carry the haplotype of both contigs (--phase_prob, --phase_guides)
            USED_END,            // left/right end already used
            COORDINATE_CONFLICT, // overlaps an already selected connection
            CYCLE,               // would create a loop
            HAPLOID_CONFLICT     // would join contigs of two --haploid_ref chromosomes
        };

        uint32_t left{UINT32_MAX}, right{UINT32_MAX}, bridge{UINT32_MAX}; // left -> bridge -> right
        Boundary left_boundary, right_boundary;
        uint64_t left_shared{0}, right_shared{0}; // shared bp on both sides
        uint64_t target_distance{0}; // gap or overlap size
        bool target_overlaps{false};  // whether the target contigs overlap in the graph
        bool homolog_span{false};
        bool coassembled{false};  // bridged by a co-assembled contig, which is taken only where no sample bridges
        bool over_limits{false};  // cuts more than --max_discard or fills more than --max_gap: dropped after the --part_phase guides are counted
        std::shared_ptr<FillPath> fill; // final node-level gap sequence
        double phase_score{0.5}; // haplotype support
        double phase_prob{1.0}; // --part_phase: the share of phase sites agreeing with the bridge at the weaker end; 1 where not counted (other samples, a --haploid_ref chromosome)
        Status status{PENDING}; // selection result
    };

    // Candidate search result produced independently for one sample/thread.
    struct CandidateBatch {
        std::vector<Candidate> candidates; // gap candidates of one sample
        uint64_t tested{0}; // pairs tested
        uint64_t low_support{0}; // not enough shared bp
        uint64_t wrong_group{0}; // wrong sample/component/layout
        uint64_t anchor_failed{0}; // boundary prepare failed
    };

    /* Records retained for final gap and relocation reports. */
    struct GapRecord {
        std::string sample, contig, left, right, bridge;
        uint8_t hap{0};
        uint32_t component{UINT32_MAX};
        uint64_t gap_beg{0}, gap_end{0};
        double phase_left{0.0}, phase_right{0.0};
        double phase_score{0.5};
        std::string phase_prob_text;  // the tsv phase_prob column: format_phase_prob_
        bool scaffold{false};  // N's of a scaffold join, not a fill
    };

    struct RelocationRecord {
        std::string sample, source, side, status, relocated_contig, target_component_path;
        uint8_t hap{0};
        uint32_t source_component{UINT32_MAX}, target_component{UINT32_MAX};
        bool used_for_gap{false};
    };

    // Final sample contig assembled from target fragments and node walks.
    struct Chain {
        // One sequence piece copied from a target fragment or node walk.
        struct Part {
            uint32_t fragment{UINT32_MAX}; // source fragment; UINT32_MAX for a node walk or scaffold N's
            uint32_t gap{UINT32_MAX}; // gap record for a node-walk or N piece
            uint64_t begin{0}, end{0}; // bp range on the fragment or walk; N's: 0 to their number
            bool filled{false}; // copied from a node walk or a phased bridge
        };
        std::string sample; // sample name
        uint8_t hap{0}; // assigned haplotype
        uint32_t component{UINT32_MAX}; // graph component
        std::vector<Vertex> vertices; // assembled graph path
        std::vector<uint32_t> source_fragments; // fragments used by this chain
        std::vector<Part> parts; // bp pieces used for output
        std::vector<Candidate> gaps; // gap connections in this chain
        std::vector<uint64_t> phase_block_ends; // the primary's phase blocks (--utg_votes): chain bp where each ends, after the anchor node that follows its last site or where scaffold N's start
    };
    using ChainRefs = std::array<std::vector<const Chain*>, 2>;
    struct PrimarySelection {
        ChainRefs primary;
        ChainRefs low_quality;
        std::deque<Chain> rebuilt_chains;  // primary chains rebuilt with their phase blocks, in place of the sample's
    };
    enum class OutputRole : uint8_t { SAMPLE, PRIMARY, LOW_QUALITY };  // one haplotype of a sample, of the primary, or of the primary's lowQ chains

    /* Configuration followed by pipeline state in production order. */
    GapfillOpts params_;
    struct Mm2Options {
        uint16_t k{25}, w{30};
        uint16_t best_n{5};
        int zdrop{5000};
        float min_freq{2e-4f};
        int32_t max_occ{100};
        double min_match{0.9};
        double min_ali_ratio{0.05};
        uint8_t min_mapq{30};
        std::string preset{"asm5"};
    } mm2_;
    static constexpr uint64_t CHUNK_BP = 20'000'000;  // the longest piece of a contig mapped at once

    std::vector<uint8_t> bubble_nodes_;
    std::unordered_set<std::string> children_;  // the -i children, trio-binned
    std::unordered_set<std::string> part_phase_;  // samples phased within each contig (--part_phase): Hi-C or Pore-C, and co-assemblies phased the same way
    std::vector<uint8_t> source_parents_;  // source id -> trio parent of the haplotype: 1 father, 2 mother, 0 none
    std::unordered_map<std::string, uint32_t> source_ids_;  // source_ids_["HG002.hap1"] = 0; source_ids_["HG002.hap2"] = 1;
    std::unordered_set<uint32_t> source_scope_;  // trio walks: the haplotypes of samples, not of co-assemblies
    std::unordered_map<uint64_t, std::vector<uint32_t>> link_sources_;  // trio walks: link_key -> the haplotypes of samples walking it either way
    std::vector<Fragment> fragments_;
    std::unordered_map<std::string, std::string> moved_names_;  // contig moved onto the other haplotype -> its new name
    std::unordered_set<uint32_t> haploid_components_;  // components where a haploid chromosome was moved onto one haplotype
    std::vector<std::pair<uint32_t, uint32_t>> path_haploid_chrs_;  // P line -> haploid_chr and ref_chr of its contig, from prepare_haplotypes() for gapfill()
    std::vector<std::vector<Vertex>> duplicate_walks_;  // the copies the haploid duplicate removal gave up, along the layout
    std::unordered_map<uint32_t, uint64_t> backbone_bp_;  // component -> backbone path length
    std::map<std::string, std::array<std::vector<Chain>, 2>> sample_chains_;  // sample -> haplotype -> chains
    std::vector<GapRecord> records_;
    std::vector<RelocationRecord> relocations_;
    std::unordered_map<std::string, uint32_t> misassembly_index_;

    // ================================================= Clear state =================================================
    void clear_state_();
    void check_sample_names_(const std::set<std::pair<std::string, uint8_t>>& haplotypes) const;

    // ================================================= Contig preparation and graph layout =================================================
    void index_bubble_nodes_(const std::vector<GfaBubble::Bubble>& bubbles);
    void build_fragments_();
    void build_graph_order_();
    void label_haploid_contigs_();
    void move_misplaced_contigs_();
    void move_contig_(Fragment& fragment, uint8_t to);
    void retag_moved_contigs_(size_t first, size_t last, const std::vector<size_t>& moved);
    int64_t locate_short_contig_(const Fragment& contig) const;
    void remove_duplicate_copies_(size_t first, size_t last, bool carrier, std::vector<ContigMove>& moves);
    void index_link_sources_();
    void assign_trio_parents_();
    void rebuild_fragment_index_(Fragment& fragment) const;
    size_t lay_contigs_on_backbones_(std::vector<LayoutContig>& contigs);
    static void lay_contigs_by_shared_nodes_(std::vector<LayoutContig>& contigs);

    // ================================================= Shared-node candidate evidence =================================================
    std::vector<Candidate> build_candidates_() const;
    CandidateBatch build_sample_candidates_(const std::vector<uint32_t>& sample_fragments, const OverlapIndex& overlaps) const;
    size_t count_phase_guides_(uint32_t left, uint32_t right, std::vector<Candidate>& candidates, const OverlapIndex& overlaps, const GfaGapfillBoundary& boundary) const;
    bool ordered_pair_(const Fragment& left, const Fragment& right, bool any_gap) const;
    bool skips_backbone_(uint32_t left, uint32_t right, const std::vector<uint32_t>& joinable) const;
    OverlapSupport overlap_support_(const Fragment& a, const Fragment& b, const PathOverlap& overlap) const;
    bool homolog_spans_(uint32_t left, uint32_t right, const OverlapIndex& overlaps) const;
    static double raw_phase_score_(const Candidate& candidate);
    static std::string format_phase_prob_(const Candidate& candidate);

    // ================================================= Candidate selection =================================================
    std::vector<Candidate> select_fills_(std::vector<Candidate>& candidates);
    std::vector<size_t> select_candidates_(std::vector<Candidate>& candidates);
    static bool candidate_better_(const Candidate& a, const Candidate& b);
    static bool connection_better_(const Candidate& a, const Candidate& b);

    // ================================================= Node-level gap filling =================================================
    size_t build_fills_(std::vector<Candidate>& candidates, std::vector<size_t>& selected) const;
    size_t build_sample_fills_(std::vector<Candidate>& candidates, const std::vector<size_t>& selected, size_t begin, size_t end, const std::vector<uint32_t>& sample_fragments) const;
    std::shared_ptr<FillPath> build_fill_path_(const Candidate& candidate, std::vector<Vertex> vertices, bool copied, uint32_t taken_from) const;
    std::vector<Vertex> walk_trio_fill_(const Candidate& candidate, uint32_t& taken_from) const;
    std::vector<Vertex> choose_fill_alleles_(const Candidate& candidate, const OtherWalks& other_walks) const;

    // ================================================= Misassembly detection and relocation =================================================
    void mark_used_relocations_(const std::vector<Candidate>& selected);
    bool holds_unmapped_misassembly_(const Chain& chain) const;

    // ================================================= Assign haplotypes =================================================
    void move_part_phase_contigs_(const std::vector<Candidate>& selected);
    void build_sample_chains_(const std::vector<Candidate>& selected);
    Chain build_chain_(uint32_t start, const std::vector<int32_t>& incoming, const std::vector<int32_t>& outgoing, const std::vector<Candidate>& selected) const;

    // ================================================= Deduplication =================================================
    void mark_redundant_fragments_(const std::vector<Candidate>& selected);
    double mm2_similarity_(const std::string& reference, const std::string& query) const;

    // ================================================= Select the primary chains =================================================
    PrimarySelection select_primary_chains_() const;
    ChainRefs place_small_primary_chains_(std::map<uint32_t, ChainRefs>& components, const std::unordered_map<const Chain*, uint64_t>& chain_lengths, const std::unordered_set<uint32_t>& haploid_chr_components) const;

    // ================================================= Join the primary's phase blocks =================================================
    // A hap1 and a hap2 chain of the primary and their anchors: nodes the sample walks twice in the component, once on each chain, in one direction and order
    struct PhasePair {
        std::array<const Chain*, 2> chains;
        std::vector<std::array<uint32_t, 2>> anchors;  // vertex index of each anchor on hap1 and hap2
        std::vector<std::array<uint64_t, 2>> ends;     // chain bp at the end of each anchor node on hap1 and hap2
        std::array<uint64_t, 2> lengths;

        // The vertices of a haplotype's chain between anchors k and k + 1
        std::span<const Vertex> side(uint8_t hap, uint32_t k) const {
            const std::vector<Vertex>& walk = chains[hap]->vertices;
            return {walk.data() + anchors[k][hap] + 1, walk.data() + anchors[k + 1][hap]};
        }
    };
    struct PhaseSite;
    struct PhaseSites;
    struct PhaseSwap;
    void join_primary_phase_blocks_(std::map<uint32_t, ChainRefs>& components, std::unordered_map<const Chain*, uint64_t>& chain_lengths, const std::unordered_set<uint32_t>& haploid_chr_components, std::deque<Chain>& rebuilt_chains) const;
    std::vector<PhasePair> pair_chains_(const ChainRefs& chains, const std::unordered_map<NodeId, uint32_t>& occurrences) const;
    bool span_locus_(const std::vector<PhasePair>& pairs, const Chain* holder, uint8_t holder_hap, uint64_t begin, uint64_t end) const;
    PhaseSites find_phase_sites_(const ChainRefs& chains, const std::vector<const Chain*>& all_chains) const;
    std::vector<std::array<uint32_t, 2>> count_utg_votes_(const std::vector<uint32_t>& voters, const PhaseSites& phase_sites) const;
    void choose_swap_points_(const std::vector<std::array<uint32_t, 2>>& votes, PhaseSites& phase_sites) const;
    PhaseSwap swap_phase_stretches_(const PhaseSites& phase_sites) const;
    uint32_t find_fragment_utg_(uint32_t fragment_id, uint64_t begin, uint64_t end) const;
    std::string format_chain_bp_(const Chain& chain, uint64_t bp) const;

    // ================================================= Sequence, chain, and output helpers =================================================
    void write_html_(const std::vector<Candidate>& candidates) const;
    void save_haplotype_(uint8_t hap, const std::vector<const Chain*>& chains, const std::string& stem, const std::string& command_line, OutputRole role, std::vector<GfaBubble::ReferencePath>* reference_paths = nullptr);
    std::vector<const Chain*> join_scaffold_chains_(const std::vector<const Chain*>& chains, std::deque<Chain>& scaffolds) const;

    // ================================================= Sequence helpers =================================================
    std::string fragment_sequence_(const Fragment& fragment, uint32_t begin, uint32_t end) const;
    std::string fragment_subsequence_(const Fragment& fragment, uint64_t begin, uint64_t end) const;
    uint64_t chain_length_(const Chain& chain) const;
    uint32_t chain_haploid_chr_(const Chain& chain) const;
    static uint64_t ng50_(std::vector<uint64_t> lengths, uint64_t component_bp);
};


/* =================================================================================================================
 *                                         TERMINAL MISASSEMBLY START
 * ================================================================================================================= */
// Finds low-support contig ends and confirms them against one other graph component.
class GfaGapfillMisassembly {
public:
    explicit GfaGapfillMisassembly(GfaGapfill& graph) : graph_(graph) {}

    std::vector<GfaGapfill::MisassemblyContig> run();

private:
    struct Terminal {
        uint32_t fragment{UINT32_MAX}, begin{0}, end{0}; // Normalized P-path range [begin, end).
        uint32_t target_component{UINT32_MAX};
        uint64_t length{0};
        double coverage{0.0};
        bool left{false}, confirmed{false}, whole{false};
        std::string sequence;
    };

    struct Alignment {
        uint32_t terminal{0}, component{0}, begin{0}, end{0};
    };

    GfaGapfill& graph_;
    std::unordered_map<uint32_t, std::vector<uint32_t>> component_haps_;
    std::vector<Terminal> terminals_;
    std::vector<uint32_t> fully_low_support_;

    uint32_t source_id_(const GfaGapfill::Fragment& fragment) const;
    uint32_t compute_min_haps_(uint32_t component) const;
    uint32_t node_support_(const GfaGapfill::Fragment& fragment, NodeId segment) const;
    void index_haplotypes_();
    void find_terminals_();
    std::vector<uint32_t> select_references_() const;
    void confirm_terminals_(const std::vector<uint32_t>& references);
    std::vector<GfaGapfill::MisassemblyContig> split_confirmed_();
};
/* =================================================================================================================
 *                                          TERMINAL MISASSEMBLY END
 * ================================================================================================================= */
