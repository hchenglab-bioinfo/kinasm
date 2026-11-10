#pragma once

#include "gfa_ctg_collapser.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>


/* =================================================================================================================
 *                                               MSFIX START
 * ================================================================================================================= */
// Collapses the co-assemblies of the msreads regions in as gapfill bridges, and replaces the low-confidence stretches by complete
// haplotypes or co-assemblies
class GfaMsFix : public GfaCtgCollapser {
public:
    GfaMsFix(CollapseOpts collapse, MsFixOpts options);

    void run(const std::string& command_line);

private:
    class Layout;  // contig layout of the graph, misplaced contigs moved onto their haplotype

    // One row of a region: a haplotype on its contigs along the layout, a low-confidence one once per stretch
    struct Row {
        std::string sample, type;  // type: gap, lowconf, gap,lowconf or normal (msreads)
        std::string left, right;  // the msreads table columns: "contig:bp+" where the row begins and ends
        uint8_t hap{0};  // 1 or 2
        std::vector<std::string> contigs;  // the first holds the left anchor, the last the right one (or the ends on an open side); none when they do not
        std::vector<bool> reverse;  // the contig runs against the layout
        uint64_t left_anchor_path_bp{0}, right_anchor_path_bp{0};  // path bp of the first base of the left anchor on the first contig, of the last base of the right one on the last; 0 and UINT64_MAX on an open side
        uint64_t begin_path_bp{0}, end_path_bp{0};  // path bp where the row begins on its first contig and ends on its last: the stretch itself on a low-confidence row
    };

    struct Region {
        uint32_t id{0}, component{0};
        int64_t layout_begin{0}, layout_end{0};  // the region on the layout
        Vertex left_anchor{Vertex::none()}, right_anchor{Vertex::none()};  // the anchor vertices of the table, before the collapse; none on an open side
        std::vector<Row> rows;  // msreads rows: those of a sample are consecutive, hap1 first
        std::vector<std::string> complete;  // samples whose haplotypes (one on a haploid chromosome) cross it whole (msreads)
        bool haploid{false};  // on a haploid chromosome: one haplotype of a sample or of the co-assembly is enough
        std::vector<std::string> coassembled;  // P lines of its co-assembled contigs
    };

    // A low-confidence stretch and the walk replacing it.
    struct Replacement {
        const Region* region{nullptr};
        const Row* row{nullptr};
        std::string status;  // replaced, unchanged, or why not: gap (a gap lies there too, left to gapfill), no_anchor, no_span, genotype (the genotype rule allows no donor), overlap, loop (planned: they would overlap, or make the contig walk a node twice)
        std::string source;  // the contig replacing it: a haplotype of a complete sample, or a co-assembled contig
        std::vector<Vertex> walk;  // from the shared node before the stretch to the one after it, or to the end of the source on an open side
        size_t from{0}, to{0};  // indices of the first and last vertex it replaces in the layout walk of the contig
        uint64_t old_bp{0}, new_bp{0};  // bp between the shared nodes (to the end on an open side) before and after
    };

    using Window = std::unordered_map<Vertex, uint64_t>;  // oriented vertex -> its bp in a stretch around the anchors

    // A haplotype that can fill a stretch: a complete haplotype of the region, or a co-assembled contig
    struct Source {
        const std::string* contig;
        bool against;  // it runs against the layout
        std::pair<size_t, size_t> span;  // the vertices it shares nodes with: a complete haplotype from anchor to anchor
        const Row* row;  // a complete haplotype: its row
    };

    // A P line along the layout.
    struct LayoutWalk {
        std::vector<Vertex> vertices;
        std::vector<uint64_t> path_bp;  // bp before each vertex; the last entry is the length
    };

    MsFixOpts options_;
    std::vector<Region> regions_;
    std::unordered_set<std::string> kept_;  // co-assembled contigs kept: placed into their region and crossing it, where both co-assembled haplotypes do
    std::unordered_map<std::string, size_t> path_of_;  // P line name -> index in paths_
    std::unordered_map<std::string, LayoutWalk> layout_walks_;  // P line name -> its walk along the layout
    std::vector<std::vector<Vertex>> duplicate_walks_;  // the copies the haploid duplicate removal gave up, removed with the replaced stretches

    void load_regions_();  // read -a and -r
    void add_coassembly_(Region& region, const std::vector<std::string>& gfas);
    void place_coassemblies_();
    using NodeIndexes = std::unordered_map<std::string, std::unordered_map<NodeId, size_t>>;  // P line -> node -> its index on the P line
    Replacement find_walk_(const Region& region, const Row& row, const Source& source, NodeIndexes& index_on_sources);
    std::vector<Vertex> patch_walk_(const std::string& contig, bool against, std::vector<Replacement*>& list);
    void plan_replacements_(const Region& region, std::vector<Replacement>& replacements);
    std::vector<std::vector<Vertex>> apply_replacements_(std::vector<Replacement>& replacements);
    void remove_unused_(const std::vector<std::vector<Vertex>>& vacated);
    void save_report_(const std::vector<Replacement>& replacements) const;
    std::pair<size_t, size_t> anchor_span_(const Row& row, size_t c);
    const LayoutWalk& layout_walk_(const std::string& contig, bool reverse);
};
/* =================================================================================================================
 *                                                MSFIX END
 * ================================================================================================================= */
