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
// Collapses the co-assemblies of the msreads loci in as gapfill bridges, and replaces the low-confidence stretches by complete
// haplotypes or co-assemblies
class GfaMsFix : public GfaCtgCollapser {
public:
    GfaMsFix(CollapseOpts collapse, MsFixOpts options);

    void run(const std::string& command_line);

private:
    class Layout;  // contig layout of the graph, haploid chromosomes moved onto one haplotype

    // One haplotype of a locus on its contigs along the layout
    struct Haplotype {
        std::string sample, type;  // type: gap, lowconf, gap,lowconf or normal (msreads)
        uint8_t hap{0};  // 1 or 2
        std::vector<std::string> contigs;  // the first holds the left anchor, the last the right one (or the ends on an open side); none when they do not
        std::vector<bool> reverse;  // the contig runs against the layout
        uint64_t left_bp{0}, right_bp{0};  // the first base of the left anchor on the first contig, the last of the right one on the last (layout); 0 and UINT64_MAX on an open side
        uint64_t begin_bp{0}, end_bp{0};  // the locus on the first and the last contig
    };

    struct Locus {
        uint32_t id{0}, component{0};
        int64_t begin{0}, end{0};  // layout interval
        uint32_t left{UINT32_MAX}, right{UINT32_MAX};  // anchor vertices before the collapse, UINT32_MAX on an open side
        std::vector<Haplotype> haps;  // msreads rows: the haplotypes of a sample are consecutive, hap1 first
        std::vector<std::string> complete;  // samples whose haplotypes (one on a haploid chromosome) cross it whole (msreads)
        std::vector<std::string> coassembled;  // P lines of its co-assembled contigs
    };

    // A low-confidence stretch and the walk replacing it.
    struct Replacement {
        const Locus* locus{nullptr};
        const Haplotype* hap{nullptr};
        std::string status;  // replaced, unchanged, or why not: no_anchor, no_span, overlap, loop
        std::string source;  // the contig replacing it: a haplotype of a complete sample, or a co-assembled contig
        std::vector<uint32_t> walk;  // from the shared node before the stretch to the one after it, or to the end of the source on an open side
        size_t from{0}, to{0};  // the positions it replaces in the layout walk of the contig, both included
        uint64_t old_bp{0}, new_bp{0};  // bp between the shared nodes (to the end on an open side) before and after
    };

    // A P line along the layout.
    struct LayoutWalk {
        std::vector<uint32_t> vertices;
        std::vector<uint64_t> bp;  // bp before each vertex; the last entry is the length
    };

    MsFixOpts options_;
    std::vector<Locus> loci_;
    Windows windows_;  // co-assembled contig -> its window to be aligned, and where the layout before any edit puts each contig
    std::unordered_set<std::string> placed_;  // co-assembled contigs the collapse placed into a component
    std::unordered_map<std::string, size_t> path_of_;  // P line name -> index in paths_
    std::unordered_map<std::string, LayoutWalk> layout_walks_;  // P line name -> its walk along the layout
    std::vector<std::vector<uint32_t>> duplicate_walks_;  // the copies the haploid duplicate removal gave up, removed with the replaced stretches

    void load_loci_();  // read -a and -l
    void add_coassembly_(Locus& locus, const std::vector<std::string>& gfas);
    void place_coassemblies_();
    void replace_lowconf_(const Locus& locus, std::vector<Replacement>& replacements);
    std::vector<std::vector<uint32_t>> apply_replacements_(std::vector<Replacement>& replacements);
    void remove_unused_(const std::vector<std::vector<uint32_t>>& vacated);
    void save_report_(const std::vector<Replacement>& replacements) const;
    std::pair<size_t, size_t> anchor_span_(const Haplotype& hap, size_t c);
    const LayoutWalk& layout_walk_(const std::string& contig, bool reverse);
};
/* =================================================================================================================
 *                                                MSFIX END
 * ================================================================================================================= */
