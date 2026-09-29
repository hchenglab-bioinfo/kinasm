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
// Collapses the co-assemblies of the msreads loci in as gapfill bridges, and replaces low-confidence stretches with them
class GfaMsFix : public GfaCtgCollapser {
public:
    GfaMsFix(CollapseOpts collapse, MsFixOpts options);

    void run(const std::string& command_line);

private:
    class Layout;  // contig layout of the graph before any edit

    // One haplotype of a locus on its contigs along the layout
    struct Haplotype {
        std::string sample, type;  // type: gap, lowconf, gap,lowconf or normal (msreads)
        uint8_t hap{0};
        std::vector<std::string> contigs;  // the first holds the left anchor, the last the right one; none when they do not
        std::vector<bool> reverse;  // the contig runs against the layout
        uint64_t left_bp{0}, right_bp{0};  // the first base of the left anchor on the first contig, the last of the right one on the last
        uint64_t begin_bp{0}, end_bp{0};  // the locus on the first and the last contig
    };

    struct Locus {
        uint32_t id{0}, component{0};
        int64_t begin{0}, end{0};  // layout interval
        uint32_t left{UINT32_MAX}, right{UINT32_MAX};  // anchor vertices before the collapse, UINT32_MAX on an open side
        std::vector<Haplotype> haps;  // msreads rows: the two haplotypes of a sample are consecutive, hap1 first
        std::vector<std::string> coassembled;  // P lines of its co-assembled contigs
    };

    // A low-confidence stretch and the co-assembled walk replacing it.
    struct Replacement {
        const Locus* locus{nullptr};
        const Haplotype* hap{nullptr};
        std::string status;  // replaced, unchanged, or why not: no_anchor, no_coasm, overlap, loop
        std::string coasm;  // the co-assembled contig replacing it
        std::vector<uint32_t> walk;  // from the shared node before the stretch to the one after it
        size_t from{0}, to{0};  // those nodes, as positions in the layout walk of the contig
        uint64_t old_bp{0}, new_bp{0};  // bp between them before and after
    };

    // A P line along the layout.
    struct Walk {
        std::vector<uint32_t> vertices;
        std::vector<uint64_t> bp;  // bp before each vertex; the last entry is the length
    };

    MsFixOpts options_;
    std::vector<Locus> loci_;
    std::unordered_set<std::string> placed_;  // co-assembled contigs the collapse placed into a component
    std::unordered_map<std::string, size_t> path_of_;  // P line name -> index in paths_
    std::unordered_map<std::string, Walk> walks_;  // P line name -> its walk along the layout

    void load_loci_();
    void add_coassembly_(Locus& locus, const std::vector<std::string>& gfas);
    void collapse_coassemblies_();
    void replace_lowconf_(const Locus& locus, std::vector<Replacement>& replacements);
    std::vector<std::vector<uint32_t>> apply_replacements_(std::vector<Replacement>& replacements);
    void remove_unused_(const std::vector<std::vector<uint32_t>>& left);
    void save_report_(const std::vector<Replacement>& replacements) const;
    std::pair<size_t, size_t> locus_span_(const Haplotype& hap, size_t c);
    const Walk& layout_walk_(const std::string& contig, bool reverse);
};
/* =================================================================================================================
 *                                                MSFIX END
 * ================================================================================================================= */
