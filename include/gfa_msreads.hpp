#pragma once

#include "gfa_gapfill.hpp"
#include "coordmap.hpp"
#include "save.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>


/* =================================================================================================================
 *                                           MISASSEMBLY READS START
 * ================================================================================================================= */
// Extracts, for every sample, the reads of low-confidence loci of the final collapsed graph.
//   1.    Loci: Gap and low-confidence windows between the contigs of one haplotype.
//   2. Anchors: On each side of a locus, extend --flank bp outward, taking the farthest node still shared by all haplotypes in the component.
//   3.   Reads: All of the reads which are located in the gap/low-confidence region.
class GfaMsReads : public GfaGapfill {
public:
    explicit GfaMsReads(MsReadsOpts options);

    void run();

private:
    /**
     * One bp inside a shared node (collapse graph), --flank bp outside the locus; a locus has one on each side.
     * The reads between the left and right anchors are the reads collected for the locus.
     *
     * Example: left anchor = {vertex=s1, offset=500,000, position=5,000,000}
     *   = bp 500,000 of node s1 = layout coordinate 5,000,000 (the same point)
     */
    struct Anchor {
        uint32_t vertex{UINT32_MAX};  // node oriented along the layout; UINT32_MAX = no anchor on this side
        uint32_t offset{0};  // bp from the start of the oriented node to the point
        int64_t position{0};  // layout coordinate of the point
        bool open() const { return vertex == UINT32_MAX; }
    };

    // Gap or low-confidence interval of one haplotype, bounded by a point on a contig at each end:
    // two contigs for a gap, one contig for a low-confidence window.
    struct Interval {
        uint32_t left_fragment{0}, right_fragment{0};
        int64_t left{0}, right{0};  // layout coordinates of the two points
    };

    // If interval is overlap with each other, there two intervals will be merged.
    struct Locus {
        uint32_t component{0};
        int64_t begin{0}, end{0};  // layout interval
        std::vector<Interval> intervals;  // the merged intervals of every haplotype
        Anchor left, right;
    };

    /**
     * Represents the placement of a read on a contig or unitig.
     *
     * begin/end always lie on the contig or unitig, never on the read. What id means depends on the table:
     *
     * Example1: read_unitigs[r], where r is the read ID -> id is the unitig (A-line)
     *   read_unitigs[1] = { {id=5, 30000-45000, -}, {id=9, 0-15000, -} }  read 1 lies on utg5 and utg9
     *
     * Example2: unitig_reads[u], where u is the unitig ID -> id is the read (same A-lines, other direction)
     *   unitig_reads[5] = { {id=0, 1000-21000, +}, {id=1, 30000-45000, -} }  utg5 carries reads 0 and 1
     *
     * Example3: contig_reads[c], where c is the contig name -> id is the read (reads.map)
     *   contig_reads["h1tg01"] = { {id=0, 50000-70000, +} }  h1tg01 carries read 0
     */
    struct Placement {
        uint32_t id{0};  // id is the read, or the unitig in Sample::read_unitigs.
        uint32_t begin{0}, end{0};  // span on the forward strand of the contig or unitig
        bool reverse{false};  // read strand
    };

    struct UnitigGraph : GfaGraph {
        bool has(const std::string& name) const { return name_to_id_map_.count(name) > 0; }
        void drop_alignments() { std::vector<GfaAlignment>().swap(alignments_); }
    };

    // Unitig graph of one sample with its reads on unitigs (p_utg A-lines) and on contigs (reads.map).
    struct Sample {
        UnitigGraph unitigs;  // the unitig graph of this sample
        std::vector<std::string> read_names;  // id -> read name, read_names[0] = "m64011_190830/1234/ccs"
        std::unordered_map<std::string, uint32_t> read_ids;  // normalized read name -> read, read_ids["m64011_190830/1234/ccs"] = 0
        std::vector<std::vector<Placement>> read_unitigs;  // read -> its unitigs
        std::vector<std::vector<Placement>> unitig_reads;  // unitig -> its reads
        std::unordered_map<std::string, std::vector<Placement>> contig_reads;  // contig -> its reads, by begin, load from reads.map
        uint32_t longest{0};  // longest read placement
    };

    // Interval of a contig; reverse when the contig coordinates decrease along the layout.
    struct ContigWindow {
        std::string contig;
        uint32_t begin{0}, end{0};
        bool reverse{false};
    };

    // Anchor point on one unitig (unitig graph).
    struct AnchorUnitig {
        uint32_t vertex{0};  // unitig oriented along the layout
        uint32_t head{0};  // bp from the start of the oriented unitig to the point
    };
    struct Lift {
        std::vector<AnchorUnitig> unitigs;
        std::vector<ContigWindow> contigs;  // windows of the haplotype's contigs the anchor was lifted through
    };

    // Reads of one haplotype of one sample at one locus.
    struct Walk {
        std::string status;  // spanned; open = anchors not connected; unmapped = an anchor was not lifted
        Lift left, right;
        int64_t shortest{0};  // bp of the shortest walk between the anchor points
        std::vector<uint32_t> unitigs;  // unitigs walked, when the walk spans the locus
        std::vector<ContigWindow> parts;  // contig intervals inside the locus, when it does not
        std::vector<uint32_t> reads;
    };

    struct Tables {
        SAVE samples, unitigs, reads;  // will be written to X.msreads.samples.tsv, X.msreads.unitigs.tsv and X.msreads.reads.tsv
    };

    // Input
    MsReadsOpts options_;
    std::vector<std::string> samples_;  // input table order

    // gap/low-confidence regions
    std::unordered_map<uint32_t, std::vector<uint32_t>> component_haps_;  // component_haps_[7] = [A.hap1, A.hap2, B.hap1, B.hap2]
    std::vector<uint8_t> support_;  // node -> haplotypes walking through it, support_[0] = 4
    std::vector<uint8_t> shared_;   // node -> every haplotype of its component walks through it and it is >= --min_node

    // Results
    std::vector<Locus> loci_;  // gap/low-confidence regions
    std::unordered_map<std::string, uint32_t> fragment_of_;  // contig name -> fragment

    // Input information from -m files
    std::vector<std::string> read_maps_;  // <prefix>.reads.map given with -m
    coordmap::CoordMap maps_;  // the other -m files

    // ================================================= Loci =================================================
    void find_loci_();  // Find gap/low-confidence regions
    void index_support_();
    uint32_t min_support_(uint32_t component) const;
    void add_gap_(uint32_t left, uint32_t right);
    void add_lowconf_(uint32_t index);
    void merge_loci_();
    void anchor_loci_();
    static void absorb_(Locus& into, Locus& from);

    // ================================================= Reads =================================================
    void load_sample_(size_t index, Sample& sample) const;
    Lift lift_(const Anchor& anchor, const Sample& sample, uint8_t hap) const;
    Walk walk_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap) const;
    static std::unordered_map<uint32_t, int64_t> reach_(const GfaGraph& unitigs, const std::vector<AnchorUnitig>& starts);
    void add_contig_reads_(const Locus& locus, size_t index, const Sample& sample, uint8_t hap, Walk& walk) const;

    // ================================================= Output =================================================
    void save_loci_() const;
    void save_walk_(Tables& tables, size_t locus, size_t index, uint8_t hap, const Sample& sample, const Walk& walk) const;
    std::string anchor_name_(const Anchor& anchor) const;
    std::string contig_point_(uint32_t fragment, int64_t position) const;
};
/* =================================================================================================================
 *                                            MISASSEMBLY READS END
 * ================================================================================================================= */
