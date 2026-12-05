#pragma once

#include "gfa_gapfill.hpp"
#include "coordmap.hpp"
#include "save.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>


/* =================================================================================================================
 *                                           MISASSEMBLY READS START
 * ================================================================================================================= */
// Extracts, for every sample, the reads of low-confidence regions of the final collapsed graph.
//   1.    Regions: Gap and low-confidence windows (low-support nodes, and the bp other haplotypes have across low-support links) between the contigs of one haplotype, once each haploid chromosome split over two haplotypes is moved onto one (--haploid_overlap) and each contig on the wrong haplotype onto the other (--misplaced_overlap); no low-confidence window is kept where a gap lies.
//   2. Anchors: On each side of a region, the nearest node shared by all haplotypes of the component that its own contig walks, else the nearest on the layout; a sample is complete when each of its haplotypes walks both on one contig that msfix can walk over every stretch, and a region with none reaches --flank bp further out for its reads.
//   3.   Reads: All of the reads which are located in the gap/low-confidence region, for the regions no sample is complete in.
class GfaMsReads : public GfaGapfill {
public:
    explicit GfaMsReads(MsReadsOpts options);

    void run();

private:
    /**
     * An anchor point: one bp inside a shared node next to the region, or --flank bp of shared sequence outside it when the region needs
     * reads. A region has its nearest anchor and the anchor of its reads on each side; the reads between the two reads anchors are the
     * reads collected for the region.
     *
     * Example: left anchor = {vertex=s1+, node_bp=500,000, layout_bp=5,000,000}
     *   = bp 500,000 of node s1 = layout bp 5,000,000 (the same point)
     */
    struct Anchor {
        Vertex vertex{Vertex::none()};  // the anchor node, oriented along the layout; none = no anchor on this side (open)
        uint32_t node_bp{0};  // bp from the start of the oriented node to the anchor point
        int64_t layout_bp{0};  // the anchor point on the layout
        bool open() const { return vertex == Vertex::none(); }
    };

    enum Cause : uint8_t { GAP = 1, LOWCONF = 2 };
    using Haplotype = std::pair<std::string, uint8_t>;  // (sample, hap)

    // Gaps and low-confidence intervals that overlap are merged into one region.
    struct Region {
        uint32_t component{0};
        int64_t layout_begin{0}, layout_end{0};  // on the layout, between the nearest anchors; an open side reaches the outer end of the stretch, or the far end of the contig past a gap
        std::map<Haplotype, uint8_t> causes;  // haplotype -> GAP | LOWCONF found on it
        std::map<uint32_t, std::vector<std::pair<uint64_t, uint64_t>>> stretch_path_bp;  // contig (fragment) -> its low-confidence stretches, [begin, end) in path bp, by begin
        Anchor near_left, near_right;  // the nearest anchors: shared nodes the contigs it was found on walk, else on the layout (the outer ones once merged)
        Anchor reads_left, reads_right;  // the anchors of the reads and of the table: the nearest ones, or --flank further out when the region needs reads
        std::map<Haplotype, std::pair<uint32_t, uint32_t>> contigs;  // haplotype -> its first and last contig (fragment) across the region
        std::vector<std::string> complete;  // samples whose haplotypes (one on a haploid chromosome) cross the region whole: msfix fills the others from them, so no reads are needed
    };

    // A node every haplotype of its component walks through, one way along the layout, >= --min_node: an anchor node
    struct SharedNode {
        int64_t layout_begin{0}, layout_end{0};  // its span on the layout
        Vertex vertex;  // oriented as the contigs walk it along the layout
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
        Vertex vertex;  // unitig oriented along the layout
        uint32_t head{0};  // bp from the start of the oriented unitig to the point
    };
    struct Lift {
        std::vector<AnchorUnitig> unitigs;
        std::vector<ContigWindow> contigs;  // windows of the haplotype's contigs the anchor was lifted through
    };

    // Reads of one haplotype of one sample at one region.
    struct Walk {
        std::string status;  // spanned; open = anchors not connected; unmapped = an anchor was not lifted
        Lift left, right;
        int64_t shortest{0};  // bp of the shortest walk between the anchor points
        std::vector<NodeId> unitigs;  // unitigs walked, when the walk spans the region
        std::vector<ContigWindow> parts;  // contig intervals inside the region, when it does not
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
    std::vector<uint8_t> link_support_;  // link -> haplotypes walking it either way, link_support_[arc.link_id] = 3
    std::unordered_map<uint32_t, std::vector<std::vector<uint32_t>>> haplotype_contigs_;  // component -> the contigs of each haplotype of component_haps_
    std::unordered_map<uint32_t, std::vector<SharedNode>> shared_nodes_;  // component -> its shared nodes, by layout_begin
    std::vector<uint32_t> shared_index_;  // node -> its index in shared_nodes_ of its component, UINT32_MAX when it is not placed (not shared, or no contig places it)

    // Results
    std::vector<Region> regions_;  // gap/low-confidence regions
    std::unordered_map<std::string, uint32_t> fragment_of_;  // contig name -> fragment

    // Input information from -m files
    // reads.map rows of one sample: contig -> (normalized read name, span on the contig); the read id is set
    // once the sample's unitig reads are loaded
    using ContigRows = std::unordered_map<std::string, std::vector<std::pair<std::string, Placement>>>;
    std::vector<ContigRows> contig_rows_;  // sample -> its rows of <prefix>.<sample>.reads.map
    coordmap::CoordMap maps_;  // the other -m files

    // ================================================= Regions =================================================
    void find_regions_();  // Find gap/low-confidence regions
    void index_support_();
    uint32_t find_link_(Vertex from, Vertex to) const;
    uint32_t compute_min_haps_(uint32_t component) const;
    Anchor nearest_anchor_(const Fragment& fragment, int64_t i, bool leftward, const Anchor& beyond) const;
    void add_region_(const Fragment& left, uint64_t begin_path_bp, const Fragment& right, uint64_t end_path_bp, Cause cause, const Anchor& near_left, const Anchor& near_right);
    void add_gap_(const Fragment& left, const Fragment& right);
    uint64_t count_skipped_bp_(const Fragment& fragment, uint32_t i, uint32_t min_haps) const;
    void add_lowconf_(uint32_t contig);
    void merge_regions_();
    void anchor_regions_();
    void place_haplotypes_();
    static void absorb_(Region& into, const Region& from);

    // ================================================= Reads =================================================
    const std::string& find_path_name_(const std::string& contig) const;
    void load_reads_from_ctg_(const std::vector<std::string>& paths);
    void load_reads_from_utg_(size_t index, Sample& sample);
    Lift lift_(const Anchor& anchor, const Sample& sample, uint8_t hap) const;
    Walk walk_(const Region& region, size_t index, const Sample& sample, uint8_t hap) const;
    static std::unordered_map<Vertex, int64_t> reach_(const GfaGraph& unitigs, const std::vector<AnchorUnitig>& starts, int64_t limit);
    void add_contig_reads_(const Region& region, size_t index, const Sample& sample, uint8_t hap, Walk& walk) const;

    // ================================================= Output =================================================
    void save_regions_() const;
    void save_walk_(Tables& tables, size_t region, size_t index, uint8_t hap, const Sample& sample, const Walk& walk) const;
    std::string anchor_name_(const Anchor& anchor) const;
    uint64_t region_path_bp_(uint32_t contig, const Region& region, bool end) const;
};
/* =================================================================================================================
 *                                            MISASSEMBLY READS END
 * ================================================================================================================= */
