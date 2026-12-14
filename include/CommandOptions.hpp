#pragma once

#include "options.hpp"
#include "table_reader.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

constexpr uint64_t MAX_WINDOW_BP = INT64_MAX / 2;

struct GlobalOpts {
    /**
     * @brief To reduce memort usage, change k and w from 15 and 10 to 25 and 30
     * @date 2026-04-20
     * @version 0.1.3
     */
    int kmerLen    = 25;
    int minimizerW = 30;

    int threads   = 4;
    bool debug    = false;
    bool resume   = false;
    std::string table_args;
};

struct MapOpts {
    std::vector<std::string> gfaFiles;  // input
    std::vector<std::string> reads;  // input read files (fastq/fasta, gz)
    std::string outFile = "";        // output (SAM/PAF)
    // alignment scoring / filtering / format
    std::string preset   = "hifi";  // mapping preset: hifi/ont/illumina/other
    double sec_pri_ratio = 0.8;     // minimum allowed ratio of secondary-to-primary score
    int    sec_pri_num   = 5;       // number of secondary alignments to keep
    bool   outPAF        = false;   // alignment format: PAF if true, else SAM

    bool use_wfa   = false; // whether to use WFA for alignment, if not use minimap2

    double min_freq = 2e-4;
    int32_t max_occ = 100;
    int  zdrop     = 5e3;
    bool zdrop_set = false;

    opt::ChainOpts  chainOpts;
    opt::AnchorOpts anchorOpts;
    opt::ExtendOpts extendOpts;
    opt::AlignOpts  alignOpts;
};

// How liftover chains map records to reach other contigs (the --lift_* options)
struct LiftOpts {
    int      hops      = 8;     // chain at most this many map records; 1 = direct matches only
    uint32_t branch    = 512;   // at each hop, go on only from this many longest matches
    uint32_t min_len   = 15;    // drop indirect matches shorter than this (bp)
    double   min_frac  = 0.10;  // drop indirect matches shorter than this fraction of the interval they come from
    uint32_t max_steps = 2000;  // intervals looked up in one search
};

struct CollapseOpts {
    std::string input;
    table_reader::SampleTable table;

    // Direct graph input is used by deoverlap; collapse uses input above.
    std::vector<std::string> gfaFiles;
    std::vector<std::string> gfaNames;
    std::string prefix = "out";  // output file prefix

    // De-overlap alignment and filtering
    std::string mm2_preset = "asm5";
    int min_eq = 3;
    double min_match = 0.9;
    double min_ali_ratio = 0.001;
    uint32_t min_ali_len = 10'000;  // minimum homologous alignment length; collapse only
    uint8_t min_mapq = 30;
    uint32_t trim_len = 5'000'000;
    double trim_ovlp = 0.05;
    uint16_t max_cut_rounds = 100;

    // Cut propagation
    uint32_t abnormal_cut_len = 4;
    uint32_t abnormal_cut_count = 5;
    uint32_t min_trans_len = 3;

    // Values used by the current collapse round
    double min_cov = 0.8;
    uint32_t homo_k = 17;
    uint32_t homo_w = 100;

    // Values scheduled across collapse rounds
    std::vector<double> min_matches = {0.9};  // collapse defaults by iteration
    std::vector<double> min_ali_ratios = {0.05, 0.01, 0.001};  // minimum aligned length ratio to keep (collapse default)
    uint32_t all_pair_len = 1000;  // align all pairs when every path is shorter than this

    double ctg_anchor_cov = 0.5;       // minimum contig span covered by shared-read anchor blocks
    uint32_t ctg_short = 10'000'000;   // a short contig joins one longer partner at most; its colinear hits add up against another short contig or another sample
    uint32_t ctg_side = 2'000'000;     // also align contig stretches longer than this that shared reads or a backbone miss; 0 disables
    uint32_t ctg_min_len = 2'000'000;  // drop shorter contigs that merged with no other contig, after the sample merge
    bool keep_ends = false;            // keep the ends of contigs under ctg_min_len that no other contig walks
    double ctg_cov = 0.5;              // minimum contig span coverage for within- or cross-sample support
    double ctg_end = 0.01;             // terminal overhang fraction allowed for end-to-end component support
    bool anchor_only = false;          // align only shared-read anchor blocks in contig collapse
    uint32_t iterations = 3;           // number of collapse rounds; 0 (CTG only) stops after the sample merge
    std::vector<double>   min_covs      = {0.8};  // collapse
    std::vector<double>   same_sims     = {0.9};
    std::vector<uint32_t> same_lens     = {1000000};
    std::vector<uint32_t> diff_src_lens = {500000};
    std::vector<double>   diff_sims     = {0.9};
    std::vector<uint32_t> diff_lens     = {6'000'000};
    std::vector<int>      min_eqs       = {1000, 3, 3};  // collapse defaults

    uint32_t repeat_mask_min_len      = 24;  // minimum tandem-repeat span to mask
    uint32_t repeat_mask_max_period   = 6;   // maximum tandem-repeat period to test
    uint32_t repeat_mask_max_mismatch = 2;   // maximum mismatches allowed in a repeat window
    uint32_t repeat_norm_len          = 1000;
    std::vector<std::string> repeat_sample;

    std::vector<std::string> round_only_options;
    std::string command_line;  // recorded in output headers
};

struct MsReadsOpts {
    std::string gfa_file;  // final contig-mode collapse GFA
    std::string input;
    table_reader::SampleTable table;
    std::vector<std::string> map_files;  // every .map.gz written by collapse, including the <prefix>.<sample>.reads.map.gz files
    std::string prefix = "out";

    // interval detection
    uint64_t min_contig = 1'000'000;  // ignore shorter contigs
    uint32_t min_haps = 0;  // a node or link is trusted when this many haplotypes pass through it; 0 = auto
    uint64_t win = 5'000;  // window slid along each contig
    uint64_t step = 1'000;  // distance between consecutive windows
    double frac = 0.2;  // fraction of a window that untrusted nodes, and the bp others have across untrusted links, must cover to flag it
    uint64_t flank = 1'000'000;  // trusted sequence kept on both sides of an interval
    uint32_t min_node = 100;  // shortest node that may anchor a region

    // read collection
    uint64_t slack = 20'000'000;  // unitig walks may exceed the shortest walk between the anchors by this much
    uint32_t min_reads = 3;  // reads that must place an anchor on a unitig before it is used

    // boundary liftover through the collapse maps; unlike other commands, short indirect matches are kept
    LiftOpts lift{.min_len = 1, .min_frac = 0.0};

    // misplaced contigs: haploid chromosomes (chrX/chrY of a male) split over two haplotypes, and contigs on the wrong haplotype
    double haploid_overlap = 0.5;  // a sample whose two haplotypes overlap on less than this fraction of the shorter one has one copy, moved into the longer one; give msfix the same value
    double haploid_dup = 0.999;  // the shorter of two moved contigs sharing nodes with this similarity is removed or trimmed; give msfix the same value
    double misplaced_overlap = 0.9;  // a contig the other contigs of its haplotype overlap by this fraction moves into a gap of the other haplotype that leaves as much of it free; give msfix the same value
    uint32_t threads = 1;

    static bool is_reads_map(const std::string& path) { return path.ends_with(".reads.map.gz") || path.ends_with(".reads.map"); }
};

struct CoasmOpts {
    std::string input;
    table_reader::SampleTable table;
    std::string msreads;
    std::string prefix = "out";
    std::string hifiasm;
    int hifiasm_threads = 4;
    int threads = 1;
};

struct MsFixOpts {
    std::string gfa_file;  // final contig-mode collapse GFA with sequences, the graph given to msreads
    std::string regions_file;  // <prefix>.msreads.regions.tsv
    std::string asm_file;  // co-assembly table (region, ctg1, ctg2)
    std::string prefix = "out";

    uint64_t min_contig = 1'000'000;  // contigs placed on the layout; the value msreads used
    double haploid_overlap = 0.5;  // haploid chromosomes moved onto one haplotype; the value msreads used
    double haploid_dup = 0.999;  // duplicates of the moved contigs removed; the value msreads used
    double misplaced_overlap = 0.9;  // contigs on the wrong haplotype moved onto the other; the value msreads used
    uint64_t ali_flank = 2'000'000;  // co-assembled contigs are aligned to the backbone within this many bp of their region
    uint64_t pair_flank = 50'000;  // donor haplotypes are paired with the replaced ones by the bp they share, less those only the donor has, within this many bp of the region
    uint64_t genotype_tol_bp = 50;  // haplotype bp between the anchors match within this many bp: a larger change is structural
    double genotype_tol_frac = 0.01;  // or within this fraction of the longer

    // msfix defaults: an alignment stops where haplotypes part, so the rest aligns to a stretch of the other haplotype
    int zdrop = 400;
    uint32_t ctg_side = 500'000;
};

struct DenovoReads {
    uint32_t depth = 0, hap_depth = 0, others = 0, reads = 0;
    double vaf = 0;
};

struct DenovoOpts {
    std::string input;
    table_reader::SampleTable table;
    std::string offspring;
    std::string prefix = "out";
    std::vector<std::string> vcfs;
    std::vector<std::string> vcf_genomes;
    std::string panel;
    std::string ref;
    DenovoReads child_reads{.reads = 3, .vaf = 0.2};
    DenovoReads parent_reads{.others = 4, .reads = 1, .vaf = 0.05};
    uint32_t max_len = 50;
    static constexpr uint32_t MIN_MAX_LEN = 2;
    uint32_t flank = 10'000;
    uint32_t min_mapq = 30;
    static constexpr uint32_t MAX_MAPQ = 60;
    double ident = 0.95;
    uint32_t span = 200;
    double copy_ident = 0.95;
    uint32_t copy_flank = 1'000;
    uint32_t max_copies = 100;
    static constexpr uint32_t MAX_COPIES = 32766;
    uint32_t indexes = 0;
    static constexpr uint32_t AUTO_INDEXES = 8;
    DenovoReads child_indel{.depth = 5, .reads = 3, .vaf = 0.7};
    uint32_t child_snv = 5;
    double min_odds = 2;
    uint32_t read_pad = 500;
    DenovoReads carrier_reads{.depth = 5, .reads = 3, .vaf = 0.2};
    DenovoReads noncarrier_reads{.depth = 8, .hap_depth = 3};
    uint32_t threads = 1;
};

struct GapfillOpts {
    std::string input;
    table_reader::Family family;
    std::vector<std::string> samples;  // the samples of -i
    std::string gfa_file;
    std::string prefix = "out";

    // minimap2 alignment filters
    double min_match = 0.9;
    double min_ali_ratio = 0.05;
    uint8_t min_mapq = 30;

    // bubble search
    uint32_t max_depth = 100'000;
    uint16_t max_paths = 0;  // 0 = auto, as BubbleOpts::max_paths
    uint64_t max_states = 1'000'000;
    double path_sim = 0.9;           // minimum minimizer Jaccard for path clustering
    uint32_t stall_rounds = 2;

    // phasing
    std::vector<std::string> part_phase;  // samples phased only within each contig
    uint32_t phase_len = 10;
    uint64_t phase_win = 500'000;
    uint32_t phase_sites = 1000;  // --part_phase: the phase sites judged at each gap end, the nearest ones; fewer where the bridge ends
    double phase_prob = 0.9;  // --part_phase: a join needs this share of the phase sites at each end agreeing with the bridge; 0 disables
    uint32_t phase_guides = 1;  // a join needs bridges passing --phase_prob from this many other --part_phase samples (a --haploid_ref chromosome: any one bridge)
    uint32_t utg_votes = 2;  // unitigs of other samples, all agreeing, that join two primary phase blocks; 0 disables

    // gap detection, selection, and replacement
    uint64_t min_contig = 1'000'000;
    uint64_t max_gap = 2'000'000;
    uint64_t max_discard = 200'000;
    uint64_t scaffold_n = 100;  // N's of a scaffold join; 0 disables
    static constexpr uint64_t MAX_SCAFFOLD_N = 1'000'000'000;
    double max_overlap = 0.1;
    uint64_t min_shared = 1'000'000;
    double span_sim = 0.7;

    // misplaced contigs: the --haploid_ref chromosomes of carriers, haploid chromosomes split over two haplotypes, and contigs on the wrong haplotype
    double haploid_overlap = 0.0;  // a sample whose two haplotypes overlap on less than this fraction of the shorter one has one copy split over them, moved into the longer one; 0 disables
    double haploid_dup = 0.999;  // the shorter of two moved contigs sharing nodes with this similarity is removed or trimmed; 0 disables
    double misplaced_overlap = 0.0;  // a contig the other contigs of its haplotype overlap by this fraction moves into a gap of the other haplotype that leaves as much of it free; 0 disables
    std::string haploid_ref;  // FASTA of the haploid chromosomes: in a sample carrying all of them each goes on one haplotype, by FASTA order; empty: off
    double haploid_ratio = 0.7;  // a contig is labelled with the --haploid_ref record covering more than this share of it, shared where ties do

    // misassembly detection
    uint64_t misasm_len = 10'000'000;  // minimum contiguous low-support run at a contig end
    double min_cov = 0.7;              // fraction of a contig end one other component covers, to relocate it there
    uint32_t min_haps = 0;             // minimum node haplotype support; 0 selects automatically

    // output deduplication
    double dedup_sim = 0.95;
    uint64_t dedup_len = 10'000'000;

    // mutation output
    std::vector<std::string> vcf_sample;  // samples whose contigs are the VCF references; primary: the primary; empty: primary, or in a trio run every child
    std::string vcf_coord = "gapfill";   // positions on the contigs after gap filling (gapfill) or on the input contigs (original)
    double mosaic_freq = 0;              // mosaic alleles: carried by at most this fraction of the samples; 0 disables
    uint64_t mosaic_flank = 100'000;
    uint32_t repeat_mask_min_len = 18;   // trio runs: not denovo where child and parent alleles differ only inside one tandem repeat; 0 disables
    uint32_t repeat_mask_max_period = 6;
    uint32_t repeat_mask_max_mismatch = 2;

    bool vcf_primary() const { return vcf_sample == std::vector<std::string>{"primary"}; }

    // Runtime alignment and output, completed by runner
    opt::AlignmentOptions alignment_options;
    std::string mm2_preset = "asm5";
    uint32_t threads = 1;
    std::string html_file;
};

struct File2mapOpts {
    std::vector<std::string> input_files;
    std::string output_file;

    // PAF filtering
    bool paf_primary_only = true;
    uint32_t min_ali_len = 50'000;
    int min_mapq = 5;

    uint32_t threads = 1;  // set from global options by runner
};

struct MapqBoostOpts {
    std::vector<std::string> mapFiles;  // coordinate mapping files
    std::string input_file, output_file;

    // Input batches and MAPQ limits
    std::size_t batch = 20'000;
    uint8_t mapq_low = 3;
    uint8_t mapq_cap = 60;
    bool name_check = false;

    // Map search
    LiftOpts lift;

    // Candidate scoring
    double sub_ovlp_frac = 0.95;
    double scale_mapq = 60.0;
    double scale_rs = 50.0;
    double scale_as = 2'000.0;
    double scale_ml = 2'000.0;
    double scale_nm = 100.0;
    double weight_mapq = 1'000.0;
    double weight_rs = 100.0;
    double weight_as = 100.0;
    double weight_ml = 1.0;
    double weight_nm = 1.0;
    double close_as_eps = 0.01;

    int threads = 4;
};

struct LiftoverOpts {
    std::vector<std::string> mapFiles;  // coordinate mapping file
    std::string pafFile;  // input PAF alignment file
    std::string bedFile;  // input BED file (required if not checking)
    std::string referenceFile;  // reference FASTA file (required if checking)
    std::string outFile = "";

    std::string regex;

    // normal liftover
    double min_frac = 0.9;  // for BED: require (h.qend-h.qbeg)/(qend-qbeg) >= min_frac

    // extend liftover
    uint32_t flank_win    = 5000;   // window size for each extension (bp)
    uint32_t max_flank    = 20000;  // max extension on each side (bp)
    uint32_t max_gap_diff = 20000;  // max allowed difference between target and query gap
    uint16_t max_hits     = 5;      // max extended liftover results to keep

    // PAF
    uint32_t min_mapq  = 5;
    uint32_t min_ali_len = 10000;

    // check-mode
    bool check = false;
    uint32_t check_win = 500;
    uint32_t check_step = 500;
    uint32_t max_examples = 20;

    // Map search
    LiftOpts lift;
    int threads = 1;
};

struct CleanOpts {
    std::string utg_file;
    std::vector<std::string> ctg_files;
    std::string prefix = "out";

    // Read-component support
    uint32_t min_reads = 5;
    double min_purity = 0.8;
    double min_comp_overlap = 0.05;
};

struct StatOpts {
    std::vector<std::string> gfaFiles;  // input GFA
};

struct SeqOpts {
    std::vector<std::string> gfaFiles;  // input GFA
    std::string pathFile;       // input path file
    std::string outFile = "";   // output extracted sequences
};

struct BubbleOpts {
    std::vector<std::string> gfaFiles;  // input
    std::vector<std::string> gfaNames;  // will be added to S-line as "SN:Z:" tag in output stats file
    std::string prefix = "out";  // output prefix

    // mutation output
    std::string vcf_sample;   // sample whose P lines are the VCF reference, one VCF per haplotype; empty: no VCF
    double mosaic_freq = 0;   // mosaic alleles: carried by at most this fraction of the samples; 0 disables
    uint32_t repeat_mask_min_len = 0;       // trio mode: not denovo where child and parent alleles differ only inside one tandem repeat (gapfill --repeat_mask); 0 disables
    uint32_t repeat_mask_max_period = 0;
    uint32_t repeat_mask_max_mismatch = 0;

    uint32_t min_bubble_len = 0;    // minimum sequence length for bubble detection
    uint32_t min_bubble_nodes = 0;  // minimum number of nodes in a bubble

    // Bubble search
    uint32_t max_depth = 100'000;
    static constexpr uint32_t MAX_DEPTH = UINT32_MAX / 10;
    uint16_t max_paths = 0;  // paths kept per bubble; 0 = auto: two per sample of the graph, at least 20
    uint64_t max_states = 1'000'000;
    static constexpr uint64_t MAX_STATES = UINT64_MAX / 10;
    double path_sim = 0.9;           // minimum minimizer Jaccard for path clustering
    uint32_t stall_rounds = 2;
    bool skip_complement = false;
    bool keep_nested = false;

    // Homologous path detection
    double same_sim = 0.9;
    uint32_t same_len = 1'000'000;
    uint32_t diff_src_len = 500'000;
    double diff_sim = 0.9;
    uint32_t diff_len = 6'000'000;
    uint32_t homo_paths = 1;
    uint32_t homo_k = 17;
    uint32_t homo_w = 100;
    uint32_t homo_extend = 1'000'000;
    uint64_t homo_bits = 1ULL << 27;
    static constexpr uint64_t MIN_HOMO_BITS = 64, MAX_HOMO_BITS = 1ULL << 63;
    uint32_t homo_hashes = 4;

    // complex-source detection (is_complex_source_)
    uint16_t cx_branch_deg   = 3;    // minimum degree counted as a branch
    uint16_t cx_hub_deg      = 100;  // minimum degree counted as a hub
    uint32_t cx_min_nodes    = 200;  // minimum nodes in a large complex block
    uint32_t cx_min_branches = 24;   // minimum irreducible branches in a complex block

    bool check_complex = true;      // detect and exclude complex graph regions
    uint32_t threads = 1;           // set from global options by runner
};

struct AugmentOpts {
    std::string gfa_file;
    std::string vcf_file;
    std::string prefix = "out";
};

struct Gfa2FaOpts {
    std::vector<std::string> gfaFiles;  // input
    std::string outFile = "";           // output FASTA file for gfa2fa

    // Sequence output
    int min_len_xbp = 0;
    int extend_ybp = 50;
    int wrap_width = 60;
    bool skip_unknown = true;
};

struct DepthOpts {
    std::vector<std::string> gfaFiles;  // input GFA
    std::vector<std::string> reads;  // input read files (fastq/fasta, gz)
    std::string gafFile;             // input GAF alignment file
    std::string outFile = "";

    // Alignment filtering and output
    int min_mapq = 20;
    double min_frac = 0.7;
    bool base_depth = false;
    bool forbid_overlap = true;  // set by runner according to the depth source
};

struct ResSitOpts {
    std::string genome_file;
    std::vector<std::string> enzymes;
    std::string out_bed;
    bool scan_revcomp = false;
    int threads = 4;
};

struct SplitOpts {
    std::vector<std::string> gfaFiles;
    std::vector<std::string> gfaNames;
    std::string prefix = "out";
};

enum class ToolMode {
    collapse,   // collapse unitigs and bubbles (requires no-overlap graph, output by deoverlap)
    msreads,    // extract reads from low-confidence intervals
    coasm,
    msfix,      // replace msreads low-confidence stretches and collapse co-assemblies in, for gapfill
    gapfill,    // fill sample contig gaps from cross-sample paths
    denovo,     // check the children's new alleles in the trio's assemblies and reads
    file2map,   // convert GFA/PAF to map format
    mapq_boost, // adjust mapping quality
    liftover,   // Liftover coordinates using a mapping file
    clean,      // remove weak UTG links using contig read components
    stat,       // print graph statistics
    seq,        // Extract sequences along paths from a GFA
    bubble,     // identify bubble in graph
    augment,    // augment a GFA with VCF alleles
    deoverlap,  // de-overlap graph
    gfa2fa,     // extract sequences along paths from a GFA
    depth,      // compute depth information from sequencing data for a GFA
    align,      // align reads to graph (requires no-overlap graph, output by collapse)
    ressit,     // restrict cuts in genome
    split,      // split graph by connected components
};

struct AppConfig {
    ToolMode         mode = ToolMode::stat;
    GlobalOpts       global;
    MapOpts          map;
    CollapseOpts     collapse;
    MsReadsOpts      msreads;
    CoasmOpts        coasm;
    MsFixOpts        msfix;
    GapfillOpts      gapfill;
    DenovoOpts       denovo;
    File2mapOpts     file2map;
    MapqBoostOpts    mapq_boost;
    LiftoverOpts     liftover;
    CleanOpts        clean;
    StatOpts         stat;
    SeqOpts          seq;
    BubbleOpts       bubble;
    AugmentOpts      augment;
    Gfa2FaOpts       gfa2fa;
    DepthOpts        depth;
    ResSitOpts       ressit;
    SplitOpts        split;
};
