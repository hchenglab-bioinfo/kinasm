#pragma once
#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "aligner.hpp"
#include "CommandOptions.hpp"
#include "minimap.h"
#include "resume.hpp"
#include "ThreadPool.hpp"

class DenovoFilter;
class ProgressTracker;
struct bam1_t;
struct htsFile;
struct hts_idx_t;
struct sam_hdr_t;

namespace denovo {

// ------ Roles, statuses, filters and presets ------
enum Role : uint8_t { CHILD, FATHER, MOTHER };
enum Status : uint8_t {
    PASS, PARENT_ASSEMBLY_SHARED, NO_CONTEXT, CHILD_SUPPORT, CHILD_HAPLOTYPE,
    FATHER_SATURATED, FATHER_PLACEMENT, FATHER_DEPTH, FATHER_CANDIDATE_READS, FATHER_INDEL_EVIDENCE,
    MOTHER_SATURATED, MOTHER_PLACEMENT, MOTHER_DEPTH, MOTHER_CANDIDATE_READS, MOTHER_INDEL_EVIDENCE, STATUS_COUNT
};
enum Filter : uint8_t { PANEL_SHARED, NO_REFERENCE_PLACEMENT, REFERENCE_CONTIG_EDGE, REFERENCE_HAS_NEW, REFERENCE_THIRD, SAME_EVENT, FILTER_COUNT };
enum Skip : uint8_t { SKIP_ALLELES, SKIP_REPEAT, SKIP_POSITION, SKIP_COUNT };
enum Typing : uint8_t { TRIO, TRIO_LENIENT, OFFSPRING };
enum Preset : uint8_t { STRICT, RELAXED, READS };
enum class ReadFormat : uint8_t { FASTQ, BAM };
enum class ReadSource : uint8_t { SITE, COPY };
using Skips = std::array<uint64_t, SKIP_COUNT>;

struct MapPreset {
    const char* name;
    float pri_ratio;
};

struct Locus {
    uint32_t contig{UINT32_MAX};
    int64_t start{0}, end{0};
    bool rev{false};
    bool placed() const { return contig != UINT32_MAX; }
    bool operator==(const Locus&) const = default;
};

struct Place {
    Locus locus, region;
};

struct Copies {
    bool saturated{false};
    std::vector<Place> list;
};

struct Counts {
    uint32_t v{0}, r{0}; // reads with the new allele, with another
};

struct Transmission {
    char status{'u'}; // t transmitted, n not, u uncertain
    uint32_t v{0}, n{0}; // new-allele reads; new plus other reads
    bool counted{false};
};

struct UsedRead {
    uint64_t name, serial;
    uint16_t person;
    char label; // v new, r other, u unknown
    ReadSource source;
};
using ReadStore = std::vector<std::unordered_map<uint64_t, aligner::ReadRec>>;

struct Bubble {
    int64_t pos{0};
    std::string ref, alt;
};

// ------ Candidate: one new allele of a child ------
struct Candidate {
    uint32_t child{0}, line{0}, contig{0}, edit{0}, bubble{0}, kept{UINT32_MAX};
    uint16_t allele{0};
    uint8_t hap{0}, carriers{0}, saturated{0}, status{PASS}, filters{0}; // carriers: child haplotype bits; saturated: parent haplotype bits
    int8_t origin{-1};
    bool snv{false}, four_counter{false};
    std::array<bool, 2> positive{};
    int64_t pos{0}, end{0}, offset{0};
    std::string ref, alt;
    std::vector<std::string> others;
    std::array<std::array<Locus, 2>, 3> strict;
    std::array<std::array<std::vector<Locus>, 2>, 2> copies;
    std::array<Counts, 3> reads;
    std::array<Counts, 2> hap_reads;
    std::array<uint32_t, 2> copy_v{}, panel{};
    struct {
        Locus locus;
        int64_t pos{0};
        std::string ref, alt, allele, event;
        uint8_t filter{0};
    } reference;
    std::vector<Transmission> offspring;
    std::vector<UsedRead> used;

    std::string id() const;
    bool alive() const { return status == PASS; }
};

inline constexpr uint16_t COPY_RANK = 2;
inline constexpr size_t READ_LOCI = size_t{UINT16_MAX} + 1;
static_assert(DenovoOpts::MAX_COPIES == (UINT16_MAX - COPY_RANK) / 2);

struct Observation {
    uint32_t key;
    uint64_t name, serial;
    uint16_t read_locus;
    char label; // v new, r other, u unknown
};

// ------ Samples and genomes ------
struct Sample {
    std::string name, parent;
    std::vector<std::string> reads;
    ReadFormat format{ReadFormat::FASTQ};
    std::array<std::string, 2> files;
};

struct Genome {
    struct Contig {
        std::string name, seq;
        int64_t length{0};
    };
    std::string name;
    std::vector<std::string> reads;
    ReadFormat format{ReadFormat::FASTQ};
    std::array<std::string, 2> fasta;
    std::array<std::vector<Contig>, 2> contigs;

    Genome() = default;
    Genome(const Sample& sample, ThreadPool& pool, bool own);
    int64_t length(int hap, uint32_t contig) const { return contigs[hap][contig].length; }
    uint32_t target(int hap, uint32_t contig) const { return hap ? static_cast<uint32_t>(contigs[0].size()) + contig : contig; }
    std::string fetch(int hap, uint32_t contig, int64_t lo, int64_t hi) const;
    std::string write_fasta(const std::vector<int>& haps, const std::string& file) const;
    void free_seqs();
};

using OwnContig = std::pair<int8_t, uint32_t>;

struct Child {
    Genome genome;
    std::optional<Genome> source;
    std::vector<std::string> vcfs, vcf_genomes;
    std::array<std::vector<OwnContig>, 2> own;
    std::string prefix;
    std::array<int8_t, 2> origins{-1, -1};
    Skips skipped{};
    std::array<uint64_t, STATUS_COUNT> dropped{};

    const Genome& find_vcf_genome() const { return source ? *source : genome; }
    OwnContig find_own_contig(int hap, uint32_t contig) const { return source ? own[hap][contig] : OwnContig{static_cast<int8_t>(hap), contig}; }
};

struct Edit {
    int64_t p;
    std::string a, b;
    auto operator<=>(const Edit&) const = default;
};

struct Context {
    std::string seq;
    int64_t start{0}, end{0};
};

struct Hit {
    struct Run {
        int64_t q, t, len;
    };
    uint32_t target{0};
    int64_t qs{0}, qe{0}, qlen{0}, ts{0}, te{0};
    uint8_t mapq{0};
    bool rev{false}, primary{false};
    double identity{0};
    std::vector<Run> runs;
    std::vector<uint32_t> cigar;
};

struct IndexJob {
    const Genome* genome;
    std::vector<int> haps;
    Preset preset;
    std::string fasta;
    Role role{CHILD};
    int64_t child{-1};
};

struct MmIndex {
    mm_idx_t* idx{nullptr};
    mm_mapopt_t opt;
    std::vector<mm_tbuf_t*> bufs;

    MmIndex(const std::string& fasta, Preset preset, int max_copies, ThreadPool& pool, int threads);
    MmIndex(const std::string& seq, const std::string& name, Preset preset, ThreadPool& pool);
    MmIndex(const MmIndex&) = delete;
    MmIndex& operator=(const MmIndex&) = delete;
    ~MmIndex();
    std::string fetch(uint32_t target, int64_t lo, int64_t hi) const;
    std::vector<Hit> map(std::string_view seq, const char* name, size_t worker) const;
};

// ------ Offspring places and allele typing ------
struct Placed {
    struct Other {
        Locus region;
        char allele;
        int read_locus;
    };
    Locus unique;
    char allele{'u'}; // v, r or u in the assembly
    int read_locus{-1};
    bool saturated{false};
    std::vector<Other> copies;
};

struct AlleleTyper {
    struct Probe {
        std::string left, right;
        std::vector<std::string> inners;
        int64_t inner;
        std::array<int64_t, 2> spread;
    };
    std::vector<Probe> probes;
    size_t trio_inners{0};

    AlleleTyper() = default;
    AlleleTyper(const Context& context, const std::vector<std::string>& counters, const std::optional<std::string>& reference);
    char type(std::string_view fwd, std::string_view rev, int64_t f0, int64_t f1, Typing typing) const;
    char type_oriented(std::string seq, int64_t f0, int64_t f1, bool rev) const;
};

class WindowPlacer {
public:
    WindowPlacer(const std::vector<Child>& children, const std::vector<Candidate>& cands, const std::vector<Bubble>& bubbles, const DenovoOpts& opts);
    std::vector<uint32_t> list_windows(int64_t child, int skip_hap, bool alive) const;
    std::vector<Place> place(const MmIndex& index, const std::vector<uint32_t>& windows, ThreadPool& pool) const;
    std::vector<Copies> place_copies(const MmIndex& index, const std::vector<uint32_t>& cands, double min_identity, ThreadPool& pool) const;
    void assign_cands();

private:
    struct Window {
        uint32_t child, contig;
        uint8_t hap;
        int8_t own_hap;
        int64_t seed, lo, hi;
        std::vector<uint32_t> cands;
    };
    const std::vector<Child>& children_;
    const std::vector<Candidate>& cands_;
    const std::vector<Bubble>& bubbles_;
    const DenovoOpts& opts_;
    std::vector<Window> windows_;
};

// ------ Read counting ------
class BamFetcher {
public:
    BamFetcher(const std::string& file, ThreadPool& pool);
    BamFetcher(const BamFetcher&) = delete;
    BamFetcher& operator=(const BamFetcher&) = delete;
    ~BamFetcher();
    std::vector<uint32_t> find_targets(const Genome& person) const;
    void fetch(const std::vector<Locus>& regions, uint16_t skip, const std::function<void(size_t, const bam1_t*, size_t)>& work, ProgressTracker* tracker) const;

private:
    std::string file_;
    ThreadPool& pool_;
    hts_idx_t* index_{nullptr};
    std::vector<htsFile*> files_;
    std::vector<sam_hdr_t*> headers_;
};

class ReadCounter {
public:
    ReadCounter(const std::vector<AlleleTyper>& typers, int64_t read_pad, uint32_t targets, ThreadPool& pool);
    void add_site(uint32_t target, int64_t lo, int64_t hi, uint32_t key, uint16_t read_locus, bool rev, Typing typing);
    void finalise();
    std::vector<std::vector<Observation>> count_fastq(const std::vector<std::string>& files, const MmIndex& index) const;
    std::vector<std::vector<Observation>> count_bam(const Genome& person, uint16_t skip) const;

private:
    struct Site {
        int64_t lo, hi;
        uint32_t key;
        uint16_t read_locus;
        bool rev;
        Typing typing;
    };
    void type_read_(uint64_t serial, const std::string& name, const std::string& seq, const std::vector<Hit>& hits, std::vector<Observation>& out) const;
    std::vector<Locus> list_regions_(const std::vector<uint32_t>& targets) const;
    void sort_observations_(std::vector<std::vector<Observation>>& by_key) const;
    const std::vector<AlleleTyper>& typers_;
    int64_t read_pad_;
    ThreadPool& pool_;
    std::vector<std::vector<Site>> sites_;
    std::vector<int64_t> longest_;
};

class CandidateReader {
public:
    CandidateReader(const Child& child, uint32_t id, const std::array<std::string, 2>& parents, size_t max_len, ThreadPool& pool);
    void read(std::vector<Candidate>& cands, std::vector<Bubble>& bubbles, Skips& skipped) const;

private:
    struct Record {
        uint32_t line{0}, contig{0};
        uint8_t hap{0};
        int64_t start{0};
        std::vector<std::string> alleles;
        std::vector<uint8_t> parental, carriers;
    };
    std::vector<Record> read_records_(uint8_t slot, Skips& skipped) const;
    void split_record_(const Record& record, std::vector<Candidate>& out, Skips& skipped) const;
    const Child& child_;
    uint32_t id_;
    const std::array<std::string, 2>& parents_;
    size_t max_len_;
    ThreadPool& pool_;
};

// ------ Output ------
class CallWriter {
public:
    CallWriter(const DenovoFilter& filter, uint32_t child);
    void write_vcf(const std::string& file) const;
    void write_table(const std::string& file) const;
    void write_html(const std::string& file, const std::string& command_line) const;
    void write_reads(const std::string& fasta, const std::string& bam, const ReadStore& store, ThreadPool& pool) const;

private:
    struct Row {
        uint32_t rank;
        int64_t pos;
        std::string ref, alt, chrom;
        uint32_t cand;
        std::string hap, origin, ctg, info;
        std::vector<std::string> fields;
        auto operator<=>(const Row&) const = default;
    };
    struct Window {
        std::string seq;
        const Genome* genome;
        uint8_t hap;
        uint32_t contig;
        int64_t lo, hi, start, end;
        bool rev, reconstructed;
    };
    Window select_window_(const Candidate& c) const;
    const DenovoFilter& filter_;
    uint32_t child_;
    std::vector<std::pair<std::string, int64_t>> contigs_;
    std::vector<std::string> columns_;
    std::vector<Row> rows_;
};

}

// kinasm denovo: each child's new alleles checked in the trio's assemblies and reads
class DenovoFilter {
public:
    static constexpr std::string_view STAGES[] = {"place", "child_reads", "copies", "parent_reads", "labels", "offspring.*"};
    static void check_inputs(const DenovoOpts& opts);
    static std::vector<std::string> list_input_files(const DenovoOpts& opts);
    DenovoFilter(const DenovoOpts& opts, const resume::Stages& stages);
    void run(const std::string& command_line);

private:
    friend class denovo::CallWriter;
    struct StageInputs {
        std::string key;
        std::vector<std::string> inputs;
        std::vector<std::string> args;
    };
    void read_vcf_headers_();
    void load_genomes_();
    void match_own_contigs_(denovo::Child& child);
    std::vector<StageInputs> list_stages_() const;
    void save_state_(const std::string& file, bool place);
    void load_state_(const std::string& key);
    void build_typers_();
    void read_candidates_();
    void place_candidates_();
    void check_assemblies_();
    void count_child_reads_();
    void apply_child_rules_();
    void find_copies_();
    void count_parent_reads_();
    void apply_parent_rules_();
    void check_offspring_(size_t id);
    void screen_panel_();
    void label_calls_();
    void keep_survivors_();
    void write_calls_(const std::string& command_line);
    void project_reference_(const denovo::MmIndex& index);
    void count_reads_(const denovo::Genome& person, denovo::Role role, const denovo::MmIndex* index, const std::vector<uint32_t>& list);
    denovo::ReadStore fetch_used_reads_();
    size_t count_builds_(size_t jobs, size_t cap) const;
    std::unique_ptr<denovo::MmIndex> build_index_(const denovo::IndexJob& job, int threads);
    void for_each_index_(const std::vector<denovo::IndexJob>& jobs, size_t cap, const std::function<void(const denovo::IndexJob&, const denovo::MmIndex&)>& work);
    std::vector<uint32_t> list_survivors_(int64_t child) const;
    const denovo::Genome& find_genome_(const denovo::Candidate& c, denovo::Role role) const;
    int find_first_hap_(const denovo::Candidate& c) const;

    const DenovoOpts& opts_;
    const resume::Stages& stages_;
    std::string scratch_;
    ThreadPool pool_;
    size_t indexes_;
    std::atomic<uint32_t> fastas_{0};
    std::array<std::string, 2> names_;
    std::vector<denovo::Sample> people_, offspring_;
    std::array<denovo::Genome, 2> parents_;
    std::vector<denovo::Child> children_;
    std::vector<denovo::Candidate> cands_;
    std::vector<denovo::Bubble> bubbles_;
    std::vector<denovo::AlleleTyper> typers_;
    std::optional<denovo::WindowPlacer> placer_;
    std::vector<std::pair<std::string, int64_t>> reference_;
};
