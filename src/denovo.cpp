// kinasm denovo: candidates from each child's VCFs, placed by minimap2 windows, checked in the trio's assemblies and reads
#include "denovo.hpp"

#include "GZ_chunk_reader.hpp"
#include "gfa_gapfill_html.hpp"
#include "gfa_name_check.hpp"
#include "input_check.hpp"
#include "kvcf.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"
#include "save.hpp"
#include "seq_utils.hpp"
#include "table_reader.hpp"

#include <atomic>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <future>
#include <malloc.h>
#include <map>
#include <regex>
#include <set>
#include <span>
#include <sstream>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/kseq.h>
#include <htslib/sam.h>

#include "edlib.h"

extern "C" double mm_event_identity(const mm_reg1_t* r);

KSEQ_INIT(BGZF*, bgzf_read)

using namespace denovo;
using seqUtils::revcomp;

static constexpr size_t MAX_ALLELE = 10000, BUILD_THREADS = 3, OFFSPRING_INDEXES = 3;
static constexpr std::array<std::pair<int, int>, 4> CONTEXTS{{{100, 31}, {200, 31}, {350, 51}, {50, 31}}};
static constexpr int MIN_CONTEXT = [] {
    int n = INT_MAX;
    for (const auto& [flank, anchor] : CONTEXTS) n = std::min(n, flank + anchor);
    return n;
}();
static constexpr int64_t REPEAT_FLANK = 1000, CONTEXT_FLANK = 401, EXACT_FLANK = 20;
static constexpr int ANCHOR_EDITS = 3, LENGTH_SLACK = 100, MIN_EDITS = 10, STRICT_BEST_N = 20;
static constexpr double EDIT_FRACTION = 0.1;
static constexpr double READ_ERROR = 0.01;
static constexpr std::array<double, 2> ALLELE_FRACTIONS{0.5, 0.99};
static constexpr uint64_t BATCH_BP = 500'000'000;
static constexpr uint16_t SKIP_FLAGS = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP, PARENTS = 2;
static constexpr int64_t BAM_FLANK = 20'000, FETCH_BP = 1'000'000;
static constexpr int BAM_FILE_SHIFT = 56, BAM_TID_SHIFT = 32, PHRED_OFFSET = 33;
static constexpr uint64_t BAM_TID_MASK = (uint64_t{1} << (BAM_FILE_SHIFT - BAM_TID_SHIFT)) - 1;
static constexpr std::array<MapPreset, 3> MAP_PRESETS{{{"asm5", 0.0f}, {"asm20", 0.5f}, {"map-hifi", 0.0f}}};
static const char* const FILTER_NAMES[FILTER_COUNT] = {"panel_shared", "no_reference_placement", "reference_contig_edge", "reference_has_new_allele", "reference_third_allele", "same_event"};
static constexpr std::array<std::array<Status, 5>, 2> PARENT_RULES{{
    {FATHER_SATURATED, FATHER_PLACEMENT, FATHER_DEPTH, FATHER_CANDIDATE_READS, FATHER_INDEL_EVIDENCE},
    {MOTHER_SATURATED, MOTHER_PLACEMENT, MOTHER_DEPTH, MOTHER_CANDIDATE_READS, MOTHER_INDEL_EVIDENCE}}};

std::string Candidate::id() const { return "h" + std::to_string(hap + 1) + "_" + std::to_string(line) + "_" + std::to_string(allele) + "_" + std::to_string(edit); }

// ------------------------------------------------ Sequences and alleles ------------------------------------------------

static void upper_case(std::string& seq) {
    for (char& c : seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
}

static std::string reverse(std::string_view seq) { return std::string(seq.rbegin(), seq.rend()); }

static bool is_acgt(std::string_view seq) { return seq.find_first_not_of("ACGT") == std::string_view::npos; }

static int64_t trim_alleles(int64_t start, std::vector<std::string>& alleles) {
    const auto shared = [&](bool back, size_t n) {
        for (const std::string& a : alleles) {
            if (a.size() <= n || a[back ? a.size() - 1 - n : n] != alleles[0][back ? alleles[0].size() - 1 - n : n]) return false;
        }
        return true;
    };
    size_t n = 0;
    while (shared(true, n)) ++n;
    for (std::string& a : alleles) a.resize(a.size() - n);
    n = 0;
    while (shared(false, n)) ++n;
    for (std::string& a : alleles) a.erase(0, n);
    return start + static_cast<int64_t>(n);
}

template <class Bases>
static int64_t normalize_alleles(int64_t start, std::vector<std::string>& alleles, Bases bases) {
    start = trim_alleles(start, alleles);
    if (alleles.size() != 2 || alleles[0].empty() == alleles[1].empty()) return start;
    std::string& seq = alleles[0].empty() ? alleles[1] : alleles[0];
    for (; start > 0 && bases(start - 1, start)[0] == seq.back(); --start) seq = seq.back() + seq.substr(0, seq.size() - 1);
    return start;
}

template <class Bases>
static bool pad_alleles(int64_t& start, std::vector<std::string>& alleles, Bases bases) {
    if (std::none_of(alleles.begin(), alleles.end(), [](const std::string& a) { return a.empty(); })) return true;
    if (start > 0) {
        const std::string base = bases(start - 1, start);
        for (std::string& a : alleles) a = base + a;
        --start;
        return true;
    }
    const int64_t n = static_cast<int64_t>(alleles[0].size());
    const std::string base = bases(n, n + 1);
    for (std::string& a : alleles) a += base;
    return !base.empty();
}

static int count_edits(std::string_view a, std::string_view b) {
    const EdlibAlignResult result = edlibAlign(a.data(), static_cast<int>(a.size()), b.data(), static_cast<int>(b.size()), edlibDefaultAlignConfig());
    const int edits = result.editDistance;
    edlibFreeAlignResult(result);
    return edits;
}

static std::tuple<int64_t, int64_t, int> find_anchor(std::string_view anchor, std::string_view seq) {
    const void* hit = memmem(seq.data(), seq.size(), anchor.data(), anchor.size());
    if (hit) {
        const int64_t pos = static_cast<const char*>(hit) - seq.data();
        const void* again = memmem(seq.data() + pos + 1, seq.size() - pos - 1, anchor.data(), anchor.size());
        return again ? std::make_tuple(int64_t(-1), int64_t(0), 0) : std::make_tuple(pos, pos + static_cast<int64_t>(anchor.size()), 0);
    }
    const EdlibAlignResult result = edlibAlign(anchor.data(), static_cast<int>(anchor.size()), seq.data(), static_cast<int>(seq.size()),
                                               edlibNewAlignConfig(ANCHOR_EDITS, EDLIB_MODE_HW, EDLIB_TASK_LOC, nullptr, 0));
    std::tuple<int64_t, int64_t, int> found{-1, 0, 0};
    if (result.editDistance >= 0 && result.numLocations == 1) found = {result.startLocations[0], result.endLocations[0] + 1, result.editDistance};
    edlibFreeAlignResult(result);
    return found;
}

// Max log10 likelihood ratio, over the allele fractions, of v of n reads carrying the allele against read errors
static double compute_log_bf(uint32_t v, uint32_t n) {
    double best = -INFINITY;
    for (double p : ALLELE_FRACTIONS) best = std::max(best, v * std::log10(p / READ_ERROR) + (n - v) * std::log10((1 - p) / (1 - READ_ERROR)));
    return best;
}

static std::vector<Edit> align_edits(const std::string& ref, const std::string& alt) {
    std::vector<std::string> pair{ref, alt};
    const int64_t start = trim_alleles(0, pair);
    const std::string &r = pair[0], &a = pair[1];
    if (r.empty() || a.empty()) return r.empty() && a.empty() ? std::vector<Edit>{} : std::vector<Edit>{{start, r, a}};
    const EdlibAlignResult result = edlibAlign(a.data(), static_cast<int>(a.size()), r.data(), static_cast<int>(r.size()),
                                               edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0));
    std::vector<Edit> edits;
    int64_t i = 0, j = 0;
    for (int k = 0; k < result.alignmentLength;) {
        const unsigned char op = result.alignment[k];
        int n = 1;
        while (k + n < result.alignmentLength && result.alignment[k + n] == op) ++n;
        if (op == EDLIB_EDOP_MISMATCH) {
            for (int x = 0; x < n; ++x) edits.push_back({start + i + x, r.substr(i + x, 1), a.substr(j + x, 1)});
        } else if (op == EDLIB_EDOP_INSERT) {
            edits.push_back({start + i, "", a.substr(j, n)});
        } else if (op == EDLIB_EDOP_DELETE) {
            edits.push_back({start + i, r.substr(i, n), ""});
        }
        if (op != EDLIB_EDOP_INSERT) i += n;
        if (op != EDLIB_EDOP_DELETE) j += n;
        k += n;
    }
    edlibFreeAlignResult(result);
    return edits;
}

static std::vector<Edit> split_edits(const std::string& cand, const std::string& counter) {
    const auto left_align = [&](Edit e) {
        std::vector<std::string> pair{std::move(e.a), std::move(e.b)};
        e.p = normalize_alleles(e.p, pair, [&](int64_t lo, int64_t hi) { return cand.substr(lo, hi - lo); });
        return Edit{e.p, std::move(pair[0]), std::move(pair[1])};
    };
    std::vector<Edit> forward, backward;
    for (const Edit& e : align_edits(cand, counter)) forward.push_back(left_align(e));
    for (const Edit& e : align_edits(reverse(cand), reverse(counter))) {
        backward.push_back(left_align({static_cast<int64_t>(cand.size()) - e.p - static_cast<int64_t>(e.a.size()), reverse(e.a), reverse(e.b)}));
    }
    std::sort(forward.begin(), forward.end());
    std::sort(backward.begin(), backward.end());
    if (forward != backward) return {};
    std::string rebuilt;
    int64_t last = 0;
    for (const Edit& e : forward) {
        if (e.p < last) return {};
        rebuilt += cand.substr(last, e.p - last) + e.b;
        last = e.p + static_cast<int64_t>(e.a.size());
    }
    return rebuilt + cand.substr(last) == counter ? forward : std::vector<Edit>{};
}

static std::pair<int64_t, int64_t> find_slide_range(const std::string& seq, const Edit& e) {
    int64_t lo = e.p, hi = e.p + static_cast<int64_t>(e.a.size());
    const int64_t n = static_cast<int64_t>(seq.size()), len = static_cast<int64_t>(e.a.size());
    if (!e.a.empty() && !e.b.empty()) return {lo, hi};
    if (!e.a.empty()) {
        while (lo > 0 && seq[lo - 1] == seq[lo - 1 + len]) --lo;
        while (hi < n && seq[hi] == seq[hi - len]) ++hi;
    } else {
        std::string left = e.b, right = e.b;
        while (lo > 0 && seq[lo - 1] == left.back()) --lo, left = left.back() + left.substr(0, left.size() - 1);
        while (hi < n && seq[hi] == right.front()) ++hi, right = right.substr(1) + right.front();
    }
    return {lo, hi};
}

static int64_t build_vcf_alleles(const Genome& g, const Candidate& c, std::vector<std::string>& alleles) {
    const auto bases = [&](int64_t lo, int64_t hi) { return g.fetch(c.hap, c.contig, lo, hi); };
    const bool native = c.alt == c.ref;
    alleles = {native ? c.alt : c.ref};
    if (native) alleles.insert(alleles.end(), c.others.begin(), c.others.end());
    else alleles.push_back(c.alt);
    int64_t start = normalize_alleles(c.pos, alleles, bases);
    pad_alleles(start, alleles, bases);
    return start;
}

// ------------------------------------------------ Genome ------------------------------------------------

static std::vector<Genome::Contig> read_contigs(const std::string& file, std::string& fasta) {
    std::vector<Genome::Contig> contigs;
    std::unordered_set<std::string> names;
    if (input_check::is_fasta(file)) fasta = file;
    input_check::read_contigs(file, [&](std::string_view name, std::string_view seq) {
        if (!names.emplace(name).second) exit_error(file + ": contig " + std::string(name) + " appears twice", Exit::input);
        contigs.push_back({std::string(name), std::string(seq), static_cast<int64_t>(seq.size())});
        upper_case(contigs.back().seq);
        return true;
    });
    if (contigs.empty()) exit_error(file + ": no contigs; give a GFA with S lines or a FASTA", Exit::input);
    return contigs;
}

Genome::Genome(const Sample& sample, ThreadPool& pool, bool own) : name(sample.name), reads(sample.reads), format(sample.format) {
    const std::array<std::string, 2>& files = sample.files;
    const size_t n = files[1].empty() || files[1] == files[0] ? 1 : 2;
    pool.parallel_for(n, [&](size_t h) { contigs[h] = read_contigs(files[h], fasta[h]); });
    if (files[1] == files[0]) contigs[1] = contigs[0], fasta[1] = fasta[0];
    if (!own) return;
    std::unordered_set<std::string> names;
    for (const Contig& contig : contigs[0]) names.insert(contig.name);
    for (const Contig& contig : contigs[1]) {
        if (names.count(contig.name)) exit_error(name + ": contig " + contig.name + " is in both " + files[0] + " and " + files[1], Exit::input);
    }
}

std::string Genome::fetch(int hap, uint32_t contig, int64_t lo, int64_t hi) const {
    const Contig& c = contigs[hap][contig];
    lo = std::max<int64_t>(lo, 0);
    hi = std::min(hi, c.length);
    return lo < hi ? c.seq.substr(lo, hi - lo) : std::string();
}

void Genome::free_seqs() {
    for (std::vector<Contig>& list : contigs) {
        for (Contig& contig : list) std::string().swap(contig.seq);
    }
}

std::string Genome::write_fasta(const std::vector<int>& haps, const std::string& file) const {
    if (haps.size() == 1 && !fasta[haps[0]].empty()) return fasta[haps[0]];
    SAVE out(file);
    for (int h : haps) {
        for (const Contig& contig : contigs[h]) {
            out.save(">" + contig.name + "\n");
            out.save(contig.seq);
            out.save("\n");
        }
    }
    return file;
}

// ------------------------------------------------ minimap2 ------------------------------------------------

static mm_idxopt_t set_map_options(Preset id, int max_copies, mm_mapopt_t& opt) {
    const MapPreset& preset = MAP_PRESETS[id];
    mm_idxopt_t iopt;
    mm_set_opt(nullptr, &iopt, &opt);
    mm_set_opt(preset.name, &iopt, &opt);
    opt.flag |= MM_F_CIGAR;
    if (id != READS) opt.best_n = id == STRICT ? STRICT_BEST_N : max_copies;
    if (preset.pri_ratio > 0) opt.pri_ratio = preset.pri_ratio;
    return iopt;
}

MmIndex::MmIndex(const std::string& fasta, Preset id, int max_copies, ThreadPool& pool, int threads) {
    mm_idxopt_t iopt = set_map_options(id, max_copies, opt);
    iopt.batch_size = UINT64_MAX >> 2;
    mm_idx_reader_t* reader = mm_idx_reader_open(fasta.c_str(), &iopt, nullptr);
    if (reader == nullptr) exit_file_error(fasta);
    idx = mm_idx_reader_read(reader, threads);
    mm_idx_reader_close(reader);
    mm_mapopt_update(&opt, idx);
    for (size_t k = 0; k < pool.thread_count(); ++k) bufs.push_back(mm_tbuf_init());
}

MmIndex::MmIndex(const std::string& seq, const std::string& name, Preset id, ThreadPool& pool) {
    const mm_idxopt_t iopt = set_map_options(id, 0, opt);
    const char* seqs[] = {seq.c_str()};
    const char* names[] = {name.c_str()};
    idx = mm_idx_str(iopt.w, iopt.k, iopt.flag & MM_I_HPC, iopt.bucket_bits, 1, seqs, names);
    mm_mapopt_update(&opt, idx);
    for (size_t k = 0; k < pool.thread_count(); ++k) bufs.push_back(mm_tbuf_init());
}

MmIndex::~MmIndex() {
    for (mm_tbuf_t* buf : bufs) mm_tbuf_destroy(buf);
    mm_idx_destroy(idx);
}

std::string MmIndex::fetch(uint32_t target, int64_t lo, int64_t hi) const {
    lo = std::max<int64_t>(lo, 0);
    hi = std::min<int64_t>(hi, idx->seq[target].len);
    if (lo >= hi) return "";
    std::vector<uint8_t> codes(hi - lo);
    mm_idx_getseq(idx, target, static_cast<uint32_t>(lo), static_cast<uint32_t>(hi), codes.data());
    std::string seq(codes.size(), 'N');
    for (size_t i = 0; i < codes.size(); ++i) seq[i] = "ACGTN"[std::min<uint8_t>(codes[i], 4)];
    return seq;
}

std::vector<Hit> MmIndex::map(std::string_view seq, const char* name, size_t worker) const {
    int n = 0;
    mm_reg1_t* regs = mm_map(idx, static_cast<int>(seq.size()), seq.data(), &n, bufs[worker], &opt, name);
    std::vector<Hit> hits(n);
    for (int i = 0; i < n; ++i) {
        const mm_reg1_t& r = regs[i];
        Hit& hit = hits[i];
        hit.target = static_cast<uint32_t>(r.rid);
        hit.qs = r.qs, hit.qe = r.qe, hit.qlen = static_cast<int64_t>(seq.size()), hit.ts = r.rs, hit.te = r.re;
        hit.mapq = static_cast<uint8_t>(r.mapq);
        hit.rev = r.rev;
        hit.primary = r.sam_pri;
        const double divergence = 1.0 - mm_event_identity(&r);
        char text[16];
        std::snprintf(text, sizeof text, "%.4f", divergence);
        hit.identity = divergence == 0.0 ? 1.0 : 1.0 - std::strtod(text, nullptr);
        int64_t q = r.rev ? hit.qlen - hit.qe : hit.qs, t = hit.ts;
        for (uint32_t k = 0; k < r.p->n_cigar; ++k) {
            const uint32_t op = r.p->cigar[k] & 0xf, len = r.p->cigar[k] >> 4;
            if (op == MM_CIGAR_MATCH || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) hit.runs.push_back({q, t, len});
            if (op != MM_CIGAR_DEL && op != MM_CIGAR_N_SKIP) q += len;
            if (op != MM_CIGAR_INS) t += len;
        }
        hit.cigar.assign(r.p->cigar, r.p->cigar + r.p->n_cigar);
        std::free(r.p);
    }
    std::free(regs);
    return hits;
}

// ------------------------------------------------ Read files ------------------------------------------------

static BGZF* open_reads(const std::string& file, int threads) {
    BGZF* fp = bgzf_open(file.c_str(), "r");
    if (fp == nullptr) exit_file_error(file);
    if (threads > 1) bgzf_mt(fp, std::min(threads, HTS_MAX_THREADS), 0);
    return fp;
}

BamFetcher::BamFetcher(const std::string& file, ThreadPool& pool) : file_(file), pool_(pool) {
    for (size_t k = 0; k < pool_.thread_count(); ++k) {
        files_.push_back(sam_open(file_.c_str(), "r"));
        if (files_.back() == nullptr) exit_file_error(file_);
        if (headers_.emplace_back(sam_hdr_read(files_.back())) == nullptr) exit_error(file_ + ": not a BAM file", Exit::input);
    }
    index_ = sam_index_load3(files_[0], file_.c_str(), input_check::find_bam_index(file_).c_str(), 0);
    if (index_ == nullptr) exit_error(file_ + ": no .bai or .csi index next to it", Exit::input);
}

BamFetcher::~BamFetcher() {
    hts_idx_destroy(index_);
    for (sam_hdr_t* header : headers_) sam_hdr_destroy(header);
    for (htsFile* fp : files_) sam_close(fp);
}

std::vector<uint32_t> BamFetcher::find_targets(const Genome& person) const {
    std::vector<uint32_t> targets(sam_hdr_nref(headers_[0]), UINT32_MAX);
    for (int h = 0; h < 2; ++h) {
        for (uint32_t k = 0; k < person.contigs[h].size(); ++k) {
            const int tid = sam_hdr_name2tid(headers_[0], person.contigs[h][k].name.c_str());
            if (tid >= 0) targets[tid] = person.target(h, k);
        }
    }
    return targets;
}

void BamFetcher::fetch(const std::vector<Locus>& regions, uint16_t skip, const std::function<void(size_t, const bam1_t*, size_t)>& work, ProgressTracker* tracker) const {
    std::vector<bam1_t*> records(pool_.thread_count());
    for (bam1_t*& b : records) b = bam_init1();
    pool_.parallel_for(regions.size(), [&](size_t k, size_t worker) {
        const Locus& region = regions[k];
        hts_itr_t* it = sam_itr_queryi(index_, static_cast<int>(region.contig), region.start, region.end);
        bam1_t* b = records[worker];
        int ret = 0;
        while ((ret = sam_itr_next(files_[worker], it, b)) >= 0) {
            if (!(b->core.flag & skip) && b->core.l_qseq > 0) work(k, b, worker);
        }
        hts_itr_destroy(it);
        if (ret < -1) exit_error("Read error: " + file_, Exit::input);
        if (tracker) tracker->hit();
    });
    for (bam1_t* b : records) bam_destroy1(b);
}

static uint64_t make_bam_serial(size_t file, const bam1_t* b) {
    return static_cast<uint64_t>(file) << BAM_FILE_SHIFT | static_cast<uint64_t>(b->core.tid) << BAM_TID_SHIFT | static_cast<uint32_t>(b->core.pos);
}

static Hit convert_alignment(const bam1_t* b, uint32_t target) {
    Hit hit;
    hit.target = target, hit.qlen = b->core.l_qseq, hit.ts = b->core.pos, hit.te = bam_endpos(b);
    hit.mapq = b->core.qual, hit.rev = bam_is_rev(b), hit.primary = true;
    const uint32_t* cigar = bam_get_cigar(b);
    int64_t q = 0, t = hit.ts;
    for (uint32_t k = 0; k < b->core.n_cigar; ++k) {
        const int op = bam_cigar_op(cigar[k]);
        const int64_t len = bam_cigar_oplen(cigar[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) hit.runs.push_back({q, t, len});
        if (bam_cigar_type(op) & 1) q += len;
        if (bam_cigar_type(op) & 2) t += len;
    }
    return hit;
}

static aligner::ReadRec decode_read(const bam1_t* b) {
    const int64_t n = b->core.l_qseq;
    const uint8_t *seq = bam_get_seq(b), *qual = bam_get_qual(b);
    aligner::ReadRec read{bam_get_qname(b), std::string(n, 'N'), qual[0] == 0xff ? std::string() : std::string(n, '!')};
    for (int64_t i = 0; i < n; ++i) read.seq[i] = seq_nt16_str[bam_seqi(seq, i)];
    for (int64_t i = 0; i < static_cast<int64_t>(read.qual.size()); ++i) read.qual[i] = static_cast<char>(qual[i] + PHRED_OFFSET);
    if (bam_is_rev(b)) read.seq = revcomp(read.seq), std::reverse(read.qual.begin(), read.qual.end());
    return read;
}

static void fetch_fastq_reads(const std::vector<std::string>& files, const std::vector<std::pair<uint64_t, uint64_t>>& wanted, int threads, std::unordered_map<uint64_t, aligner::ReadRec>& out) {
    uint64_t serial = 0;
    size_t next = 0;
    for (const std::string& reads : files) {
        BGZF* fp = open_reads(reads, threads);
        kseq_t* ks = kseq_init(fp);
        int ret = 0;
        for (; next < wanted.size() && (ret = kseq_read(ks)) >= 0; ++serial) {
            if (serial != wanted[next].first) continue;
            aligner::ReadRec read{std::string(ks->name.s, ks->name.l), std::string(ks->seq.s, ks->seq.l), std::string(ks->qual.s, ks->qual.l)};
            for (; next < wanted.size() && wanted[next].first == serial; ++next) {
                if (wanted[next].second == std::hash<std::string>{}(read.name)) out.emplace(wanted[next].second, read);
            }
        }
        if (ret < -1) exit_kseq_error(reads, ret);
        kseq_destroy(ks);
        bgzf_close(fp);
    }
}

static void fetch_bam_reads(const std::vector<std::string>& files, const std::vector<std::pair<uint64_t, uint64_t>>& wanted, int64_t pad, ThreadPool& pool, std::unordered_map<uint64_t, aligner::ReadRec>& out) {
    for (size_t file = 0; file < files.size(); ++file) {
        std::vector<Locus> regions;
        for (const auto& [serial, name] : wanted) {
            if (serial >> BAM_FILE_SHIFT != file) continue;
            const uint32_t tid = static_cast<uint32_t>(serial >> BAM_TID_SHIFT & BAM_TID_MASK);
            const int64_t pos = static_cast<uint32_t>(serial);
            if (!regions.empty() && regions.back().contig == tid && pos <= regions.back().end + pad) regions.back().end = pos + 1;
            else regions.push_back({tid, pos, pos + 1, false});
        }
        if (regions.empty()) continue;
        std::vector<std::vector<std::pair<uint64_t, aligner::ReadRec>>> found(pool.thread_count());
        BamFetcher(files[file], pool).fetch(regions, SKIP_FLAGS, [&](size_t, const bam1_t* b, size_t worker) {
            const std::pair<uint64_t, uint64_t> key{make_bam_serial(file, b), std::hash<std::string>{}(bam_get_qname(b))};
            if (std::binary_search(wanted.begin(), wanted.end(), key)) found[worker].emplace_back(key.second, decode_read(b));
        }, nullptr);
        for (auto& reads : found) {
            for (auto& [name, read] : reads) out.emplace(name, std::move(read));
        }
    }
}

// ------------------------------------------------ Lifting ------------------------------------------------

static int64_t find_run(const std::vector<Hit::Run>& runs, int64_t x, bool on_target) {
    const auto it = std::upper_bound(runs.begin(), runs.end(), x, [&](int64_t p, const Hit::Run& r) { return p < (on_target ? r.t : r.q); });
    return it - runs.begin() - 1;
}

static int64_t align_point(const std::vector<Hit::Run>& runs, int64_t x, bool on_target) {
    const int64_t k = find_run(runs, x, on_target);
    if (k < 0) return -1;
    const Hit::Run& r = runs[k];
    const int64_t offset = x - (on_target ? r.t : r.q);
    return offset < r.len ? (on_target ? r.q : r.t) + offset : -1;
}

// The query interval on the target, the bases flanking it aligned
static std::optional<Locus> lift_interval(const Hit& hit, int64_t a, int64_t b, int64_t span) {
    if (hit.qs > a - span || hit.qe < b + span) return std::nullopt;
    if (hit.rev) std::tie(a, b) = std::make_pair(hit.qlen - b, hit.qlen - a);
    const int64_t left = align_point(hit.runs, a - 1, false), right = align_point(hit.runs, b, false);
    if (left < 0 || right < 0 || right <= left) return std::nullopt;
    return Locus{hit.target, left + 1, right, hit.rev};
}

// The query interval on the target, a flanking base in a gap moved outward to the nearest aligned base
static std::optional<Locus> lift_region(const Hit& hit, int64_t a, int64_t b, int64_t span) {
    if (hit.qs > a - span || hit.qe < b + span) return std::nullopt;
    if (hit.rev) std::tie(a, b) = std::make_pair(hit.qlen - b, hit.qlen - a);
    const int64_t i = find_run(hit.runs, a - 1, false), j = find_run(hit.runs, b, false);
    if (i < 0 || j < 0) return std::nullopt;
    const Hit::Run &first = hit.runs[i], &last = hit.runs[j];
    const int64_t left = first.t + std::min(a - 1, first.q + first.len - 1) - first.q;
    int64_t right = 0;
    if (b < last.q + last.len) right = last.t + b - last.q;
    else if (j + 1 < static_cast<int64_t>(hit.runs.size())) right = hit.runs[j + 1].t;
    else return std::nullopt;
    return Locus{hit.target, left + 1, right, hit.rev};
}

// ------------------------------------------------ AlleleTyper ------------------------------------------------

static Context fetch_context(const Genome& g, const Candidate& c, const Bubble& b, int64_t flank) {
    const int64_t before = std::max<int64_t>(0, -c.offset);
    const int64_t after = std::max<int64_t>(0, c.offset + static_cast<int64_t>(c.alt.size()) - static_cast<int64_t>(b.alt.size()));
    const int64_t bubble_end = b.pos + static_cast<int64_t>(b.ref.size());
    const std::string left = g.fetch(c.hap, c.contig, b.pos - flank - before, b.pos);
    const std::string seq = left + b.alt + g.fetch(c.hap, c.contig, bubble_end, bubble_end + flank + after);
    const int64_t s = static_cast<int64_t>(left.size()) + c.offset, cut = std::max<int64_t>(0, s - flank), e = s + static_cast<int64_t>(c.alt.size());
    return {seq.substr(cut, e + flank - cut), s - cut, e - cut};
}

AlleleTyper::AlleleTyper(const Context& context, const std::vector<std::string>& counters, const std::optional<std::string>& reference) : trio_inners(counters.size() + 1) {
    const std::string& seq = context.seq;
    const std::string_view left(seq.data(), context.start), right(seq.data() + context.end, seq.size() - context.end);
    for (const auto& [flank, anchor] : CONTEXTS) {
        if (static_cast<int64_t>(std::min(left.size(), right.size())) < flank + anchor) continue;
        Probe& probe = probes.emplace_back(Probe{std::string(left.substr(left.size() - flank - anchor, anchor)), std::string(right.substr(flank, anchor)), {}, 0, {}});
        const std::string outer_left(left.substr(left.size() - flank)), outer_right(right.substr(0, flank));
        probe.inners.push_back(outer_left + seq.substr(context.start, context.end - context.start) + outer_right);
        for (const std::string& counter : counters) probe.inners.push_back(outer_left + counter + outer_right);
        if (reference) probe.inners.push_back(outer_left + *reference + outer_right);
        probe.inner = static_cast<int64_t>(probe.inners[0].size());
        for (size_t k = 0; k < probe.inners.size(); ++k) {
            const int64_t d = std::llabs(static_cast<int64_t>(probe.inners[k].size()) - probe.inner);
            if (k < trio_inners) probe.spread[0] = std::max(probe.spread[0], d);
            probe.spread[1] = std::max(probe.spread[1], d);
        }
    }
}

char AlleleTyper::type(std::string_view fwd, std::string_view rev, int64_t f0, int64_t f1, Typing typing) const {
    const int64_t n = static_cast<int64_t>(fwd.size());
    const bool all = typing == OFFSPRING, strict = typing != TRIO_LENIENT;
    for (const Probe& probe : probes) {
        const size_t inners = all ? probe.inners.size() : trio_inners;
        std::array<std::pair<int, char>, 2> choices;
        int found = 0;
        for (int strand = 0; strand < (rev.empty() ? 1 : 2); ++strand) {
            const std::string_view seq = strand ? rev : fwd;
            const int64_t g0 = strand ? n - f1 : f0, g1 = strand ? n - f0 : f1;
            const auto [a0, a1, a_edits] = find_anchor(probe.left, seq);
            if (a0 < 0) continue;
            const auto [b0, b1, b_edits] = find_anchor(probe.right, seq);
            if (b0 < 0 || a1 > b0 || (f0 >= 0 && !(a1 <= g0 && g0 <= g1 && g1 <= b0))) continue;
            const std::string_view observed = seq.substr(a1, b0 - a1);
            if (std::llabs(static_cast<int64_t>(observed.size()) - probe.inner) > probe.spread[all] + LENGTH_SLACK) continue;
            int best = INT_MAX, cand = 0, counter = strict ? INT_MAX : -1;
            for (size_t k = 0; k < inners; ++k) {
                const int d = count_edits(probe.inners[k], observed);
                best = std::min(best, d);
                if (k == 0) cand = d;
                else counter = strict ? std::min(counter, d) : std::max(counter, d);
            }
            if (best > std::max(MIN_EDITS, static_cast<int>(EDIT_FRACTION * static_cast<double>(std::max<int64_t>(observed.size(), probe.inner))))) continue;
            choices[found++] = {a_edits + b_edits + best, cand < counter ? 'v' : counter < cand ? 'r' : 'u'};
        }
        if (found == 0) continue;
        char label = choices[0].second;
        if (found == 2 && choices[1].first < choices[0].first) label = choices[1].second;
        else if (found == 2 && choices[1].first == choices[0].first && choices[1].second != label) label = 'u';
        if (label != 'u') return label;
    }
    return 'u';
}

char AlleleTyper::type_oriented(std::string seq, int64_t f0, int64_t f1, bool rev) const {
    if (rev) seq = revcomp(seq), std::tie(f0, f1) = std::make_pair(static_cast<int64_t>(seq.size()) - f1, static_cast<int64_t>(seq.size()) - f0);
    return type(seq, "", f0, f1, OFFSPRING);
}

static char type_assembly(const Genome& g, int hap, const Locus& p, const AlleleTyper& typer, Typing typing, int64_t pad) {
    if (!p.placed()) return 'u';
    const int64_t start = std::max<int64_t>(0, p.start - pad);
    std::string seq = g.fetch(hap, p.contig, start, p.end + pad);
    if (typing == OFFSPRING) return typer.type_oriented(std::move(seq), p.start - start, p.end - start, p.rev);
    return typer.type(seq, revcomp(seq), p.start - start, p.end - start, typing);
}

// ------------------------------------------------ WindowPlacer ------------------------------------------------

WindowPlacer::WindowPlacer(const std::vector<Child>& children, const std::vector<Candidate>& cands, const std::vector<Bubble>& bubbles, const DenovoOpts& opts)
    : children_(children), cands_(cands), bubbles_(bubbles), opts_(opts)
{
    const int64_t flank = opts_.flank;
    std::map<std::tuple<uint32_t, uint8_t, uint32_t>, std::vector<std::tuple<int64_t, int64_t, uint32_t>>> by_contig;
    for (uint32_t i = 0; i < cands_.size(); ++i) by_contig[{cands_[i].child, cands_[i].hap, cands_[i].contig}].emplace_back(cands_[i].pos, cands_[i].end, i);
    for (auto& [key, sites] : by_contig) {
        const auto [child, hap, contig] = key;
        std::sort(sites.begin(), sites.end());
        for (size_t i = 0, j = 0; i < sites.size(); i = j) {
            const int64_t seed = std::get<0>(sites[i]);
            int64_t end = std::get<1>(sites[i]);
            while (j < sites.size() && std::get<0>(sites[j]) <= seed + flank) end = std::max(end, std::get<1>(sites[j++]));
            const Child& c = children_[child];
            Window& w = windows_.emplace_back(Window{child, contig, hap, c.find_own_contig(hap, contig).first, seed, std::max<int64_t>(0, seed - flank), std::min(c.find_vcf_genome().length(hap, contig), end + flank), {}});
            for (size_t k = i; k < j; ++k) w.cands.push_back(std::get<2>(sites[k]));
        }
    }
}

// Each candidate back in the window of its seed after the candidate list shrank; the windows stay those of all candidates
void WindowPlacer::assign_cands() {
    for (Window& w : windows_) w.cands.clear();
    const auto order = [](const auto& site, const Window& w) { return site < std::make_tuple(w.child, w.hap, w.contig, w.seed); };
    for (uint32_t i = 0; i < cands_.size(); ++i) {
        const Candidate& c = cands_[i];
        std::prev(std::upper_bound(windows_.begin(), windows_.end(), std::make_tuple(c.child, c.hap, c.contig, c.pos), order))->cands.push_back(i);
    }
}

std::vector<uint32_t> WindowPlacer::list_windows(int64_t child, int skip_hap, bool alive) const {
    std::vector<uint32_t> list;
    for (uint32_t k = 0; k < windows_.size(); ++k) {
        const Window& w = windows_[k];
        if ((child < 0 || w.child == child) && (skip_hap < 0 || w.own_hap != skip_hap) && (!alive || std::any_of(w.cands.begin(), w.cands.end(), [&](uint32_t i) { return cands_[i].alive(); }))) list.push_back(k);
    }
    return list;
}

std::vector<Place> WindowPlacer::place(const MmIndex& index, const std::vector<uint32_t>& windows, ThreadPool& pool) const {
    std::vector<Place> places(cands_.size());
    pool.parallel_for(windows.size(), [&](size_t k, size_t worker) {
        const Window& w = windows_[windows[k]];
        const Genome& g = children_[w.child].find_vcf_genome();
        const std::string name = "H" + std::to_string(w.hap + 1) + ":" + g.contigs[w.hap][w.contig].name + ":" + std::to_string(w.lo) + "-" + std::to_string(w.hi);
        std::vector<Hit> hits = index.map(g.fetch(w.hap, w.contig, w.lo, w.hi), name.c_str(), worker);
        std::erase_if(hits, [&](const Hit& hit) { return hit.mapq < opts_.min_mapq || hit.identity < opts_.ident; });
        for (uint32_t i : w.cands) {
            std::optional<Place> found;
            for (const Hit& hit : hits) {
                const auto locus = lift_interval(hit, cands_[i].pos - w.lo, cands_[i].end - w.lo, opts_.span);
                if (!locus) continue;
                if (found && found->locus != *locus) {
                    found.reset();
                    break;
                }
                if (!found) found.emplace(Place{*locus, Locus{hit.target, hit.ts, hit.te, hit.rev}});
            }
            if (found) places[i] = *found;
        }
    });
    return places;
}

std::vector<Copies> WindowPlacer::place_copies(const MmIndex& index, const std::vector<uint32_t>& cands, double min_identity, ThreadPool& pool) const {
    std::vector<Copies> copies(cands_.size());
    pool.parallel_for(cands.size(), [&](size_t k, size_t worker) {
        const Candidate& c = cands_[cands[k]];
        const Context context = fetch_context(children_[c.child].find_vcf_genome(), c, bubbles_[c.bubble], opts_.copy_flank);
        const std::vector<Hit> hits = index.map(context.seq, c.id().c_str(), worker);
        Copies& out = copies[cands[k]];
        size_t lifted = 0;
        for (const Hit& hit : hits) {
            const auto locus = lift_interval(hit, context.start, context.end, opts_.span), region = lift_region(hit, context.start, context.end, opts_.span);
            if (!region && !locus) continue;
            ++lifted;
            if (hit.identity >= min_identity) out.list.push_back({locus.value_or(Locus{}), region ? *region : *locus});
        }
        out.saturated = hits.size() > opts_.max_copies && lifted > 0;
    });
    return copies;
}

// ------------------------------------------------ ReadCounter ------------------------------------------------

ReadCounter::ReadCounter(const std::vector<AlleleTyper>& typers, int64_t read_pad, uint32_t targets, ThreadPool& pool)
    : typers_(typers), read_pad_(read_pad), pool_(pool), sites_(targets), longest_(targets, 0) {}

void ReadCounter::add_site(uint32_t target, int64_t lo, int64_t hi, uint32_t key, uint16_t read_locus, bool rev, Typing typing) {
    sites_[target].push_back({lo, hi, key, read_locus, rev, typing});
    longest_[target] = std::max(longest_[target], hi - lo);
}

void ReadCounter::finalise() {
    for (std::vector<Site>& list : sites_) std::sort(list.begin(), list.end(), [](const Site& x, const Site& y) { return x.lo < y.lo; });
}

static void gather_observations(std::vector<std::vector<Observation>>& found, std::vector<std::vector<Observation>>& by_key) {
    for (std::vector<Observation>& list : found) {
        for (const Observation& o : list) by_key[o.key].push_back(o);
        list.clear();
    }
}

std::vector<std::vector<Observation>> ReadCounter::count_fastq(const std::vector<std::string>& files, const MmIndex& index) const {
    std::vector<std::vector<Observation>> found(pool_.thread_count()), by_key(typers_.size());
    auto tracker = ProgressTracker::Every(1'000'000);
    uint64_t serial = 0;
    for (const std::string& reads : files) {
        BGZF* fp = open_reads(reads, static_cast<int>(pool_.thread_count()));
        kseq_t* ks = kseq_init(fp);
        for (int ret = 0;;) {
            std::vector<std::string> names, seqs;
            for (uint64_t bases = 0; bases < BATCH_BP && (ret = kseq_read(ks)) >= 0; bases += ks->seq.l) names.emplace_back(ks->name.s, ks->name.l), seqs.emplace_back(ks->seq.s, ks->seq.l);
            if (ret < -1) exit_kseq_error(reads, ret);
            if (names.empty()) break;
            pool_.parallel_for(names.size(), [&](size_t i, size_t worker) {
                upper_case(seqs[i]);
                type_read_(serial + i, names[i], seqs[i], index.map(seqs[i], names[i].c_str(), worker), found[worker]);
            });
            gather_observations(found, by_key);
            serial += names.size();
            tracker.add(names.size());
        }
        kseq_destroy(ks);
        bgzf_close(fp);
    }
    tracker.finish();
    sort_observations_(by_key);
    return by_key;
}

std::vector<std::vector<Observation>> ReadCounter::count_bam(const Genome& person, uint16_t skip) const {
    std::vector<std::vector<Observation>> found(pool_.thread_count()), by_key(typers_.size());
    for (size_t file = 0; file < person.reads.size(); ++file) {
        const BamFetcher bam(person.reads[file], pool_);
        const std::vector<uint32_t> targets = bam.find_targets(person);
        const std::vector<Locus> regions = list_regions_(targets);
        ProgressTracker tracker(regions.size());
        bam.fetch(regions, skip, [&](size_t k, const bam1_t* b, size_t worker) {
            if (k > 0 && regions[k - 1].contig == regions[k].contig && b->core.pos < regions[k - 1].end) return;
            const aligner::ReadRec read = decode_read(b);
            type_read_(make_bam_serial(file, b), read.name, read.seq, {convert_alignment(b, targets[b->core.tid])}, found[worker]);
        }, &tracker);
        tracker.finish();
        gather_observations(found, by_key);
    }
    sort_observations_(by_key);
    return by_key;
}

std::vector<Locus> ReadCounter::list_regions_(const std::vector<uint32_t>& targets) const {
    std::vector<Locus> regions;
    for (uint32_t tid = 0; tid < targets.size(); ++tid) {
        if (targets[tid] == UINT32_MAX) continue;
        const size_t first = regions.size();
        for (const Site& s : sites_[targets[tid]]) {
            const int64_t lo = std::max<int64_t>(0, s.lo - 1), hi = s.hi + 1;
            Locus* last = regions.size() > first ? &regions.back() : nullptr;
            if (last == nullptr || lo > last->end) regions.push_back({tid, lo, hi, false});
            else if (last->end - last->start < FETCH_BP) last->end = std::max(last->end, hi);
            else if (hi > last->end) regions.push_back({tid, last->end, hi, false});
        }
    }
    return regions;
}

void ReadCounter::sort_observations_(std::vector<std::vector<Observation>>& by_key) const {
    pool_.parallel_for(by_key.size(), [&](size_t k) {
        std::sort(by_key[k].begin(), by_key[k].end(), [](const Observation& x, const Observation& y) { return std::tie(x.name, x.read_locus, x.serial) < std::tie(y.name, y.read_locus, y.serial); });
    });
}

void ReadCounter::type_read_(uint64_t serial, const std::string& name, const std::string& seq, const std::vector<Hit>& hits, std::vector<Observation>& out) const {
    const uint64_t hash = std::hash<std::string>{}(name);
    std::vector<std::pair<uint32_t, uint16_t>> touched;
    std::string rc;
    for (const Hit& hit : hits) {
        if (!hit.primary) continue;
        const std::vector<Site>& list = sites_[hit.target];
        auto it = std::lower_bound(list.begin(), list.end(), hit.ts - longest_[hit.target], [](const Site& s, int64_t x) { return s.lo < x; });
        for (; it != list.end() && it->lo < hit.te; ++it) {
            const Site& s = *it;
            if (s.hi <= hit.ts) continue;
            if (s.typing != OFFSPRING) {
                touched.emplace_back(s.key, s.read_locus);
                continue;
            }
            if (hit.ts >= s.lo || hit.te <= s.hi) continue;
            const int64_t left = align_point(hit.runs, s.lo - 1, true), right = align_point(hit.runs, s.hi, true);
            if (left < 0 || right < 0) continue;
            if (hit.rev && rc.empty()) rc = revcomp(seq);
            const std::string& oriented = hit.rev ? rc : seq;
            const int64_t offset = std::max<int64_t>(0, left + 1 - read_pad_);
            out.push_back({s.key, hash, serial, s.read_locus, typers_[s.key].type_oriented(oriented.substr(offset, right + read_pad_ - offset), left + 1 - offset, right - offset, s.rev)});
        }
    }
    if (touched.empty()) return;
    std::sort(touched.begin(), touched.end());
    if (rc.empty()) rc = revcomp(seq);
    for (size_t k = 0; k < touched.size(); ++k) {
        if (k > 0 && touched[k].first == touched[k - 1].first) continue;
        out.push_back({touched[k].first, hash, serial, touched[k].second, typers_[touched[k].first].type(seq, rc, -1, -1, TRIO)});
    }
}

// ------------------------------------------------ CandidateReader ------------------------------------------------

CandidateReader::CandidateReader(const Child& child, uint32_t id, const std::array<std::string, 2>& parents, size_t max_len, ThreadPool& pool)
    : child_(child), id_(id), parents_(parents), max_len_(max_len), pool_(pool) {}

void CandidateReader::read(std::vector<Candidate>& cands, std::vector<Bubble>& bubbles, Skips& skipped) const {
    for (uint8_t k = 0; k < child_.vcfs.size(); ++k) {
        const std::vector<Record> records = read_records_(k, skipped);
        std::vector<std::vector<Candidate>> found(records.size());
        std::vector<Skips> dropped(pool_.thread_count());
        pool_.parallel_for(records.size(), [&](size_t i, size_t worker) { split_record_(records[i], found[i], dropped[worker]); });
        for (const Skips& counts : dropped) {
            for (int k = 0; k < SKIP_COUNT; ++k) skipped[k] += counts[k];
        }
        for (size_t i = 0; i < records.size(); ++i) {
            for (size_t k = 0; k < found[i].size(); ++k) {
                Candidate& c = found[i][k];
                if (k == 0 || found[i][k - 1].allele != c.allele) bubbles.push_back({records[i].start, records[i].alleles[0], records[i].alleles[c.allele]});
                c.bubble = static_cast<uint32_t>(bubbles.size() - 1);
                cands.push_back(std::move(c));
            }
        }
    }
}

std::vector<CandidateReader::Record> CandidateReader::read_records_(uint8_t slot, Skips& skipped) const {
    const Genome& g = child_.find_vcf_genome();
    const std::string& vcf = child_.vcfs[slot];
    const bool pair = child_.vcfs.size() == 2;
    std::unordered_map<std::string, std::pair<uint8_t, uint32_t>> by_name;
    for (uint8_t h = pair ? slot : 0; h < (pair ? slot + 1 : 2); ++h) {
        for (uint32_t k = 0; k < g.contigs[h].size(); ++k) by_name.emplace(g.contigs[h][k].name, std::make_pair(h, k));
    }
    const std::string source = child_.source ? child_.vcf_genomes[slot] : g.name + "'s " + (pair ? (slot ? "ctg2" : "ctg1") : "ctg1, ctg2");
    const std::string hint = std::string(child_.source ? "check --vcf_genome" : "give --vcf_genome (the contigs it is on) or run gapfill with --vcf_coord original") + (pair ? "; check the --vcf order" : "");
    std::vector<Record> records;
    kvcf::Reader reader(vcf, static_cast<uint32_t>(pool_.thread_count()), kvcf::Dots::KEEP);
    kvcf::Record v;
    std::array<size_t, 6> columns{};
    for (bool first = true; reader.next(v); first = false) {
        if (first) {
            const std::vector<std::string>& samples = reader.samples();
            const std::array<const std::string*, 3> people{&child_.genome.name, &parents_[0], &parents_[1]};
            for (int k = 0; k < 6; ++k) columns[k] = std::find(samples.begin(), samples.end(), *people[k / 2] + ".hap" + std::to_string(k % 2 + 1)) - samples.begin();
        }
        Record record;
        record.line = static_cast<uint32_t>(v.line_no);
        record.alleles.push_back(v.ref);
        record.alleles.insert(record.alleles.end(), v.alts.begin(), v.alts.end());
        for (std::string& a : record.alleles) upper_case(a);
        if (record.alleles.size() > UINT16_MAX) exit_error(vcf + ": line " + std::to_string(v.line_no) + " has more than " + std::to_string(UINT16_MAX) + " alleles", Exit::input);
        record.parental.assign(record.alleles.size(), 0);
        record.carriers.assign(record.alleles.size(), 0);
        for (const kvcf::AlleleCall& call : v.allele_calls) {
            const size_t k = std::find(columns.begin(), columns.end(), call.sample) - columns.begin();
            if (k < 2) record.carriers[call.allele] |= static_cast<uint8_t>(1 << k);
            else if (k < 6) record.parental[call.allele] = 1;
        }
        if (std::find(record.parental.begin(), record.parental.end(), 0) == record.parental.end()) continue;
        if (std::any_of(record.alleles.begin(), record.alleles.end(), [](const std::string& a) { return !is_acgt(a) || a.size() > MAX_ALLELE; })) {
            ++skipped[SKIP_ALLELES];
            continue;
        }
        const auto named = by_name.find(v.chrom);
        const int64_t pos = static_cast<int64_t>(v.pos) - 1, len = static_cast<int64_t>(record.alleles[0].size());
        const char* misfit = named == by_name.end() ? "no contig " : pos + len > g.length(named->second.first, named->second.second) ? "past the end of " : nullptr;
        if (!misfit && g.fetch(named->second.first, named->second.second, pos, pos + len) != record.alleles[0]) misfit = "REF differs from ";
        if (misfit) exit_error(vcf + ": line " + std::to_string(v.line_no) + " (" + v.chrom + ":" + std::to_string(v.pos) + "): " + misfit + v.chrom + " of " + source + " (child "
                               + child_.genome.name + (pair ? (slot ? ", hap2 VCF" : ", hap1 VCF") : "") + "); " + hint, Exit::input);
        std::tie(record.hap, record.contig) = named->second;
        record.start = pos;
        records.push_back(std::move(record));
    }
    return records;
}

void CandidateReader::split_record_(const Record& record, std::vector<Candidate>& out, Skips& skipped) const {
    const Genome& g = child_.find_vcf_genome();
    const OwnContig own = child_.find_own_contig(record.hap, record.contig);
    const std::string& native = record.alleles[0];
    const int64_t end = record.start + static_cast<int64_t>(native.size()), first = std::max<int64_t>(0, record.start - REPEAT_FLANK - 1);
    const std::string left = g.fetch(record.hap, record.contig, first, record.start), right = g.fetch(record.hap, record.contig, end, end + REPEAT_FLANK + 1);
    const std::string local = left + native + right;
    const int64_t shift = static_cast<int64_t>(left.size());
    const std::set<std::string> counters(record.alleles.begin(), record.alleles.end());
    // ------ Edits of each new allele against the other alleles, by slide range ------
    for (uint16_t ai = 0; ai < record.alleles.size(); ++ai) {
        if (record.parental[ai]) continue;
        const std::string& cand = record.alleles[ai];
        const std::string seq = left + cand + right;
        std::map<std::pair<int64_t, int64_t>, std::set<std::string>> spans;
        for (const std::string& counter : counters) {
            if (counter == cand) continue;
            for (Edit e : split_edits(cand, counter)) {
                if (std::max(e.a.size(), e.b.size()) >= max_len_) continue;
                e.p += shift;
                const auto [lo, hi] = find_slide_range(seq, e);
                if ((e.a.empty() || e.b.empty()) && (lo == 0 || hi == static_cast<int64_t>(seq.size()))) {
                    ++skipped[SKIP_REPEAT];
                    continue;
                }
                spans[{lo, hi}].insert(seq.substr(lo, e.p - lo) + e.b + seq.substr(e.p + e.a.size(), hi - e.p - static_cast<int64_t>(e.a.size())));
            }
        }
        if (spans.empty()) continue;
        // ------ Native offsets of candidate haplotype offsets ------
        std::vector<Edit> edits;
        std::vector<std::pair<int64_t, int64_t>> blocked;
        if (cand != native) {
            for (const Edit& e : split_edits(cand, native)) edits.push_back({shift + e.p, e.a, e.b});
            for (const Edit& e : edits) {
                if (e.a.empty() != e.b.empty()) blocked.push_back(find_slide_range(seq, e));
            }
            if (edits.empty()) edits.push_back({shift, cand, native}), blocked.emplace_back(shift, shift + static_cast<int64_t>(cand.size()));
        }
        const auto to_native = [&](int64_t x) -> std::optional<int64_t> {
            for (const auto& [lo, hi] : blocked) {
                if (lo <= x && x < hi) return std::nullopt;
            }
            int64_t y = x;
            for (const Edit& e : edits) {
                if (e.p + static_cast<int64_t>(e.a.size()) <= x) y += static_cast<int64_t>(e.b.size()) - static_cast<int64_t>(e.a.size());
            }
            return y;
        };
        uint32_t edit = 0;
        for (const auto& [range, others] : spans) {
            const auto lo = to_native(range.first - 1), hi = to_native(range.second);
            if (!lo || !hi) {
                ++skipped[SKIP_POSITION], ++edit;
                continue;
            }
            Candidate& c = out.emplace_back();
            c.child = id_, c.line = record.line, c.hap = record.hap, c.allele = ai, c.edit = edit++, c.contig = record.contig;
            c.pos = first + *lo + 1, c.end = first + *hi;
            c.ref = local.substr(c.pos - first, c.end - c.pos);
            c.alt = seq.substr(range.first, range.second - range.first);
            c.others.assign(others.begin(), others.end());
            c.carriers = record.carriers[ai];
            c.origin = c.carriers == 1 || c.carriers == 2 ? child_.origins[c.carriers - 1] : -1;
            c.offset = range.first - shift;
            c.snv = c.alt.size() == 1 && std::all_of(c.others.begin(), c.others.end(), [](const std::string& x) { return x.size() == 1; });
            if (own.first >= 0) c.strict[CHILD][own.first] = {own.second, c.pos, c.end, false};
        }
    }
}

// ------------------------------------------------ The filter ------------------------------------------------

static constexpr size_t MAX_BAMS = size_t{1} << (64 - BAM_FILE_SHIFT);

// The --panel haplotypes: the FASTA itself, or the FASTA files it lists
static std::vector<std::string> list_panel_haplotypes(const std::string& panel) {
    std::vector<std::string> haplotypes;
    GzChunkReader in(panel);
    std::string line;
    if (in.readLine(line) && line.starts_with('>')) return {panel};
    std::set<std::string> seen;
    do {
        line.erase(0, line.find_first_not_of(" \t\r"));
        line.erase(line.find_last_not_of(" \t\r") + 1);
        if (line.empty() || line[0] == '#') continue;
        std::error_code error;
        const std::string target = std::filesystem::canonical(line, error).string();
        if (error || !seen.insert(target).second) exit_error(panel + ": " + (error ? "no file " : "repeated haplotype ") + line, error ? Exit::io : Exit::input);
        haplotypes.push_back(line);
    } while (in.readLine(line));
    if (haplotypes.empty()) exit_error(panel + ": no panel haplotypes", Exit::input);
    return haplotypes;
}

static std::vector<Sample> list_people(const DenovoOpts& opts) {
    const table_reader::Family& family = opts.table.family;
    std::vector<std::string> names{family.pat, family.mat};
    names.insert(names.end(), family.children.begin(), family.children.end());
    std::vector<Sample> people;
    for (const std::string& name : names) {
        const table_reader::Row& row = *std::find_if(opts.table.rows.begin(), opts.table.rows.end(), [&](const table_reader::Row& r) { return r.sample == name; });
        const input_check::ReadSet reads = input_check::select_reads(row, input_check::Reads::hifi, opts.input);
        people.push_back(Sample{name, {}, reads.files, reads.bam ? ReadFormat::BAM : ReadFormat::FASTQ, {row.ctg1, row.ctg2}});
    }
    return people;
}

static std::vector<Sample> read_offspring(const DenovoOpts& opts) {
    std::vector<Sample> offspring;
    if (opts.offspring.empty()) return offspring;
    const table_reader::Family& family = opts.table.family;
    std::set<std::string> names;
    for (const table_reader::Row& row : opts.table.rows) names.insert(row.sample);
    table_reader::read_table(opts.offspring, {"sample", "parent", "ctg1", "ctg2"}, [&](const auto& field) {
        const auto cell = [&](const std::string& column) { return field(column) == "." ? std::string() : field(column); };
        table_reader::Row row{table_reader::read_sample_name(field("sample"), opts.offspring), {}, cell("ctg1"), cell("ctg2"), {}, cell("hifi"), cell("hifi_bam")};
        const std::string parent = gfa_name_check::normalize_name(field("parent"));
        if (!names.insert(row.sample).second) exit_error(opts.offspring + ": sample " + row.sample + " appears twice in it or in " + opts.input, Exit::input);
        if (!std::count(family.children.begin(), family.children.end(), parent)) exit_error(opts.offspring + ": the parent " + parent + " of " + row.sample + " is not a child row of " + opts.input, Exit::input);
        const input_check::ReadSet reads = input_check::select_reads(row, input_check::Reads::hifi, opts.offspring);
        offspring.push_back(Sample{row.sample, parent, reads.files, reads.bam ? ReadFormat::BAM : ReadFormat::FASTQ, {row.ctg1, row.ctg2}});
    }, {"sample", "parent", "ctg1", "ctg2", "hifi", "hifi_bam"});
    return offspring;
}

void DenovoFilter::check_inputs(const DenovoOpts& opts) {
    const table_reader::Family& family = opts.table.family;
    if (!family.has_roles()) exit_error(opts.input + ": give the pat, mat and child roles", Exit::input);
    const std::string children = std::to_string(family.children.size()) + " children, " + std::to_string(opts.vcfs.size()) + " --vcf";
    if (opts.vcfs.size() != family.children.size() && opts.vcfs.size() != 2 * family.children.size()) exit_error("--vcf: give each child of -i one VCF, or a hap1 and a hap2 VCF, in table order (" + children + ")", Exit::usage);
    if (!opts.vcf_genomes.empty() && opts.vcf_genomes.size() != opts.vcfs.size()) exit_error("--vcf_genome: give one for each --vcf, in the same order (" + std::to_string(opts.vcf_genomes.size()) + " for " + std::to_string(opts.vcfs.size()) + ")", Exit::usage);
    const std::vector<Sample> people = list_people(opts), offspring = read_offspring(opts);
    std::vector<std::string> files;
    for (const std::vector<Sample>* list : {&people, &offspring}) {
        const std::string& table = list == &people ? opts.input : opts.offspring;
        for (const Sample& s : *list) {
            if (s.files[0].empty() || s.files[1].empty()) exit_error(table + ": " + s.name + " needs ctg1 and ctg2, its assembly", Exit::input);
            if (list == &people && s.reads.empty()) exit_error(table + ": " + s.name + " needs hifi or hifi_bam, its reads", Exit::input);
            if (s.format == ReadFormat::BAM && s.reads.size() > MAX_BAMS) exit_error(table + ": " + s.name + ": at most " + std::to_string(MAX_BAMS) + " BAM files", Exit::input);
            for (const std::string& file : s.files) input_check::check_input_file(file);
            input_check::check_reads(table_reader::Row{s.name, {}, s.files[0], s.files[1]}, {{s.reads, s.format == ReadFormat::BAM}}, table);
            files.insert(files.end(), s.files.begin(), s.files.end());
            files.insert(files.end(), s.reads.begin(), s.reads.end());
        }
    }
    input_check::check_distinct_files(files, Exit::input);
    for (const std::string& file : opts.vcf_genomes) input_check::check_input_file(file);
    if (!opts.ref.empty()) input_check::check_fasta(opts.ref, "--ref");
    if (!opts.panel.empty()) {
        input_check::check_input_file(opts.panel);
        for (const std::string& file : list_panel_haplotypes(opts.panel)) input_check::check_fasta(file, "--panel");
    }
}

std::vector<std::string> DenovoFilter::list_input_files(const DenovoOpts& opts) {
    std::vector<std::string> files = opts.panel.empty() ? std::vector<std::string>() : list_panel_haplotypes(opts.panel);
    for (const std::vector<Sample>& list : {list_people(opts), read_offspring(opts)}) {
        for (const Sample& s : list) {
            files.insert(files.end(), s.files.begin(), s.files.end());
            for (const std::string& file : s.reads) {
                files.push_back(file);
                if (s.format == ReadFormat::BAM) files.push_back(input_check::find_bam_index(file));
            }
        }
    }
    return files;
}

DenovoFilter::DenovoFilter(const DenovoOpts& opts, const resume::Stages& stages)
    : opts_(opts), stages_(stages), pool_(opts.threads), indexes_(opts.indexes ? opts.indexes : std::clamp<size_t>(opts.threads / BUILD_THREADS, 1, DenovoOpts::AUTO_INDEXES)),
      names_{opts.table.family.pat, opts.table.family.mat}, people_(list_people(opts)), offspring_(read_offspring(opts))
{
    const table_reader::Family& family = opts_.table.family;
    input_check::note_unused_reads(opts_.table, {"hifi", "hifi_bam"}, "kinasm denovo");
    for (const std::string& file : opts_.vcfs) input_check::check_input_file(file);
    input_check::check_distinct_files(opts_.vcfs, Exit::usage);
    const size_t per = opts_.vcfs.size() / family.children.size();
    for (size_t k = 0; k < family.children.size(); ++k) {
        Child& child = children_.emplace_back();
        child.vcfs.assign(opts_.vcfs.begin() + k * per, opts_.vcfs.begin() + (k + 1) * per);
        if (!opts_.vcf_genomes.empty()) child.vcf_genomes.assign(opts_.vcf_genomes.begin() + k * per, opts_.vcf_genomes.begin() + (k + 1) * per);
        child.prefix = opts_.prefix + "." + family.children[k];
    }
}

void DenovoFilter::read_vcf_headers_() {
    const table_reader::Family& family = opts_.table.family;
    const std::regex clause("([A-Za-z0-9_]+)\\.hap([12]) (?:is )?from ([A-Za-z0-9_]+)");
    std::map<std::string, std::pair<std::string, std::string>> origins;
    for (size_t k = 0; k < children_.size(); ++k) {
        for (const std::string& vcf : children_[k].vcfs) {
            std::map<std::string, std::string> named;
            std::vector<std::string> columns;
            GzChunkReader in(vcf);
            for (std::string line; columns.empty() && in.readLine(line) && line.starts_with("#");) {
                if (line.back() == '\r') line.pop_back();
                if (line.starts_with("#CHROM")) {
                    columns = table_reader::split_fields(line, true);
                    columns.erase(columns.begin(), columns.begin() + std::min<size_t>(9, columns.size()));
                    if (columns.empty()) exit_error(vcf + ": no sample columns", Exit::input);
                }
                if (!line.starts_with("##INFO=<ID=MT,")) continue;
                for (std::sregex_iterator it(line.begin(), line.end(), clause), end; it != end; ++it) {
                    const std::string child = (*it)[1], hap = child + ".hap" + (*it)[2].str(), parent = (*it)[3];
                    if (!std::count(family.children.begin(), family.children.end(), child)) exit_error(vcf + ": the MT header names " + hap + ", but " + child + " is no child of " + opts_.input, Exit::input);
                    if (parent != family.pat && parent != family.mat) exit_error(vcf + ": " + hap + " is from " + parent + ", not from pat " + family.pat + " or mat " + family.mat + " of " + opts_.input, Exit::input);
                    if (!named.emplace(hap, parent).second) exit_error(vcf + ": the MT header names " + hap + " twice", Exit::input);
                }
            }
            for (const auto& [hap, parent] : named) {
                const std::string child = hap.substr(0, hap.size() - 5), other = child + (hap.back() == '1' ? ".hap2" : ".hap1");
                const auto pair = named.find(other);
                if (pair == named.end() || pair->second == parent) exit_error(vcf + ": the MT header needs " + child + ".hap1 and " + child + ".hap2 from different parents", Exit::input);
                const auto [it, added] = origins.emplace(hap, std::make_pair(parent, vcf));
                if (!added && it->second.first != parent) exit_error(vcf + ": " + hap + " is from " + parent + ", but " + it->second.second + " says from " + it->second.first, Exit::input);
            }
            for (const std::string& person : {family.children[k], family.pat, family.mat}) {
                for (const char* hap : {".hap1", ".hap2"}) {
                    if (!std::count(columns.begin(), columns.end(), person + hap)) exit_error(vcf + ": no sample column " + person + hap, Exit::input);
                }
            }
            for (const std::string& column : columns) {
                const bool hap = column.ends_with(".hap1") || column.ends_with(".hap2");
                const std::string sample = hap ? column.substr(0, column.size() - 5) : column;
                if (!opts_.table.has_sample(sample)) exit_error(vcf + ": sample column " + column + " is no sample of " + opts_.input, Exit::input);
            }
        }
    }
    for (size_t k = 0; k < children_.size(); ++k) {
        for (int h = 0; h < 2; ++h) {
            const auto origin = origins.find(family.children[k] + ".hap" + std::to_string(h + 1));
            if (origin != origins.end()) children_[k].origins[h] = origin->second.first == family.pat ? 0 : 1;
        }
    }
}

void DenovoFilter::load_genomes_() {
    stage_stream() << "Loading the trio's assemblies ...\n";
    for (int p = 0; p < 2; ++p) parents_[p] = Genome(people_[p], pool_, true);
    for (size_t k = 0; k < children_.size(); ++k) {
        Child& child = children_[k];
        child.genome = Genome(people_[PARENTS + k], pool_, true);
        if (child.vcf_genomes.empty()) continue;
        child.source.emplace(Sample{child.genome.name, {}, {}, ReadFormat::FASTQ, {child.vcf_genomes[0], child.vcf_genomes.size() > 1 ? child.vcf_genomes[1] : std::string()}}, pool_, false);
        match_own_contigs_(child);
    }
}

void DenovoFilter::match_own_contigs_(Child& child) {
    std::unordered_multimap<uint64_t, OwnContig> by_hash;
    const auto hash = [](const Genome::Contig& contig) { return std::hash<std::string>{}(contig.seq) ^ static_cast<uint64_t>(contig.length) * 0x9e3779b97f4a7c15ULL; };
    for (int8_t h = 0; h < 2; ++h) {
        for (uint32_t k = 0; k < child.genome.contigs[h].size(); ++k) by_hash.emplace(hash(child.genome.contigs[h][k]), OwnContig{h, k});
    }
    size_t same = 0, total = 0;
    for (int h = 0; h < 2; ++h) {
        for (const Genome::Contig& contig : child.source->contigs[h]) {
            OwnContig found{-1, 0};
            int matches = 0;
            for (auto [it, end] = by_hash.equal_range(hash(contig)); it != end; ++it) {
                const auto [own_hap, own] = it->second;
                if ((child.vcfs.size() == 1 || own_hap == h) && child.genome.contigs[own_hap][own].seq == contig.seq) found = it->second, ++matches;
            }
            child.own[h].push_back(matches == 1 ? found : OwnContig{-1, 0});
            same += matches == 1, ++total;
        }
    }
    log_stream() << "  - " << child.genome.name << ": " << same << " of " << total << " --vcf_genome contigs are " << child.genome.name << "'s own contigs; candidates on the others are placed\n";
}

// The stages after the latest finished one run, each on the state before it; only the place stage and the latest one stay, after the final stage only it
void DenovoFilter::run(const std::string& command_line) {
    const std::vector<StageInputs> list = list_stages_();
    const auto keep_until = [&](size_t end) {  // keep the place stage and the last stage before end; after the final stage only that one
        std::vector<std::string> kept;
        if (end > 0 && end < list.size()) kept.push_back(list[0].key);
        if (end > 0) kept.push_back(list[end - 1].key);
        resume::Stages::remove_stages(list.back().key, STAGES, kept);
    };
    std::vector<resume::Stage> checked(list.size());
    size_t next = list.size();
    do {
        --next;
        checked[next] = stages_.check(list[next].key, list[next].inputs, list[next].args);
    } while (next > 0 && !checked[next].reused);
    if (checked.back().reused) return;
    next += checked[next].reused;  // the first stage to run
    keep_until(next);
    read_vcf_headers_();
    load_genomes_();

    std::vector<std::function<void()>> steps{
        [&] { read_candidates_(); place_candidates_(); },
        [&] { check_assemblies_(); count_child_reads_(); apply_child_rules_(); },
        [&] { find_copies_(); },
        [&] { count_parent_reads_(); apply_parent_rules_(); }};
    const size_t parent_steps = steps.size();
    steps.push_back([&] { if (!opts_.panel.empty()) screen_panel_(); label_calls_(); });
    for (size_t j = 0; j < offspring_.size(); ++j) steps.push_back([this, j] { check_offspring_(j); });
    steps.push_back([&] { write_calls_(command_line); });
    std::vector<std::string> calls;
    for (const Child& child : children_) {
        for (const char* suffix : {".denovo.vcf.gz", ".denovo.tsv", ".denovo.html", ".denovo.fa", ".denovo.fa.fai", ".denovo.bam", ".denovo.bam.bai"}) calls.push_back(child.prefix + suffix);
    }
    for (size_t k = next; k < steps.size(); ++k) {
        if (k == std::max(next, parent_steps)) {
            for (Genome& parent : parents_) parent.free_seqs();
            malloc_trim(0);
        }
        if (k == next && k > 0) load_state_(list[k - 1].key);
        const bool last = k + 1 == steps.size();
        const std::vector<std::string> outputs = last ? calls : std::vector<std::string>{list[k].key + ".state"};
        stages_.start(checked[k], outputs);
        scratch_ = list[k].key + ".tmp/";
        steps[k]();
        if (k > 0 && !last) keep_survivors_();
        if (!last) save_state_(outputs[0], k == 0);
        stages_.finish(checked[k], outputs);
        keep_until(k + 1);
    }
}

std::vector<uint32_t> DenovoFilter::list_survivors_(int64_t child) const {
    std::vector<uint32_t> list;
    for (uint32_t i = 0; i < cands_.size(); ++i) {
        if (cands_[i].alive() && (child < 0 || cands_[i].child == child)) list.push_back(i);
    }
    return list;
}

const Genome& DenovoFilter::find_genome_(const Candidate& c, Role role) const { return role == CHILD ? children_[c.child].genome : parents_[role - FATHER]; }

int DenovoFilter::find_first_hap_(const Candidate& c) const { return std::max<int>(0, children_[c.child].find_own_contig(c.hap, c.contig).first); }

size_t DenovoFilter::count_builds_(size_t jobs, size_t cap) const { return std::min({jobs, cap, std::max<size_t>(1, pool_.thread_count() / BUILD_THREADS)}); }

std::unique_ptr<MmIndex> DenovoFilter::build_index_(const IndexJob& job, int threads) {
    if (job.genome == nullptr) return std::make_unique<MmIndex>(job.fasta, job.preset, opts_.max_copies, pool_, threads);
    const std::string file = scratch_ + std::to_string(fastas_++) + ".fa";
    const std::string fasta = job.genome->write_fasta(job.haps, file);
    std::unique_ptr<MmIndex> index = std::make_unique<MmIndex>(fasta, job.preset, opts_.max_copies, pool_, threads);
    if (fasta == file) std::filesystem::remove(file);
    return index;
}

void DenovoFilter::for_each_index_(const std::vector<IndexJob>& jobs, size_t cap, const std::function<void(const IndexJob&, const MmIndex&)>& work) {
    const size_t n = count_builds_(jobs.size(), cap);
    for (size_t from = 0; from < jobs.size(); from += n) {
        const size_t m = std::min(jobs.size(), from + n) - from;
        std::vector<std::future<std::unique_ptr<MmIndex>>> builds;
        for (size_t k = from; k < from + m; ++k) builds.push_back(std::async(std::launch::async, &DenovoFilter::build_index_, this, std::cref(jobs[k]), static_cast<int>(pool_.thread_count() / m)));
        std::vector<std::unique_ptr<MmIndex>> indexes;
        for (std::future<std::unique_ptr<MmIndex>>& build : builds) indexes.push_back(build.get());
        for (size_t k = 0; k < indexes.size(); ++k) {
            work(jobs[from + k], *indexes[k]);
            indexes[k].reset();
            malloc_trim(0);
        }
    }
}

void DenovoFilter::read_candidates_() {
    for (uint32_t k = 0; k < children_.size(); ++k) {
        const std::vector<std::string>& vcfs = children_[k].vcfs;
        stage_stream() << "Reading the new alleles of " << children_[k].genome.name << " from " << vcfs[0] << (vcfs.size() > 1 ? " and " + vcfs[1] : "") << " ...\n";
        const size_t before = cands_.size();
        CandidateReader(children_[k], k, names_, opts_.max_len, pool_).read(cands_, bubbles_, children_[k].skipped);
        log_stream() << "  - Candidates: " << cands_.size() - before << "\n";
    }
}

// ------------------------------------------------ Placement ------------------------------------------------

void DenovoFilter::place_candidates_() {
    placer_.emplace(children_, cands_, bubbles_, opts_);
    if (cands_.empty()) return;
    stage_stream() << "Placing the candidates on the child's other haplotype and the parents" << (opts_.ref.empty() ? "" : ", and on the reference") << " ...\n";
    std::vector<IndexJob> jobs;
    for (size_t k = 0; k < children_.size(); ++k) {
        for (int h = 0; h < 2; ++h) {
            if (!placer_->list_windows(static_cast<int64_t>(k), h, false).empty()) jobs.push_back({&children_[k].genome, {h}, STRICT, {}, CHILD, static_cast<int64_t>(k)});
        }
    }
    for (Role role : {FATHER, MOTHER}) {
        for (int h = 0; h < 2; ++h) jobs.push_back({&parents_[role - FATHER], {h}, STRICT, {}, role, -1});
    }
    if (!opts_.ref.empty()) jobs.push_back({nullptr, {}, STRICT, opts_.ref});
    for_each_index_(jobs, indexes_, [&](const IndexJob& job, const MmIndex& index) {
        if (job.genome == nullptr) {
            const std::vector<Place> places = placer_->place(index, placer_->list_windows(-1, -1, false), pool_);
            for (uint32_t i = 0; i < cands_.size(); ++i) cands_[i].reference.locus = places[i].locus;
            project_reference_(index);
            return;
        }
        const int h = job.haps[0];
        const std::vector<Place> places = placer_->place(index, placer_->list_windows(job.child, job.role == CHILD ? h : -1, false), pool_);
        for (uint32_t i = 0; i < cands_.size(); ++i) {
            if (places[i].locus.placed()) cands_[i].strict[job.role][h] = places[i].locus;
        }
    });
}

void DenovoFilter::project_reference_(const MmIndex& index) {
    for (uint32_t t = 0; t < index.idx->n_seq; ++t) reference_.emplace_back(index.idx->seq[t].name, index.idx->seq[t].len);
    pool_.parallel_for(cands_.size(), [&](size_t i) {
        Candidate& c = cands_[i];
        auto& call = c.reference;
        const Locus& p = call.locus;
        if (!p.placed()) return;
        const auto bases = [&](int64_t lo, int64_t hi) { return index.fetch(p.contig, lo, hi); };
        const std::string ref = bases(p.start, p.end), alt = p.rev ? revcomp(c.alt) : c.alt;
        call.allele = p.rev ? revcomp(ref) : ref;
        std::vector<std::string> alleles{ref, alt};
        int64_t start = p.start;
        if (ref == alt) call.filter = 1 << REFERENCE_HAS_NEW;
        else if (std::none_of(c.others.begin(), c.others.end(), [&](const std::string& x) { return (p.rev ? revcomp(x) : x) == ref; })) call.filter = 1 << REFERENCE_THIRD;
        else start = normalize_alleles(start, alleles, bases);
        if (pad_alleles(start, alleles, bases)) {
            call.pos = start + 1, call.ref = alleles[0], call.alt = alleles[1];
        } else {
            call.pos = p.start + 1, call.ref = ref.empty() ? "-" : ref, call.alt = alt.empty() ? "-" : alt;
            if (!call.filter) call.filter = 1 << REFERENCE_CONTIG_EDGE;
        }
        if (call.filter) return;
        const std::string& chrom = reference_[p.contig].first;
        if (call.ref.size() != 1 || call.alt.size() != 1) {
            call.event = chrom + ":" + std::to_string(call.pos) + ":" + call.ref + ">" + call.alt;
            return;
        }
        int64_t lo = call.pos - 1, hi = call.pos - 1;
        while (lo > 0 && bases(lo - 1, lo) == call.ref) --lo;
        while (bases(hi + 1, hi + 2) == call.ref) ++hi;
        call.event = chrom + ":" + std::to_string(lo) + "-" + std::to_string(hi + 1) + ":" + call.ref + ">" + call.alt;
    });
}

// ------------------------------------------------ Assemblies ------------------------------------------------

// The allele typer of each candidate left, empty for the others
void DenovoFilter::build_typers_() {
    typers_.assign(cands_.size(), AlleleTyper());
    pool_.parallel_for(cands_.size(), [&](size_t i) {
        const Candidate& c = cands_[i];
        if (!c.alive()) return;
        const std::string& ref = c.reference.allele;
        const bool new_counter = c.reference.locus.placed() && ref != c.alt && std::find(c.others.begin(), c.others.end(), ref) == c.others.end();
        typers_[i] = AlleleTyper(fetch_context(children_[c.child].find_vcf_genome(), c, bubbles_[c.bubble], CONTEXT_FLANK), c.others, new_counter ? std::optional<std::string>(ref) : std::nullopt);
    });
}

void DenovoFilter::check_assemblies_() {
    stage_stream() << "Reading the trio's assemblies at the candidates ...\n";
    build_typers_();
    pool_.parallel_for(cands_.size(), [&](size_t i) {
        Candidate& c = cands_[i];
        const Bubble& b = bubbles_[c.bubble];
        bool fast = false;
        for (Role role : {FATHER, MOTHER}) {
            for (int h = 0; h < 2 && c.snv && b.ref.size() == 1 && b.alt.size() == 1; ++h) {
                const Locus& p = c.strict[role][h];
                if (!p.placed() || p.end != p.start + 1) continue;
                const std::string base = find_genome_(c, role).fetch(h, p.contig, p.start, p.end);
                fast |= (p.rev ? revcomp(base) : base) == c.alt;
            }
        }
        std::array<std::array<char, 2>, 3> labels{};
        for (Role role : {CHILD, FATHER, MOTHER}) {
            for (int h = 0; h < 2 && !fast; ++h) labels[role][h] = type_assembly(find_genome_(c, role), h, c.strict[role][h], typers_[i], role == CHILD ? TRIO : TRIO_LENIENT, opts_.read_pad);
        }
        const auto parents_with = [&](char label) { return std::count(labels[FATHER].begin(), labels[FATHER].end(), label) + std::count(labels[MOTHER].begin(), labels[MOTHER].end(), label); };
        c.four_counter = !fast && parents_with('r') == 4;
        c.positive = {labels[CHILD][0] == 'v', labels[CHILD][1] == 'v'};
        c.status = fast || parents_with('v') > 0 ? PARENT_ASSEMBLY_SHARED : typers_[i].probes.empty() ? NO_CONTEXT : PASS;
        if (!c.alive()) typers_[i] = AlleleTyper();
    });
    log_stream() << "  - Left for the reads: " << list_survivors_(-1).size() << "\n";
}

// ------------------------------------------------ Reads ------------------------------------------------

static void check_read_loci(size_t count, const std::string& sample, const std::string& child, const Candidate& c) {
    if (count <= READ_LOCI) return;
    exit_error(sample + ": candidate " + c.id() + " of " + child + " has " + std::to_string(count) + " places to count reads at, more than " + std::to_string(READ_LOCI) + "; lower --max_copies", Exit::usage);
}

void DenovoFilter::count_reads_(const Genome& person, Role role, const MmIndex* index, const std::vector<uint32_t>& list) {
    stage_stream() << "Counting the reads of " << person.name << " at the candidates left" << (role == CHILD ? "" : " and their copies") << " ...\n";
    const int64_t pad = opts_.read_pad;
    ReadCounter counter(typers_, pad, static_cast<uint32_t>(person.contigs[0].size() + person.contigs[1].size()), pool_);
    for (uint32_t i : list) {
        const Candidate& c = cands_[i];
        const int first = find_first_hap_(c);
        const auto add = [&](int h, const Locus& locus, uint16_t read_locus) {
            counter.add_site(person.target(h, locus.contig), std::max<int64_t>(0, locus.start - pad), std::min(person.length(h, locus.contig), locus.end + pad), i, read_locus, locus.rev, TRIO);
        };
        for (int h = 0; h < 2; ++h) {
            if (c.strict[role][h].placed()) add(h, c.strict[role][h], static_cast<uint16_t>(role == CHILD ? h != first : h));
        }
        if (role != CHILD) check_read_loci(COPY_RANK + c.copies[role - FATHER][0].size() + c.copies[role - FATHER][1].size(), person.name, children_[c.child].genome.name, c);
        size_t rank = COPY_RANK;
        for (int h = 0; h < 2 && role != CHILD; ++h) {
            for (const Locus& copy : c.copies[role - FATHER][h]) add(h, copy, static_cast<uint16_t>(rank++));
        }
    }
    counter.finalise();
    const std::vector<std::vector<Observation>> found = index ? counter.count_fastq(person.reads, *index) : counter.count_bam(person, SKIP_FLAGS);
    for (uint32_t i : list) {
        Candidate& c = cands_[i];
        const int first = find_first_hap_(c);
        const std::vector<Observation>& reads = found[i];
        const uint16_t who = static_cast<uint16_t>(role == CHILD ? PARENTS + c.child : role - FATHER);
        for (size_t k = 0; k < reads.size(); ++k) {
            const Observation& o = reads[k];
            if (k > 0 && reads[k - 1].name == o.name) continue;
            c.used.push_back({o.name, o.serial, who, o.label, o.read_locus >= COPY_RANK ? ReadSource::COPY : ReadSource::SITE});
            if (o.label == 'u') continue;
            if (o.read_locus >= COPY_RANK) {
                c.copy_v[role - FATHER] += o.label == 'v';
                continue;
            }
            ++(o.label == 'v' ? c.reads[role].v : c.reads[role].r);
            if (role != CHILD) continue;
            Counts& hap = c.hap_reads[o.read_locus ? 1 - first : first];
            ++(o.label == 'v' ? hap.v : hap.r);
        }
    }
}

void DenovoFilter::count_child_reads_() {
    std::vector<IndexJob> jobs;
    for (size_t k = 0; k < children_.size(); ++k) {
        const std::vector<uint32_t> list = list_survivors_(static_cast<int64_t>(k));
        if (list.empty()) continue;
        if (children_[k].genome.format == ReadFormat::BAM) count_reads_(children_[k].genome, CHILD, nullptr, list);
        else jobs.push_back({&children_[k].genome, {0, 1}, READS, {}, CHILD, static_cast<int64_t>(k)});
    }
    for_each_index_(jobs, indexes_, [&](const IndexJob& job, const MmIndex& index) { count_reads_(*job.genome, CHILD, &index, list_survivors_(job.child)); });
}

void DenovoFilter::apply_child_rules_() {
    const DenovoReads &child = opts_.child_reads, &indel = opts_.child_indel;
    for (uint32_t i : list_survivors_(-1)) {
        Candidate& c = cands_[i];
        const Counts& n = c.reads[CHILD];
        if (n.v < child.reads || n.v < (n.v + n.r) * child.vaf) {
            c.status = CHILD_SUPPORT;
            continue;
        }
        bool ok = c.snv && compute_log_bf(n.v, n.v + n.r) >= opts_.min_odds && (c.positive[0] || c.positive[1] || n.v >= opts_.child_snv);
        for (int h = 0; h < 2; ++h) {
            const uint32_t hv = c.hap_reads[h].v, hr = c.hap_reads[h].r;
            if (!c.positive[h]) continue;
            if (c.snv) ok |= hv >= child.reads && compute_log_bf(hv, hv + hr) >= opts_.min_odds;
            else ok |= hv >= indel.reads && hv + hr >= indel.depth && hv >= indel.vaf * (hv + hr);
        }
        if (!ok) c.status = CHILD_HAPLOTYPE;
    }
    log_stream() << "  - Left after the children's reads: " << list_survivors_(-1).size() << "\n";
}

void DenovoFilter::find_copies_() {
    const std::vector<uint32_t> list = list_survivors_(-1);
    if (list.empty()) return;
    stage_stream() << "Looking for other copies of the candidates left on the parents' haplotypes ...\n";
    std::vector<IndexJob> jobs;
    for (Role role : {FATHER, MOTHER}) {
        for (int h = 0; h < 2; ++h) jobs.push_back({&parents_[role - FATHER], {h}, RELAXED, {}, role, -1});
    }
    for_each_index_(jobs, indexes_, [&](const IndexJob& job, const MmIndex& index) {
        const int p = job.role - FATHER, h = job.haps[0];
        const std::vector<Copies> copies = placer_->place_copies(index, list, 0.0, pool_);
        for (uint32_t i : list) {
            for (const Place& copy : copies[i].list) cands_[i].copies[p][h].push_back(copy.region);
            cands_[i].saturated |= static_cast<uint8_t>(copies[i].saturated << (2 * p + h));
        }
    });
}

void DenovoFilter::count_parent_reads_() {
    const std::vector<uint32_t> list = list_survivors_(-1);
    if (list.empty()) return;
    std::vector<IndexJob> jobs;
    for (Role role : {FATHER, MOTHER}) {
        const bool sites = std::any_of(list.begin(), list.end(), [&](uint32_t i) {
            const Candidate& c = cands_[i];
            return c.strict[role][0].placed() || c.strict[role][1].placed() || !c.copies[role - FATHER][0].empty() || !c.copies[role - FATHER][1].empty();
        });
        if (!sites) continue;
        if (parents_[role - FATHER].format == ReadFormat::BAM) count_reads_(parents_[role - FATHER], role, nullptr, list);
        else jobs.push_back({&parents_[role - FATHER], {0, 1}, READS, {}, role, -1});
    }
    for_each_index_(jobs, indexes_, [&](const IndexJob& job, const MmIndex& index) { count_reads_(*job.genome, job.role, &index, list); });
}

void DenovoFilter::apply_parent_rules_() {
    const DenovoReads& parent = opts_.parent_reads;
    for (uint32_t i : list_survivors_(-1)) {
        Candidate& c = cands_[i];
        for (int p = 0; p < 2 && c.alive(); ++p) {
            const std::array<Status, 5>& rules = PARENT_RULES[p];
            const std::array<Locus, 2>& strict = c.strict[FATHER + p];
            const uint32_t placed = strict[0].placed() + strict[1].placed();
            const uint32_t missing = (!strict[0].placed() && c.copies[p][0].empty()) + (!strict[1].placed() && c.copies[p][1].empty());
            const uint32_t v = c.reads[FATHER + p].v + c.copy_v[p], r = c.reads[FATHER + p].r;
            if (c.saturated >> (2 * p) & 3) c.status = rules[0];
            else if (!placed) c.status = rules[1];
            else if (r < parent.others) c.status = rules[2];
            else if (c.snv && v && !(c.four_counter && v <= parent.reads && v <= parent.vaf * (v + r))) c.status = rules[3];
            else if (!c.snv && (v || !(c.four_counter || placed + missing == 2))) c.status = rules[4];
        }
    }
    log_stream() << "  - Passing the trio rules: " << list_survivors_(-1).size() << "\n";
}

// ------------------------------------------------ Offspring ------------------------------------------------

static std::pair<uint32_t, uint32_t> count_votes(std::span<const Observation> observations, const std::vector<int>& read_loci) {
    std::map<uint64_t, uint8_t> votes;
    for (const Observation& o : observations) {
        if (o.label != 'u' && std::count(read_loci.begin(), read_loci.end(), static_cast<int>(o.read_locus))) votes[o.name] |= o.label == 'v' ? 1 : 2;
    }
    uint32_t v = 0, r = 0;
    for (const auto& [name, vote] : votes) v += vote == 1, r += vote == 2;
    return {v, r};
}

static Transmission genotype_offspring(const std::array<Placed, 2>& placed, std::span<const Observation> observations, bool reads, const DenovoOpts& opts) {
    const DenovoReads &carrier = opts.carrier_reads, &noncarrier = opts.noncarrier_reads;
    bool paralog = false, single = true, assembled = false;
    for (const Placed& p : placed) {
        for (const Placed::Other& copy : p.copies) paralog |= copy.allele == 'v';
        single &= !p.saturated && p.copies.size() <= (p.unique.placed() ? 0u : 1u);
        assembled |= p.allele == 'v' && count_votes(observations, {p.read_locus}).first >= carrier.reads;
    }
    bool counted = reads && (placed[0].read_locus >= 0 || placed[1].read_locus >= 0);
    std::pair<uint32_t, uint32_t> support = count_votes(observations, {placed[0].read_locus, placed[1].read_locus});
    char status = 'u';
    if (counted) {
        const auto [v, r] = support;
        if (v + r >= carrier.depth && v >= carrier.reads && v >= carrier.vaf * (v + r) && compute_log_bf(v, v + r) >= opts.min_odds) status = 't';
        else if (v == 0 && r >= noncarrier.depth) status = 'n';
    }
    if (status == 't' && (paralog || !(single || assembled))) status = 'u';
    if (status != 't') {
        // ------ Not carried at the unique places nor at any copy ------
        bool ok = reads && !placed[0].saturated && !placed[1].saturated;
        std::vector<int> everywhere{placed[0].read_locus, placed[1].read_locus}, chosen_all;
        std::array<std::vector<int>, 2> chosen;
        for (int h = 0; h < 2 && ok; ++h) {
            const Placed& p = placed[h];
            ok &= p.allele == (p.unique.placed() ? 'r' : 'u');
            for (const Placed::Other& copy : p.copies) everywhere.push_back(copy.read_locus);
            if (p.unique.placed()) {
                chosen[h] = {p.read_locus};
                for (const Placed::Other& copy : p.copies) ok &= copy.allele != 'v';
            } else {
                ok &= !p.copies.empty();
                for (const Placed::Other& copy : p.copies) ok &= copy.allele == 'r', chosen[h].push_back(copy.read_locus);
            }
            chosen_all.insert(chosen_all.end(), chosen[h].begin(), chosen[h].end());
        }
        ok = ok && count_votes(observations, everywhere).first == 0 && count_votes(observations, chosen_all).second >= noncarrier.depth
             && count_votes(observations, chosen[0]).second >= noncarrier.hap_depth && count_votes(observations, chosen[1]).second >= noncarrier.hap_depth;
        if (ok) support = count_votes(observations, chosen_all), counted = true, status = 'n';
        else if (status == 'n') status = 'u';
    }
    if (!reads) status = placed[0].allele == 'v' || placed[1].allele == 'v' ? 't' : placed[0].allele == 'r' && placed[1].allele == 'r' ? 'n' : 'u';
    return {status, support.first, support.first + support.second, counted};
}

static void list_offspring_reads(const std::array<Placed, 2>& placed, std::span<const Observation> observations, uint16_t person, std::vector<UsedRead>& used) {
    for (size_t i = 0, j = 0; i < observations.size(); i = j) {
        std::array<bool, 2> seen{};
        std::array<uint8_t, 2> votes{};
        for (j = i; j < observations.size() && observations[j].name == observations[i].name; ++j) {
            const Observation& o = observations[j];
            const int origin = o.read_locus == placed[0].read_locus || o.read_locus == placed[1].read_locus ? 0 : 1;
            seen[origin] = true;
            votes[origin] |= o.label == 'v' ? 1 : o.label == 'r' ? 2 : 0;
        }
        const int origin = seen[0] ? 0 : 1;
        const char label = votes[origin] == 1 ? 'v' : votes[origin] == 2 ? 'r' : 'u';
        used.push_back({observations[i].name, observations[i].serial, person, label, origin ? ReadSource::COPY : ReadSource::SITE});
    }
}

void DenovoFilter::check_offspring_(size_t id) {
    const Sample& sample = offspring_[id];
    const int64_t child = std::find_if(children_.begin(), children_.end(), [&](const Child& x) { return x.genome.name == sample.parent; }) - children_.begin();
    const std::vector<uint32_t> calls = list_survivors_(child);
    if (calls.empty()) return;
    stage_stream() << "Checking the calls of " << sample.parent << " in offspring " << sample.name << " ...\n";
    const Genome offspring(sample, pool_, true);
    const std::vector<uint32_t> windows = placer_->list_windows(child, -1, true);
    const bool reads = !offspring.reads.empty();
    // ------ Place the calls on each offspring haplotype ------
    std::vector<std::array<Placed, 2>> placed(calls.size());
    std::vector<std::vector<Locus>> read_loci(calls.size());
    std::vector<std::vector<Observation>> found(cands_.size());
    const std::vector<IndexJob> jobs{{&offspring, {0}, STRICT, {}}, {&offspring, {1}, STRICT, {}}, {&offspring, {0}, RELAXED, {}}, {&offspring, {1}, RELAXED, {}}};
    const size_t cap = std::min(OFFSPRING_INDEXES, indexes_);
    for_each_index_(jobs, cap, [&](const IndexJob& job, const MmIndex& index) {
        const int h = job.haps[0];
        if (job.preset == STRICT) {
            const std::vector<Place> places = placer_->place(index, windows, pool_);
            pool_.parallel_for(calls.size(), [&](size_t k) {
                Placed& p = placed[k][h];
                p.unique = places[calls[k]].locus;
                p.allele = type_assembly(offspring, h, p.unique, typers_[calls[k]], OFFSPRING, opts_.read_pad);
            });
            return;
        }
        // ------ Read loci of a call ------
        const std::vector<Copies> copies = placer_->place_copies(index, calls, opts_.copy_ident, pool_);
        pool_.parallel_for(calls.size(), [&](size_t k) {
            Placed& p = placed[k][h];
            const auto add_read_locus = [&](Locus locus) {
                locus.contig = offspring.target(h, locus.contig);
                read_loci[k].push_back(locus);
                return static_cast<int>(read_loci[k].size()) - 1;
            };
            p.saturated = copies[calls[k]].saturated;
            if (p.unique.placed()) p.read_locus = add_read_locus(p.unique);
            for (const Place& copy : copies[calls[k]].list) {
                const Locus& region = copy.region;
                const int64_t lo = std::max(region.start, p.unique.start), hi = std::min(region.end, p.unique.end);
                if (p.unique.placed() && region.contig == p.unique.contig && (lo < hi || (lo == hi && (region.start == region.end || p.unique.start == p.unique.end)))) continue;
                const auto seen = std::find_if(p.copies.begin(), p.copies.end(), [&](const Placed::Other& x) { return x.region == region; });
                p.copies.push_back({region, type_assembly(offspring, h, copy.locus, typers_[calls[k]], OFFSPRING, opts_.read_pad), seen == p.copies.end() ? add_read_locus(region) : seen->read_locus});
            }
        });
    });
    // ------ Offspring reads at the read loci ------
    if (reads && std::any_of(read_loci.begin(), read_loci.end(), [](const std::vector<Locus>& loci) { return !loci.empty(); })) {
        ReadCounter counter(typers_, opts_.read_pad, static_cast<uint32_t>(offspring.contigs[0].size() + offspring.contigs[1].size()), pool_);
        for (uint32_t k = 0; k < calls.size(); ++k) {
            check_read_loci(read_loci[k].size(), sample.name, sample.parent, cands_[calls[k]]);
            for (size_t n = 0; n < read_loci[k].size(); ++n) counter.add_site(read_loci[k][n].contig, read_loci[k][n].start, read_loci[k][n].end, calls[k], static_cast<uint16_t>(n), read_loci[k][n].rev, OFFSPRING);
        }
        counter.finalise();
        if (offspring.format == ReadFormat::BAM) found = counter.count_bam(offspring, SKIP_FLAGS | BAM_FQCFAIL);
        else for_each_index_({{&offspring, {0, 1}, READS, {}}}, cap, [&](const IndexJob&, const MmIndex& index) { found = counter.count_fastq(offspring.reads, index); });
    }
    const uint16_t who = static_cast<uint16_t>(PARENTS + children_.size() + id);
    for (uint32_t k = 0; k < calls.size(); ++k) {
        Candidate& c = cands_[calls[k]];
        c.offspring.push_back(genotype_offspring(placed[k], found[calls[k]], reads, opts_));
        list_offspring_reads(placed[k], found[calls[k]], who, c.used);
    }
}

// ------------------------------------------------ Calls ------------------------------------------------

void DenovoFilter::screen_panel_() {
    const std::vector<std::string> haplotypes = list_panel_haplotypes(opts_.panel);
    const std::vector<uint32_t> calls = list_survivors_(-1);
    if (calls.empty()) return;
    stage_stream() << "Looking for the new alleles in " << haplotypes.size() << " panel haplotypes ...\n";
    const std::vector<uint32_t> windows = placer_->list_windows(-1, -1, true);
    std::vector<std::string> alleles(cands_.size());
    for (uint32_t i : calls) {
        const Context context = fetch_context(children_[cands_[i].child].find_vcf_genome(), cands_[i], bubbles_[cands_[i].bubble], EXACT_FLANK);
        if (context.start >= EXACT_FLANK && static_cast<int64_t>(context.seq.size()) - context.end >= EXACT_FLANK) alleles[i] = context.seq.substr(context.start - EXACT_FLANK, context.end - context.start + 2 * EXACT_FLANK);
        if (!is_acgt(alleles[i])) alleles[i].clear();
    }
    const size_t workers = count_builds_(haplotypes.size(), indexes_);
    const int threads = static_cast<int>(pool_.thread_count() / workers);
    std::vector<std::vector<std::array<uint32_t, 2>>> counts(workers, std::vector<std::array<uint32_t, 2>>(calls.size()));
    std::atomic<size_t> next{0};
    ProgressTracker tracker(haplotypes.size(), 10);
    const auto screen = [&](size_t w) {
        ThreadPool pool(threads);
        for (size_t k = next++; k < haplotypes.size(); k = next++) {
            {
                const MmIndex index(haplotypes[k], STRICT, opts_.max_copies, pool, threads);
                const std::vector<Place> places = placer_->place(index, windows, pool);
                for (size_t n = 0; n < calls.size(); ++n) {
                    const auto& [p, region] = places[calls[n]];
                    if (!p.placed()) continue;
                    ++counts[w][n][1];
                    if (alleles[calls[n]].empty() || p.start - EXACT_FLANK < region.start || p.end + EXACT_FLANK > region.end) continue;
                    const std::string seq = index.fetch(p.contig, p.start - EXACT_FLANK, p.end + EXACT_FLANK);
                    counts[w][n][0] += (p.rev ? revcomp(seq) : seq) == alleles[calls[n]];
                }
            }
            malloc_trim(0);
            tracker.hit();
        }
    };
    std::vector<std::future<void>> running;
    for (size_t w = 0; w < workers; ++w) running.push_back(std::async(std::launch::async, screen, w));
    for (std::future<void>& worker : running) worker.get();
    tracker.finish();
    for (const std::vector<std::array<uint32_t, 2>>& count : counts) {
        for (size_t n = 0; n < calls.size(); ++n) cands_[calls[n]].panel[0] += count[n][0], cands_[calls[n]].panel[1] += count[n][1];
    }
}

static std::vector<std::string> list_event_keys(const Genome& child, const Candidate& c) {
    std::vector<std::string> keys;
    for (int h = 0; h < 2; ++h) {
        const Locus& at = c.strict[CHILD][h];
        if (!at.placed()) continue;
        const auto bases = [&](int64_t lo, int64_t hi) { return child.fetch(h, at.contig, lo, hi); };
        for (const std::string& counter : c.others) {
            std::vector<std::string> alleles{at.rev ? revcomp(c.alt) : c.alt, at.rev ? revcomp(counter) : counter};
            const int64_t start = normalize_alleles(at.start, alleles, bases);
            keys.push_back(std::to_string(h) + ":" + std::to_string(at.contig) + ":" + std::to_string(start) + ":" + alleles[0] + ">" + alleles[1]);
        }
    }
    return keys;
}

void DenovoFilter::label_calls_() {
    for (uint32_t k = 0; k < children_.size(); ++k) {
        const std::vector<uint32_t> calls = list_survivors_(k);
        std::unordered_map<uint32_t, std::string> event;
        if (!opts_.ref.empty()) {
            for (uint32_t i : calls) event[i] = cands_[i].reference.event;
        } else {
            std::unordered_map<std::string, uint32_t> owner;
            std::unordered_map<uint32_t, uint32_t> root;
            const auto find = [&](uint32_t x) {
                while (root[x] != x) x = root[x] = root[root[x]];
                return x;
            };
            for (uint32_t i : calls) {
                root[i] = i;
                for (const std::string& key : list_event_keys(children_[k].genome, cands_[i])) {
                    const auto [it, added] = owner.emplace(key, i);
                    if (!added) root[find(i)] = find(it->second);
                }
            }
            for (uint32_t i : calls) event[i] = std::to_string(find(i));
        }
        std::set<std::string> shared;
        for (uint32_t i : calls) {
            if (cands_[i].panel[0] && !event[i].empty()) shared.insert(event[i]);
        }
        std::unordered_map<std::string, uint32_t> kept;
        for (uint32_t i : calls) {
            Candidate& c = cands_[i];
            if (c.panel[0] || (!event[i].empty() && shared.count(event[i]))) c.filters |= 1 << PANEL_SHARED;
            if (!opts_.ref.empty()) c.filters |= c.reference.locus.placed() ? c.reference.filter : static_cast<uint8_t>(1 << NO_REFERENCE_PLACEMENT);
            if (c.filters) continue;
            c.kept = kept.emplace(event[i], i).first->second;
            if (c.kept != i) c.filters |= 1 << SAME_EVENT;
        }
    }
}

// Only the survivors stay, the others counted by status for the page; same-event links and windows follow the new order
void DenovoFilter::keep_survivors_() {
    std::vector<uint32_t> order(cands_.size(), UINT32_MAX);
    uint32_t n = 0;
    for (uint32_t i = 0; i < cands_.size(); ++i) {
        if (!cands_[i].alive()) {
            ++children_[cands_[i].child].dropped[cands_[i].status];
            continue;
        }
        if (n < i) cands_[n] = std::move(cands_[i]), typers_[n] = std::move(typers_[i]);
        order[i] = n++;
    }
    cands_.resize(n), typers_.resize(n);
    for (Candidate& c : cands_) {
        if (c.kept != UINT32_MAX) c.kept = order[c.kept];
    }
    placer_->assign_cands();
}

void DenovoFilter::write_calls_(const std::string& command_line) {
    const ReadStore store = fetch_used_reads_();
    for (uint32_t k = 0; k < children_.size(); ++k) {
        const std::string& prefix = children_[k].prefix;
        stage_stream() << "Writing the de novo calls of " << children_[k].genome.name << " to " << children_[k].prefix << ".denovo.{vcf.gz,tsv,html,fa,bam} ...\n";
        const CallWriter writer(*this, k);
        writer.write_vcf(prefix + ".denovo.vcf.gz");
        writer.write_table(prefix + ".denovo.tsv");
        writer.write_html(prefix + ".denovo.html", command_line);
        writer.write_reads(prefix + ".denovo.fa", prefix + ".denovo.bam", store, pool_);
    }
}

ReadStore DenovoFilter::fetch_used_reads_() {
    stage_stream() << "Fetching the reads used at the calls ...\n";
    std::vector<std::pair<const std::vector<std::string>*, ReadFormat>> people{{&parents_[0].reads, parents_[0].format}, {&parents_[1].reads, parents_[1].format}};
    for (const Child& child : children_) people.emplace_back(&child.genome.reads, child.genome.format);
    for (const Sample& s : offspring_) people.emplace_back(&s.reads, s.format);
    std::vector<std::vector<std::pair<uint64_t, uint64_t>>> wanted(people.size());
    for (const Candidate& c : cands_) {
        if (!c.alive()) continue;
        for (const UsedRead& u : c.used) wanted[u.person].emplace_back(u.serial, u.name);
    }
    size_t passes = 0;
    for (size_t p = 0; p < people.size(); ++p) {
        std::sort(wanted[p].begin(), wanted[p].end());
        wanted[p].erase(std::unique(wanted[p].begin(), wanted[p].end()), wanted[p].end());
        passes += !wanted[p].empty() && people[p].second == ReadFormat::FASTQ;
    }
    ReadStore store(people.size());
    ProgressTracker tracker(static_cast<size_t>(std::count_if(wanted.begin(), wanted.end(), [](const auto& list) { return !list.empty(); })));
    const int threads = std::max<int>(1, std::min<int>(static_cast<int>(pool_.thread_count()), HTS_MAX_THREADS) / std::max<int>(1, static_cast<int>(passes)));
    std::vector<std::future<void>> running;
    for (size_t p = 0; p < people.size(); ++p) {
        if (wanted[p].empty() || people[p].second != ReadFormat::FASTQ) continue;
        running.push_back(std::async(std::launch::async, [&, p] {
            fetch_fastq_reads(*people[p].first, wanted[p], threads, store[p]);
            tracker.hit();
        }));
    }
    for (size_t p = 0; p < people.size(); ++p) {
        if (wanted[p].empty() || people[p].second != ReadFormat::BAM) continue;
        fetch_bam_reads(*people[p].first, wanted[p], opts_.read_pad, pool_, store[p]);
        tracker.hit();
    }
    for (std::future<void>& pass : running) pass.get();
    tracker.finish();
    return store;
}

// ------------------------------------------------ Stages ------------------------------------------------

// The stages in order, the final one last; each lists the files it reads and what it uses from the tables, also through the stages before it
std::vector<DenovoFilter::StageInputs> DenovoFilter::list_stages_() const {
    const std::string key = opts_.prefix + ".denovo";
    const auto stage_key = [&](size_t k, const std::string& id = "") { return resume::Stages::make_stage_key(key, STAGES[k], id); };
    std::vector<std::string> files(opts_.vcfs);
    files.insert(files.end(), opts_.vcf_genomes.begin(), opts_.vcf_genomes.end());
    if (!opts_.ref.empty()) files.push_back(opts_.ref);
    std::vector<std::string> args = stages_.args();
    const auto add_assemblies = [&](const Sample& s, const std::string& link) {
        args.push_back(s.name + link + " " + resume::Stages::make_canonical(s.files[0]) + " " + resume::Stages::make_canonical(s.files[1]));
        files.insert(files.end(), s.files.begin(), s.files.end());
    };
    const auto add_reads = [&](const Sample& s) {
        std::string text = s.name + (s.format == ReadFormat::BAM ? " hifi_bam" : " hifi");
        for (const std::string& file : s.reads) {
            text += " " + resume::Stages::make_canonical(file);
            files.push_back(file);
            if (s.format == ReadFormat::BAM) files.push_back(input_check::find_bam_index(file));
        }
        args.push_back(text);
    };
    args.push_back(opts_.table.family.format_roles());
    for (const Sample& s : people_) add_assemblies(s, "");
    std::vector<StageInputs> stages{{stage_key(0), files, args}};
    for (size_t k = PARENTS; k < people_.size(); ++k) add_reads(people_[k]);
    stages.push_back({stage_key(1), files, args});
    stages.push_back({stage_key(2), files, args});
    for (size_t k = 0; k < PARENTS; ++k) add_reads(people_[k]);
    stages.push_back({stage_key(3), files, args});
    if (!opts_.panel.empty()) {
        files.push_back(opts_.panel);
        for (const std::string& haplotype : list_panel_haplotypes(opts_.panel)) {
            if (haplotype != opts_.panel) files.push_back(haplotype);
        }
    }
    stages.push_back({stage_key(4), files, args});
    for (const Sample& s : offspring_) {
        add_assemblies(s, " offspring of " + s.parent), add_reads(s);
        stages.push_back({stage_key(5, s.name), files, args});
    }
    stages.push_back({key, files, args});
    return stages;
}

// A stage's state file, written or read with one field list
class StateIo {
public:
    StateIo(const std::string& file, bool reading) : file_(file), reading_(reading), stream_(file, std::ios::binary | (reading ? std::ios::in : std::ios::out | std::ios::trunc)) {
        if (!stream_.is_open()) exit_file_error(file_);
        if (reading_) size_ = std::filesystem::file_size(file_);
    }
    template <class T> requires std::is_arithmetic_v<T> || std::is_enum_v<T> void io(T& x) { io_bytes_(reinterpret_cast<char*>(&x), sizeof x); }
    void io(std::string& text) {
        uint64_t n = text.size();
        io(n);
        if (reading_ && n > size_ - static_cast<uint64_t>(stream_.tellg())) stop_(false);
        if (reading_) text.resize(n);
        io_bytes_(text.data(), n);
    }
    template <class T> void io(std::vector<T>& list) {
        uint64_t n = list.size();
        io(n);
        if (!reading_) {
            for (T& x : list) io(x);
            return;
        }
        list.clear();
        for (uint64_t k = 0; k < n; ++k) io(list.emplace_back());
    }
    template <class T, size_t N> void io(std::array<T, N>& list) { for (T& x : list) io(x); }
    template <class A, class B> void io(std::pair<A, B>& pair) { io(pair.first), io(pair.second); }
    void io(Locus& p) { io(p.contig), io(p.start), io(p.end), io(p.rev); }
    void io(Counts& n) { io(n.v), io(n.r); }
    void io(Transmission& t) { io(t.status), io(t.v), io(t.n), io(t.counted); }
    void io(Bubble& b) { io(b.pos), io(b.ref), io(b.alt); }
    void io(UsedRead& u) { io(u.name), io(u.serial), io(u.person), io(u.label), io(u.source); }
    void io(Candidate& c) {
        io(c.child), io(c.line), io(c.contig), io(c.edit), io(c.bubble), io(c.kept), io(c.allele), io(c.hap), io(c.carriers), io(c.saturated), io(c.status), io(c.filters), io(c.origin);
        io(c.snv), io(c.four_counter), io(c.positive), io(c.pos), io(c.end), io(c.offset), io(c.ref), io(c.alt), io(c.others), io(c.strict), io(c.copies), io(c.reads), io(c.hap_reads);
        io(c.copy_v), io(c.panel), io(c.reference.locus), io(c.reference.pos), io(c.reference.ref), io(c.reference.alt), io(c.reference.allele), io(c.reference.event), io(c.reference.filter);
        io(c.offspring), io(c.used);
    }
    void close() {
        if (reading_ && stream_.peek() != EOF) stop_(false);
        stream_.close();
        if (stream_.fail()) stop_(true);
    }

private:
    std::string file_;
    bool reading_;
    uint64_t size_{0};
    std::fstream stream_;
    [[noreturn]] void stop_(bool io) const {
        exit_error(file_ + (!io ? ": not a complete saved stage; delete it and rerun" : reading_ ? ": read error" : ": write error"), io ? Exit::io : Exit::input);
    }
    void io_bytes_(char* data, size_t n) {
        if (!reading_) {
            stream_.write(data, static_cast<std::streamsize>(n));
            return;
        }
        stream_.read(data, static_cast<std::streamsize>(n));
        if (!stream_) stop_(stream_.bad());
    }
};

static void exchange_state(StateIo& io, bool place, std::vector<Child>& children, std::vector<Bubble>& bubbles, std::vector<std::pair<std::string, int64_t>>& reference, std::vector<Candidate>& cands) {
    if (place) {
        for (Child& child : children) {
            std::string name = child.genome.name;
            io.io(name), io.io(child.skipped);
            if (name == child.genome.name) continue;
            exit_error("the saved de novo stage has child " + name + " where " + child.genome.name + " is now; delete it and rerun", Exit::input);
        }
        io.io(bubbles), io.io(reference);
    } else {
        for (Child& child : children) io.io(child.dropped);
    }
    io.io(cands);
    io.close();
}

void DenovoFilter::save_state_(const std::string& file, bool place) {
    StateIo io(file, false);
    exchange_state(io, place, children_, bubbles_, reference_, cands_);
}

// The state after stage key: the place stage's with the windows of all candidates, then key's candidates in them; the typers rebuilt
void DenovoFilter::load_state_(const std::string& key) {
    const std::string place = resume::Stages::make_stage_key(opts_.prefix + ".denovo", STAGES[0]);
    StateIo place_io(place + ".state", true);
    exchange_state(place_io, true, children_, bubbles_, reference_, cands_);
    placer_.emplace(children_, cands_, bubbles_, opts_);
    if (key == place) return;
    StateIo io(key + ".state", true);
    exchange_state(io, false, children_, bubbles_, reference_, cands_);
    placer_->assign_cands();
    build_typers_();
}

// ------------------------------------------------ CallWriter ------------------------------------------------

static std::string format_filters(const std::vector<Candidate>& cands, const Candidate& c) {
    std::string text;
    for (int f = 0; f < FILTER_COUNT; ++f) {
        if (c.filters >> f & 1) text += (text.empty() ? "" : ";") + (f == SAME_EVENT ? "same_event_as_" + cands[c.kept].id() : std::string(FILTER_NAMES[f]));
    }
    return text.empty() ? "PASS" : text;
}

static std::string format_transmission(const Transmission& t) { return std::string(1, t.status) + ":" + (t.counted ? std::to_string(t.v) + "/" + std::to_string(t.n) : "."); }

static std::string join_tabs(const std::vector<std::string>& items) {
    std::string text;
    for (size_t i = 0; i < items.size(); ++i) text += (i ? "\t" : "") + items[i];
    return text;
}

CallWriter::CallWriter(const DenovoFilter& filter, uint32_t child) : filter_(filter), child_(child), contigs_(filter.reference_) {
    const DenovoOpts& opts = filter.opts_;
    const Genome& g = filter.children_[child].find_vcf_genome();
    const bool reference = !opts.ref.empty(), panel = !opts.panel.empty();
    columns_ = {"chrom", "pos", "id", "ref", "alt", "type", "filter", "origin", "child", "father", "mother"};
    if (panel) columns_.push_back("panel");
    columns_.insert(columns_.end(), {"child_site", "child_change"});
    if (!reference) {
        for (int h = 0; h < 2; ++h) {
            for (uint32_t k = 0; k < g.contigs[h].size(); ++k) contigs_.emplace_back(g.contigs[h][k].name, g.length(h, k));
        }
        std::sort(contigs_.begin(), contigs_.end());
        contigs_.erase(std::unique(contigs_.begin(), contigs_.end(), [](const auto& x, const auto& y) { return x.first == y.first; }), contigs_.end());
    }
    std::unordered_map<std::string, uint32_t> rank;
    for (uint32_t k = 0; k < contigs_.size(); ++k) rank.emplace(contigs_[k].first, k);
    for (uint32_t i = 0; i < filter.cands_.size(); ++i) {
        const Candidate& c = filter.cands_[i];
        if (c.child != child || !c.alive()) continue;
        Row row{UINT32_MAX, 0, ".", ".", ".", i, {}, {}, {}, {}, {}};
        row.hap = c.carriers == 3 ? "1,2" : c.carriers == 1 ? "1" : c.carriers == 2 ? "2" : ".";
        row.origin = c.origin < 0 ? "unknown" : filter.names_[c.origin];
        row.ctg = g.contigs[c.hap][c.contig].name + ":" + std::to_string(c.pos + 1);
        const bool native = !reference && c.alt == c.ref;
        if (reference && c.reference.locus.placed()) {
            row.chrom = filter.reference_[c.reference.locus.contig].first;
            row.rank = rank.at(row.chrom), row.pos = c.reference.pos, row.ref = c.reference.ref, row.alt = c.reference.alt;
        } else if (!reference) {
            std::vector<std::string> alleles;
            const int64_t start = build_vcf_alleles(g, c, alleles);
            row.chrom = g.contigs[c.hap][c.contig].name;
            row.rank = rank.at(row.chrom), row.pos = start + 1, row.ref = alleles[0];
            row.alt.clear();
            for (size_t k = 1; k < alleles.size(); ++k) row.alt += (k > 1 ? "," : "") + alleles[k];
        }
        row.info = std::string("NEW=") + (native ? "REF" : "ALT") + ";HAP=" + row.hap + ";ORIGIN=" + row.origin;
        row.info += ";CHILD=" + std::to_string(c.reads[CHILD].v) + "," + std::to_string(c.reads[CHILD].r);
        for (int p = 0; p < 2; ++p) row.info += std::string(p ? ";MOTHER=" : ";FATHER=") + std::to_string(c.reads[FATHER + p].v) + "," + std::to_string(c.reads[FATHER + p].r) + "," + std::to_string(c.copy_v[p]);
        if (reference) row.info += ";CTG=" + row.ctg;
        if (panel) row.info += ";PANEL=" + std::to_string(c.panel[0]) + "," + std::to_string(c.panel[1]);
        std::string others;
        for (const std::string& x : c.others) others += (others.empty() ? "" : ",") + (x.empty() ? "-" : x);
        row.fields = {row.chrom, row.rank == UINT32_MAX ? "." : std::to_string(row.pos), c.id(), row.ref, row.alt, c.snv ? "SNV" : "indel", format_filters(filter.cands_, c), row.origin};
        for (Role role : {CHILD, FATHER, MOTHER}) row.fields.push_back(std::to_string(c.reads[role].v) + "/" + std::to_string(c.reads[role].v + c.reads[role].r));
        if (panel) row.fields.push_back(std::to_string(c.panel[0]) + "/" + std::to_string(c.panel[1]));
        row.fields.insert(row.fields.end(), {row.ctg, others + ">" + (c.alt.empty() ? "-" : c.alt)});
        rows_.push_back(std::move(row));
    }
    std::sort(rows_.begin(), rows_.end());
}

void CallWriter::write_vcf(const std::string& file) const {
    const DenovoOpts& opts = filter_.opts_;
    std::ostringstream out;
    out << "##fileformat=VCFv4.3\n##source=kinasm gapfill de novo filter\n";
    for (const auto& [name, length] : contigs_) out << "##contig=<ID=" << name << ",length=" << length << ">\n";
    out << "##INFO=<ID=NEW,Number=1,Type=String,Description=\"The allele new in the child: REF or ALT\">\n"
        << "##INFO=<ID=HAP,Number=.,Type=String,Description=\"Child haplotypes with the new allele\">\n"
        << "##INFO=<ID=ORIGIN,Number=1,Type=String,Description=\"Parent who gave the child the haplotype with the new allele, or unknown\">\n"
        << "##INFO=<ID=CHILD,Number=2,Type=Integer,Description=\"Child reads with the new allele, with another allele\">\n"
        << "##INFO=<ID=FATHER,Number=3,Type=Integer,Description=\"Father reads with the new allele, with another allele, with the new allele at other copies\">\n"
        << "##INFO=<ID=MOTHER,Number=3,Type=Integer,Description=\"Mother reads with the new allele, with another allele, with the new allele at other copies\">\n";
    if (!opts.ref.empty()) out << "##INFO=<ID=CTG,Number=1,Type=String,Description=\"Place on the child's contig, contig:pos\">\n";
    if (!opts.panel.empty()) out << "##INFO=<ID=PANEL,Number=2,Type=Integer,Description=\"Panel haplotypes with the new allele, spanning the place\">\n";
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    uint64_t n = 0;
    for (const Row& row : rows_) {
        const Candidate& c = filter_.cands_[row.cand];
        if (c.filters) continue;
        out << row.chrom << '\t' << row.pos << '\t' << c.id() << '\t' << row.ref << '\t' << row.alt << "\t.\tPASS\t" << row.info << '\n';
        ++n;
    }
    SAVE(file, static_cast<uint32_t>(opts.threads)).save(out.str());
    log_stream() << "  - Calls: " << n << "\n";
}

void CallWriter::write_table(const std::string& file) const {
    std::string out = "#" + join_tabs(columns_) + "\n";
    for (const Row& row : rows_) out += join_tabs(row.fields) + "\n";
    SAVE(file, static_cast<uint32_t>(filter_.opts_.threads)).save(out);
}

static constexpr const char* PAGE_TOP = R"HTML(<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>de novo calls</title><style>
:root{--page:#f9f9f7;--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;--grid:#e8e7e1;--axis:#c3c2b7;
--border:rgba(11,11,11,.10);--father:#2a78d6;--mother:#eb6834;--unknown:#c3c2b7;--good:#0ca30c;--warn:#fab219;
--gutter:clamp(24px,3vw,64px);--hover:rgba(11,11,11,.03);--mark:rgba(42,120,214,.16);color-scheme:light}
@media (prefers-color-scheme:dark){:root{--page:#0d0d0d;--surface:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;
--grid:#2c2c2a;--axis:#383835;--border:rgba(255,255,255,.10);--father:#3987e5;--mother:#d95926;--unknown:#5d5c58;
--hover:rgba(255,255,255,.04);--mark:rgba(57,135,229,.26);color-scheme:dark}}
@media (prefers-reduced-motion:no-preference){html{scroll-behavior:smooth}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,
sans-serif;font-variant-numeric:tabular-nums}
a{color:inherit;text-decoration:underline;text-decoration-color:var(--axis);text-underline-offset:3px}
a:hover{text-decoration-color:currentColor}
.mono,pre{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12px}
nav{position:sticky;top:0;z-index:3;display:flex;gap:4px;align-items:center;padding:8px var(--gutter);
background:color-mix(in srgb,var(--page) 86%,transparent);backdrop-filter:blur(10px);
border-bottom:1px solid var(--border)}
nav a.top{font-weight:600;color:var(--ink);margin-right:12px}nav a.top:hover{background:none}
nav a{color:var(--ink2);text-decoration:none;padding:4px 10px;border-radius:6px;transition:background .15s,color .15s}
nav a:hover{color:var(--ink);background:var(--hover)}nav a.on{color:var(--ink);background:var(--grid)}
.search{margin-left:auto;position:relative}
.search input{width:min(340px,36vw);padding:6px 34px 6px 12px;border:1px solid var(--border);border-radius:8px;
background:var(--surface);color:var(--ink);font:inherit;transition:border-color .15s,box-shadow .15s}
.search input:focus{outline:none;border-color:var(--father);box-shadow:0 0 0 3px var(--mark)}
.search kbd{position:absolute;right:8px;top:6px;font:11px/18px ui-monospace,monospace;color:var(--muted);
border:1px solid var(--border);border-radius:4px;padding:0 5px}
main{padding:0 var(--gutter) 96px}
header{padding:48px 0 0}
.eyebrow{color:var(--muted);font-size:13px;letter-spacing:.02em}
h1{font-size:32px;line-height:1.2;font-weight:600;letter-spacing:-.02em;margin:6px 0 8px}
.facts{display:flex;flex-wrap:wrap;gap:20px 56px;margin:28px 0 0;padding:20px 0;border-block:1px solid var(--grid)}
.fact .v{font-size:26px;font-weight:600;line-height:1.2}
.fact .v small{font-size:15px;font-weight:400;color:var(--muted)}.fact .l{color:var(--ink2);font-size:13px}
.split{display:flex;gap:2px;width:220px;height:8px;margin:11px 0 10px}.split i{border-radius:4px}
.dot{display:inline-block;width:8px;height:8px;border-radius:50%;margin:0 5px 1px 0}
.father{--c:var(--father)}.mother{--c:var(--mother)}.unknown{--c:var(--unknown)}.dot,.split i{background:var(--c)}
.meta{color:var(--muted);font-size:13px;margin:14px 0 0}.meta a{color:var(--ink2)}
details.cmd{margin-top:6px;font-size:13px}details.cmd summary{color:var(--ink2)}
details.cmd summary::after{content:" \203A"}details.cmd[open] summary::after{content:" \2039"}
details.cmd pre{white-space:pre-wrap;word-break:break-all;background:var(--surface);border:1px solid var(--border);
border-radius:8px;padding:12px 14px;color:var(--ink2);margin:10px 0 0}
section{margin-top:64px;scroll-margin-top:64px}
h2{display:flex;gap:10px;align-items:baseline;font-size:20px;font-weight:600;letter-spacing:-.01em;margin:0}
h2 .n{color:var(--muted);font-size:14px;font-weight:400}
.lead{color:var(--ink2);margin:4px 0 0}
.key{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 18px;color:var(--ink2);font-size:13px;margin:10px 0 14px}
.key b{color:var(--ink);font-weight:500}
.card{width:100%;background:var(--surface);border:1px solid var(--border);border-radius:10px;
overflow:hidden}
.lead+.card{margin-top:14px}
.scroll{overflow:auto;max-height:calc(100vh - 140px);scrollbar-color:var(--axis) transparent}
table{border-collapse:collapse;font-size:13px;width:100%}col.gap{border-left:1px solid var(--grid)}
th{position:sticky;top:0;z-index:1;background:var(--surface);text-align:center;font-weight:500;padding:0;
border-bottom:1px solid var(--axis);white-space:nowrap}
tr.groups th{height:38px;padding:2px 6px;font-size:10.5px;line-height:1.25;letter-spacing:.04em;white-space:normal;
text-transform:uppercase;color:var(--muted);border-bottom:1px solid var(--grid)}
tr.groups+tr th{top:38px}
th button{all:unset;display:block;box-sizing:border-box;width:100%;padding:8px 6px;color:var(--ink2);cursor:pointer}
th button:hover,th button:focus-visible{color:var(--ink);background:var(--hover)}
th[aria-sort] button::after{font-size:9px;margin-left:4px}
th[aria-sort=ascending] button::after{content:"\25B2"}th[aria-sort=descending] button::after{content:"\25BC"}
td{padding:6px;border-bottom:1px solid var(--grid);white-space:nowrap;text-align:center}
td.pos{white-space:normal;max-width:16ch}td.num{min-width:4.5em}td.good,td.none,td.warn{min-width:6em}
tbody tr:last-child td{border-bottom:0}tbody tr{transition:background .12s}tbody tr:hover{background:var(--hover)}
tr[id]{scroll-margin:120px 0}tr:target{animation:flash 1.6s ease-out}@keyframes flash{from{background:var(--mark)}}
.den,.quiet,.dim{color:var(--muted)}
.mark{display:inline-block;width:1.2em}.good .mark{color:var(--good)}.warn .mark{color:var(--warn)}
.none .mark{color:var(--muted)}
.cut{display:inline-block;max-width:9ch;overflow:hidden;text-overflow:ellipsis;vertical-align:bottom}
.empty{color:var(--muted);margin:14px 0 0}
details.group{background:var(--surface);border:1px solid var(--border);border-radius:10px;margin:10px 0 0;
overflow:hidden;transition:opacity .15s}
details.group.miss{opacity:.4}
details.group .card{border:0;border-radius:0}
details summary{list-style:none;cursor:pointer}details summary::-webkit-details-marker{display:none}
details.group summary{display:flex;flex-wrap:wrap;gap:6px 12px;align-items:baseline;padding:12px 16px;
transition:background .12s}
details.group summary:hover{background:var(--hover)}
details.group summary::before,details.notes summary::before{content:"\203A";color:var(--muted);display:inline-block;
width:10px;transition:transform .15s}
details[open].group summary::before,details[open].notes summary::before{transform:rotate(90deg)}
details.group[open] summary{border-bottom:1px solid var(--grid)}
summary .n{font-weight:600}summary .why{color:var(--ink2);font-size:13px}
.chip{font:12px ui-monospace,SFMono-Regular,Menlo,monospace;background:var(--page);border:1px solid var(--border);
border-radius:6px;padding:1px 7px}
.notes-list{margin-top:14px}
.card.steps{width:100%;padding:4px 0}
.step>summary,.step>.row{display:grid;grid-template-columns:130px minmax(260px,1.1fr) minmax(320px,2fr) 96px 88px;
gap:0 16px;align-items:center;padding:10px 22px}
.step+.step{border-top:1px solid var(--grid)}.step>summary:hover{background:var(--hover)}
.step .name{font-weight:500}.step .why{color:var(--ink2)}
.step>summary .name::after{content:" \203A";color:var(--muted);display:inline-block;margin-left:4px;
transition:transform .15s}
.step[open]>summary .name::after{transform:rotate(90deg)}
.step .bar{align-self:stretch;display:flex;align-items:center;
background:linear-gradient(to right,var(--grid) 1px,transparent 1px) 0 0/calc(100% / var(--d)) 100% repeat-x}
.axis .bar{background:none;position:relative;height:18px;font-size:11px;color:var(--muted)}
.axis .bar b{position:absolute;font-weight:400;transform:translateX(-50%)}
.axis .bar b:last-child{transform:none;right:0}
.axis{color:var(--muted);font-size:11px;letter-spacing:.04em;text-transform:uppercase}
.step .bar i{display:block;height:10px;border-radius:5px;background:var(--axis);width:var(--w);
animation:grow .8s cubic-bezier(.2,.7,.2,1) both}
.step:last-child .bar i{background:var(--ink)}.step:last-child .left{font-weight:600}
.step .left,.step .gone{text-align:right}.step .left{font-weight:500}.step .gone{color:var(--muted)}
.step ul{list-style:none;margin:0;padding:0 22px 10px}
.step li{display:grid;grid-template-columns:130px minmax(260px,1.1fr) minmax(320px,2fr) 96px 88px;gap:0 16px;
padding:4px 0;font-size:13px;color:var(--ink2)}
.step li.first{border-top:1px solid var(--grid);margin-top:4px;padding-top:8px}
.step li .who{color:var(--muted);font-size:11px;letter-spacing:.04em;text-transform:uppercase;padding-top:2px}
.step li .rule{grid-column:3 / 5;color:var(--muted);font-size:12px}.step li .gone{grid-column:5}
@media (prefers-reduced-motion:reduce){.steps .bar i{animation:none}}@keyframes grow{from{width:0}}
details.notes{border-top:1px solid var(--grid)}details.notes:last-child{border-bottom:1px solid var(--grid)}
details.notes summary{padding:12px 0;font-weight:500}
dl{display:grid;grid-template-columns:max-content 1fr;gap:6px 28px;margin:0 0 16px 18px}
dt{font:12px/1.7 ui-monospace,SFMono-Regular,Menlo,monospace}dd{margin:0;color:var(--ink2)}
#tip{white-space:pre-line;position:fixed;z-index:4;max-width:380px;padding:8px 11px;border-radius:8px;background:var(--surface);
color:var(--ink);border:1px solid var(--border);font-size:12px;line-height:1.5;pointer-events:none;
word-break:break-word;box-shadow:0 6px 24px rgba(0,0,0,.12);opacity:0;transition:opacity .12s}
#tip.on{opacity:1}
@media print{nav,#tip{display:none}.scroll{max-height:none;overflow:visible}th{position:static}.cut{max-width:none}}
</style></head><body>
<nav><a class="top" href="#" title="Back to top"></a><a href="#filters">Filters</a><a href="#calls">Calls</a><a href="#other">Other candidates</a><a href="#columns">Columns</a><label class="search"><input id="q" type="search"
placeholder="Filter rows: position, allele, id" aria-label="Filter rows" autocomplete="off"><kbd>/</kbd></label></nav>
<main><header id="head"></header><section id="filters"></section><section id="calls"></section><section id="other"></section><section id="columns"></section></main>
<div id="tip" role="tooltip"></div>
<script>
)HTML";

static constexpr const char* PAGE_SCRIPT = R"HTML(// ------ Model ------
const CUT = 10, SAME = 'same_event_as_', PREFIX = '--';
const ROLES = ['father', 'mother', 'unknown'];
const MARKS = {t: ['●', 'good', 'transmitted'], n: ['○', 'none', 'not transmitted'], u: ['?', 'warn', 'uncertain']};
const PARENT_STATUSES = ['father', 'mother'].flatMap(p => ['saturated', 'placement', 'depth', 'candidate_reads', 'indel_evidence'].map(x => p + '_' + x));
const STATUSES = ['PASS', 'parent_assembly_shared', 'no_context', 'child_support', 'child_haplotype', ...PARENT_STATUSES];
const REFERENCE = ['no_reference_placement', 'reference_contig_edge', 'reference_has_new_allele', 'reference_third_allele'];
const REASONS = {
  panel_shared: 'new allele seen in the panel (unrelated people)',
  no_reference_placement: 'no unique place on the reference',
  reference_contig_edge: 'indel at a contig end of the reference',
  reference_has_new_allele: 'the reference already has the new allele',
  reference_third_allele: 'the reference has a third allele, neither the new nor an other allele',
  same_event_as_ID: 'same event as call ID, which is kept (e.g. one change shifted in a homopolymer)'};
const V = Object.fromEntries(T.map(([k, v]) => [k.replace(PREFIX, ''), v.split(',')]));
const fmt = n => n.toLocaleString('en-US');
const pct = (n, d) => (d ? 100 * n / d : 0).toFixed(2) + '%';
const esc = s => String(s).replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'})[c]);
const plural = (n, word) => fmt(n) + ' ' + word + (n === 1 ? '' : 's');
const format_setting = k => PREFIX + k + ' ' + V[k].join(',');
const format_size = bp => bp >= 1000 ? fmt(bp / 1000) + ' kb' : fmt(bp) + ' bp';
const SKIPS = [['VCF records', `with non-ACGT alleles or alleles over ${format_size(P.max_allele)}`],
  ['edits', `in repeats reaching the search boundary, ${format_size(P.repeat_flank)} past the bubble, or a contig end`],
  ['edits', 'without a unique position on the child assembly']];

function describe_statuses() {
  const [c0, c1] = V.child_reads, [p0, p1, p2] = V.parent_reads, [i0, i1, i2] = V.child_indel, [m] = V.min_odds;
  const lines = {
    parent_assembly_shared: ['parents', 'a parent\'s assembly has the new allele', [], []],
    no_context: ['child', 'too close to a contig end', [`needs ≥ ${P.context} bp each side`], []],
    child_support: ['child', 'too few new-allele reads', [`needs ≥ ${c0} reads, vaf ≥ ${c1}`], ['child_reads']],
    child_haplotype: ['child', 'weak on a haplotype', [`SNV: log10 odds ≥ ${m} over all reads, with a child assembly or ≥ ${V.child_snv[0]} reads; or ≥ ${c0} reads, log10 odds ≥ ${m}, on a haplotype assembled with it`,
      `indel: ≥ ${i1} of ≥ ${i0} reads on a haplotype assembled with it, vaf ≥ ${i2}`], ['min_odds', 'child_snv', 'child_reads', 'child_indel']]};
  const parent = [
    ['saturated', `more than ${V.max_copies[0]} hits on a haplotype, with at least one that can be placed, so reads at other copies may be unseen`, [], ['max_copies']],
    ['placement', 'site not placed on either haplotype', [`unique place: mapping quality ≥ ${V.min_mapq[0]}, identity ≥ ${V.ident[0]}, ${V.span[0]} bp each side`], ['min_mapq', 'ident', 'span']],
    ['depth', 'too few other-allele reads at the placed site', [`needs ≥ ${p0}`], ['parent_reads']],
    ['candidate_reads', 'new allele in the parent\'s reads, at the site or another copy', [`SNV: ≤ ${p1} read${p1 === '1' ? '' : 's'} tolerated if vaf ≤ ${p2} and all 4 parent assemblies have an other allele`], ['parent_reads']],
    ['indel_evidence', 'indel not ruled out', ['needs 0 new-allele reads at the site or another copy, and an other allele in all 4 parent assemblies or every haplotype either placed or without copies (at least one placed)'], []]];
  for (const who of ['father', 'mother']) for (const [name, ...x] of parent) lines[who + '_' + name] = [who, ...x];
  return lines;
}

function build() {
  const rows = C.map(c => {
    const r = Object.fromEntries(H.map((h, i) => [h, c.f[i]]));
    const tokens = r.filter === 'PASS' ? [] : r.filter.split(';');
    return {...c, r, id: r.id, tokens, key: tokens.map(x => x.startsWith(SAME) ? SAME + 'ID' : x)};
  });
  const total = S.reduce((a, b) => a + b, 0), D = Math.max(1, Math.ceil(Math.log10(Math.max(1, total))));
  const statuses = describe_statuses(), steps = [];
  let left = total;
  const add_step = (name, why, lines, removed = lines.reduce((a, x) => a + (x.skip ? 0 : x.n), 0)) => {
    const entering = left;
    left -= removed;
    steps.push({name, why, entering, removed, left, lines: lines.filter(x => x.n > 0)});
  };
  const status_lines = list => list.map(name => {
    const [who, why, rule, options] = statuses[name];
    return {who, why, rule, n: S[STATUSES.indexOf(name)], tip: [name, ...options.map(format_setting)].join(' · ')};
  });
  const first = rows.filter(x => x.tokens.length).map(x => x.tokens[0]);
  const count = test => first.filter(test).length;
  add_step('Candidates', 'all candidates', X.map((n, k) => ({who: 'skipped', why: SKIPS[k].join(' '), unit: SKIPS[k][0], rule: [], n, skip: true})));
  add_step('Assembly', 'a parent\'s assembly has the new allele, or too little sequence', status_lines(['parent_assembly_shared', 'no_context']));
  add_step('Child reads', 'child evidence too weak', status_lines(['child_support', 'child_haplotype']));
  add_step('Parent reads', 'a parent not ruled out', status_lines(PARENT_STATUSES));
  if (H.includes('panel')) add_step('Panel', REASONS.panel_shared, [], count(t => t === 'panel_shared'));
  if (P.ref) add_step('Reference', 'cannot be written as a variant on the reference', REFERENCE.map(t => ({who: '', why: REASONS[t], rule: [], n: count(x => x === t), tip: t})));
  add_step('Duplicate', 'same event as a kept call', [], count(t => t.startsWith(SAME)));
  const calls = rows.filter(x => !x.tokens.length), groups = new Map();
  for (const x of rows.filter(x => x.tokens.length)) {
    const key = x.key.join(';');
    if (!groups.has(key)) groups.set(key, {key: x.key, rows: []});
    groups.get(key).rows.push(x);
  }
  const tally = (list, f) => list.reduce((a, x) => (a[f(x)] = (a[f(x)] || 0) + 1, a), {});
  return {rows, calls, total, D, steps, groups: [...groups.values()].sort((a, b) => b.rows.length - a.rows.length),
    types: tally(calls, x => x.r.type), origins: tally(calls, x => x.role), transmitted: calls.filter(x => x.o.some(o => o[0] === 't')).length,
    ref: P.ref.replace(/[.](fa|fasta|fna)([.]gz)?$/, '')};
}

// ------ Markup ------
const attribute = (name, value) => value === '' || value === undefined ? '' : ` ${name}="${esc(value)}"`;

function format_power(k) {
  return k < 3 ? fmt(10 ** k) : 10 ** (k % 3) + 'kMG'[Math.floor(k / 3) - 1];
}

function format_header(M) {
  const n = M.calls.length, files = ['.denovo.vcf.gz', '.denovo.tsv'].map(x => P.name + x);
  const facts = [`<div class="fact"><div class="v">${fmt(n)}</div><div class="l">${[n === 1 ? 'call' : 'calls', ...['SNV', 'indel'].filter(t => M.types[t]).map(t => fmt(M.types[t]) + ' ' + t)].join(' · ')}</div></div>`];
  if (n) {
    const tip = o => `${o === 'unknown' ? o : o + ' ' + P[o]}\n${fmt(M.origins[o])} of ${plural(n, 'call')} (${pct(M.origins[o], n)})`;
    const shown = ROLES.filter(o => M.origins[o]);
    facts.push(`<div class="fact"><div class="split">${shown.map(o => `<i class="${o}" style="flex:${M.origins[o]}"${attribute('data-tip', tip(o))}></i>`).join('')}</div>`
      + `<div class="l">haplotype of origin: ${shown.map(o => `<span${attribute('data-tip', tip(o))}><i class="dot ${o}"></i>${o} ${fmt(M.origins[o])}</span>`).join(' &nbsp;')}</div></div>`);
  }
  if (n && O.length) facts.push(`<div class="fact"${attribute('data-tip', `${fmt(M.transmitted)} of ${plural(n, 'call')} (${pct(M.transmitted, n)})`)}><div class="v">${fmt(M.transmitted)}<small> / ${fmt(n)}</small></div><div class="l">transmitted to ≥ 1 of ${O.length} offspring</div></div>`);
  return `<div class="eyebrow">De novo calls · father ${esc(P.father)} · mother ${esc(P.mother)}${M.ref ? ' · on ' + esc(M.ref) : ''}</div><h1>${esc(P.child)}</h1>`
    + `<div class="facts">${facts.join('')}</div><p class="meta">${files.map(f => `<a${attribute('href', './' + encodeURIComponent(f))}>${esc(f)}</a>`).join(' · ')}</p>`
    + `<details class="cmd"><summary>Command</summary><pre>${esc(P.command)}</pre></details>`;
}

function format_steps(M) {
  const ticks = Array.from({length: M.D}, (_, i) => i + 1).map(k => `<b style="left:${(100 * k / M.D).toFixed(2)}%"${attribute('data-tip', fmt(10 ** k) + ' candidates' + (10 ** k <= M.total ? ` (${pct(10 ** k, M.total)} of ${fmt(M.total)})` : ''))}>${format_power(k)}</b>`).join('');
  const rows = [`<div class="step axis"><div class="row"><span></span><span>removed because</span><span class="bar">${ticks}</span><span class="left">left</span><span class="gone">removed</span></div></div>`];
  for (const [i, s] of M.steps.entries()) {
    const width = s.left ? Math.max(0.4, 100 * Math.log10(s.left) / M.D) : 0;
    const tip = i ? `${s.name}\n${fmt(s.left)} left (${pct(s.left, M.total)} of ${fmt(M.total)} candidates)` + (s.removed ? `\n${fmt(s.removed)} removed (${pct(s.removed, s.entering)} of the ${fmt(s.entering)} entering)` : '') : `${s.name}\n${fmt(M.total)} candidates`;
    const row = `<span class="name">${esc(s.name)}</span><span class="why">${esc(s.why)}</span><span class="bar"${attribute('data-tip', tip)}><i style="--w:${width.toFixed(2)}%"></i></span>`
      + `<span class="left">${fmt(s.left)}</span><span class="gone">${s.removed ? '−' + fmt(s.removed) : ''}</span>`;
    if (!s.lines.length) {
      rows.push(`<div class="step"><div class="row">${row}</div></div>`);
      continue;
    }
    const lines = s.lines.map((x, k) => {
      const first = k === 0 || x.who !== s.lines[k - 1].who;
      const tip = x.skip ? `${fmt(x.n)} ${x.unit} skipped before candidates are made; not counted in the bars` : `${x.tip}\n${fmt(x.n)} removed (${pct(x.n, s.entering)} of the ${fmt(s.entering)} entering)`;
      return `<li${attribute('class', first ? 'first' : '')}${attribute('data-tip', tip)}><span class="who">${first ? esc(x.who) : ''}</span><span>${esc(x.why)}</span>`
        + `<span class="rule">${x.rule.map(esc).join('<br>')}</span><span class="gone">${x.skip ? '' : '−'}${fmt(x.n)}</span></li>`;
    });
    rows.push(`<details class="step"><summary>${row}</summary><ul>${lines.join('')}</ul></details>`);
  }
  return `<h2>Filters</h2><p class="lead">Candidates left after each step; a candidate counts once, at the first check it fails.</p><div class="card steps" style="--d:${M.D}">${rows.join('')}</div>`;
}

function format_text(value, tone) {
  if (value.length <= CUT) return `<td${attribute('class', tone)}>${esc(value)}</td>`;
  return `<td${attribute('class', tone)}${attribute('data-tip', value)} tabindex="0"><span class="cut">${esc(value)}</span></td>`;
}

function format_reads(value, tone, tip) {
  const [a, b] = value.split('/').map(Number);
  return `<td class="num ${tone}"${attribute('data-tip', tip)}${attribute('data-k', value)}>${fmt(a)}<span class="den">/${fmt(b)}</span></td>`;
}

function format_vaf(value, what) {
  const [v, n] = value.split('/').map(Number);
  return `${fmt(v)} of ${fmt(n)} informative reads have ${what}` + (n ? ` (vaf ${(v / n).toFixed(2)})` : '');
}

function format_locus(x) {
  if (x.r.chrom === '.') return '<td>.</td>';
  return `<td class="pos">${esc(x.r.chrom)}:${x.r.chrom.length > CUT ? '<wbr>' : ''}${esc(x.r.pos)}</td>`;
}

function format_alleles(x) {
  const {ref, alt} = x.r, cut = Math.max(ref.length, alt.length) > CUT;
  const shown = a => a.length > CUT ? `<span class="cut">${esc(a)}</span>` : esc(a);
  return `<td class="mono"${attribute('data-k', ref + ' ' + alt)}${cut ? attribute('data-tip', ref + ' → ' + alt) + ' tabindex="0"' : ''}>${shown(ref)} → ${shown(alt)}</td>`;
}

function format_origin(x) {
  const haps = x.hap === '.' ? '' : ' · on child ' + (x.hap.includes(',') ? 'haplotypes ' + x.hap.split(',').join(' and ') : 'haplotype ' + x.hap);
  return `<td${attribute('data-tip', (x.role === 'unknown' ? 'parent unknown' : 'from ' + x.r.origin) + haps)}><i class="dot ${x.role}"></i>${x.role}</td>`;
}

function format_offspring(x, k) {
  const status = x.o[k][0], reads = x.o[k].slice(2), [mark, tone, word] = MARKS[status];
  const why = reads !== '.' ? format_vaf(reads, 'the call') : O[k][1] ? 'no unique place counted' : 'no reads: status from the offspring\'s assembly';
  const shown = reads === '.' ? reads : reads.split('/').map(n => fmt(+n)).join('/');
  return `<td class="${tone}"${attribute('data-tip', `${O[k][0]} · ${word}\n${why}`)}${attribute('data-k', 'tnu'.indexOf(status) + ' ' + reads)}><span class="mark">${mark}</span>${shown}</td>`;
}

function list_notes() {
  const notes = [['chrom pos', P.ref ? '1-based position on the reference; . when not placed uniquely' : '1-based position on the child\'s contig'],
    ['ref alt', 'VCF alleles at the place'], ['id', 'h1_112650_1_0: child VCF H1, line 112650, allele 1, edit 0'], ['type', 'SNV or indel'],
    ['filter', 'PASS, or why it is not a call (several joined by ;)']];
  const filters = [...(H.includes('panel') ? ['panel_shared'] : []), ...(P.ref ? REFERENCE : []), SAME + 'ID'];
  notes.push(...filters.map(f => ['filter ' + f, REASONS[f]]));
  notes.push(['origin', 'parent who gave the child the haplotype with the new allele (unknown if both or not known)'],
    ['child father mother', 'reads with the new allele / informative reads (with the new or an other allele)']);
  if (H.includes('panel')) notes.push(['panel', 'panel haplotypes with the new allele / spanning the place']);
  notes.push(['child_site', 'contig:pos (1-based) on the child haplotype of the id'], ['child_change', 'other alleles > new allele, on the child contig (- is an empty allele)']);
  return notes;
}

function list_rules() {
  const [d, r, f] = V.carrier_reads, [n, h] = V.noncarrier_reads;
  return {t: `With reads: ≥ ${d} reads, ≥ ${r} with the call, vaf ≥ ${f}, log10 odds ≥ ${V.min_odds[0]}. Without reads: a haplotype of the offspring assembly has the call`,
    n: `With reads: no read showing only the call over the site and its copies; ≥ ${n} other-allele reads, ≥ ${h} on each haplotype, at the unique place (else the copies); the offspring assembly has an other allele at the unique place (else at every copy) and the call at no copy. Without reads: both haplotypes of the offspring assembly have an other allele`,
    u: 'neither; with reads, an ambiguous place, another copy with the call or a saturated haplotype can also make it uncertain'};
}

function list_columns(rows, word, extra) {
  const notes = Object.fromEntries(list_notes()), variant = P.ref ? 'Variant (reference)' : 'Variant (child contig)';
  const reads = 'Reads, new allele / informative', site = 'On the child haplotype';
  const columns = [{label: 'chrom:pos', tip: notes['chrom pos'], cell: format_locus, group: variant},
    {label: 'ref → alt', tip: notes['ref alt'], cell: format_alleles, group: variant},
    {label: 'type', tip: notes.type, cell: x => `<td>${esc(x.r.type)}</td>`, group: variant},
    {label: 'id', tip: notes.id, cell: x => `<td class="mono dim">${esc(x.id)}</td>`, group: variant},
    {label: 'origin', tip: notes.origin, cell: format_origin, group: 'Haplotype of origin'},
    {label: 'child', tip: notes['child father mother'], cell: x => format_reads(x.r.child, '', format_vaf(x.r.child, 'the new allele')), group: reads},
    ...['father', 'mother'].map((p, k) => ({label: p, tip: notes['child father mother'], group: reads,
      cell: x => format_reads(x.r[p], 'quiet', `${format_vaf(x.r[p], 'the new allele')}\n${fmt(x.copies[k])} more at other copies of the site`)}))];
  if (H.includes('panel')) columns.push({label: 'panel', tip: notes.panel, group: 'Panel haplotypes', cell: x => {
    const [v, n] = x.r.panel.split('/').map(Number);
    return format_reads(x.r.panel, 'quiet', `${fmt(v)} of ${fmt(n)} panel haplotypes spanning the place have the new allele` + (x.tokens.includes('panel_shared') && v === 0 ? '\nthe same event is in the panel' : ''));
  }});
  const group = 'Offspring, status · reads';
  O.forEach(([name], k) => {
    const n = {t: 0, n: 0, u: 0};
    for (const x of rows) ++n[x.o[k][0]];
    const tip = `${name}: ${fmt(n.t)} of ${plural(rows.length, word)} transmitted (${pct(n.t, rows.length)}) · ${fmt(n.n)} not transmitted · ${fmt(n.u)} uncertain`;
    columns.push({label: name, tip, group, cell: x => format_offspring(x, k)});
  });
  if (O.length) columns.push({label: 'total', tip: 'offspring the call is transmitted to', group, cell: x => format_reads(x.o.filter(o => o[0] === 't').length + '/' + O.length, '')});
  columns.push({label: 'child_site', tip: notes.child_site, cell: x => `<td class="mono dim">${esc(x.r.child_site)}</td>`, group: site},
    {label: 'child_change', tip: notes.child_change, cell: x => format_text(x.r.child_change, 'mono dim'), group: site});
  return columns.concat(extra || []);
}

function list_words(x) {
  return [...x.f, x.r.chrom === '.' ? '.' : x.r.chrom + ':' + x.r.pos, x.role, ...x.o.flatMap(o => [MARKS[o[0]][2], o.slice(2)])];
}

function format_table(columns, rows) {
  if (!rows.length) return '<p class="empty">None.</p>';
  const groups = [];
  for (const c of columns) {
    if (groups.length && groups[groups.length - 1][0] === c.group) ++groups[groups.length - 1][1];
    else groups.push([c.group, 1]);
  }
  const cols = groups.map(([, n], i) => `<col span="${n}"${i ? ' class=gap' : ''}>`).join('');
  const head = `<tr class="groups">${groups.map(([g, n]) => `<th colspan="${n}">${esc(g)}</th>`).join('')}</tr>`
    + `<tr>${columns.map(c => `<th${attribute('data-tip', c.tip)}><button type="button">${esc(c.label)}</button></th>`).join('')}</tr>`;
  const body = rows.map(x => `<tr${attribute('id', x.id)}${attribute('data-s', list_words(x).join('\t'))}>${columns.map(c => c.cell(x)).join('')}</tr>`).join('');
  return `<div class="card"><div class="scroll"><table><colgroup>${cols}</colgroup><thead>${head}</thead><tbody>${body}</tbody></table></div></div>`;
}

function format_section(title, total, lead, content) {
  return `<h2>${title}<span class="n" data-total="${fmt(total)}">${fmt(total)}</span></h2><p class="lead">${lead}</p>${content}`;
}

function format_calls(M) {
  const rules = list_rules();
  const key = O.length && M.calls.length ? `<div class="key"><span><b>offspring</b></span>${'tnu'.split('').map(s => `<span${attribute('data-tip', rules[s])}><span class="${MARKS[s][1]}"><span class="mark">${MARKS[s][0]}</span>${MARKS[s][2]}</span></span>`).join('')}</div>` : '';
  return format_section('Calls', M.calls.length, `The records of ${esc(P.name)}.denovo.vcf.gz; all have filter PASS.`, key + format_table(list_columns(M.calls, 'call'), M.calls));
}

function format_groups(M) {
  const where = P.ref ? 'On the reference' : 'On the child contig';
  const link = {label: 'same event as', tip: 'kept call', group: where, cell: x => {
    const id = x.tokens.find(t => t.startsWith(SAME)).slice(SAME.length);
    return `<td class="mono"><a${attribute('href', '#' + id)}>${esc(id)}</a></td>`;
  }};
  const groups = M.groups.map(g => `<details class="group"><summary>${g.key.map(k => `<span class="chip">${esc(k)}</span>`).join('')}`
    + `<span class="n" data-total="${fmt(g.rows.length)}">${fmt(g.rows.length)}</span><span class="why">${esc(g.key.map(k => REASONS[k]).join('; '))}</span></summary>`
    + format_table(list_columns(g.rows, 'row', g.key.includes(SAME + 'ID') ? [link] : []), g.rows) + '</details>');
  return format_section('Other candidates', M.rows.length - M.calls.length, `Rows of ${esc(P.name)}.denovo.tsv that passed the trio checks but are not calls, by filter.`, groups.join('') || '<p class="empty">None.</p>');
}

function format_notes() {
  const rules = list_rules();
  const blocks = [[P.name + '.denovo.tsv', list_notes()]];
  if (O.length) blocks.push(['Offspring', [['transmitted', rules.t], ['not transmitted', rules.n], ['uncertain', rules.u],
    ['reads', 'reads with the call / informative reads; . when not counted'], ['no reads', 'the status comes from the offspring\'s assembly'], ['use', 'statistics only, not used to call']]]);
  blocks.push(['Settings', I.concat(T)]);
  return '<h2>Columns</h2><p class="lead">What the table columns and filter values mean, and the settings of the run.</p><div class="notes-list">'
    + blocks.map(([title, list]) => `<details class="notes"><summary>${esc(title)}</summary><dl>${list.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl></details>`).join('') + '</div>';
}

function format_page(M) {
  return {head: format_header(M), filters: format_steps(M), calls: format_calls(M), other: format_groups(M), columns: format_notes()};
}
</script><script>
// ------ Page ------
const page = format_page(build());
document.title = P.child + ' de novo calls';
document.querySelector('nav a.top').textContent = P.child;
for (const id of ['head', 'filters', 'calls', 'other', 'columns']) document.getElementById(id).innerHTML = page[id];
const q = document.getElementById('q'), tip = document.getElementById('tip');
const order = new Intl.Collator(undefined, {numeric: true});
const WHOLE = /^(chr[0-9a-z]+|(not )?transmitted|uncertain)$/i;
for (const b of document.querySelectorAll('tbody')) [...b.rows].forEach((r, i) => {
  r.dataset.i = i;
  r.words = r.dataset.s.toLowerCase().split('\t');
});
function filter() {
  const terms = (q.value.toLowerCase().match(/not\s+transmitted|\S+/g) || []).map(t => t.replace(/\s+/, ' ')), on = terms.length > 0;
  const hit = r => terms.every(t => r.words.some(w => WHOLE.test(t) ? w === t : w.includes(t)));
  const count = (n, k) => n.textContent = on ? `${k.toLocaleString('en-US')} of ${n.dataset.total}` : n.dataset.total;
  const shown = new Map();
  for (const b of document.querySelectorAll('tbody')) {
    let k = 0;
    for (const r of b.rows) { r.hidden = on && !hit(r); k += !r.hidden; }
    const group = b.closest('details'), section = b.closest('section');
    if (group) {
      count(group.querySelector('.n'), k);
      group.classList.toggle('miss', on && !k);
      if (on && group.dataset.was === undefined) group.dataset.was = group.open ? 1 : '';
      group.open = on ? k > 0 : !!group.dataset.was;
      if (!on) delete group.dataset.was;
    }
    shown.set(section, (shown.get(section) || 0) + k);
  }
  for (const [section, k] of shown) count(section.querySelector('h2 .n'), k);
}
q.addEventListener('input', filter);
addEventListener('keydown', e => {
  if (e.key === '/' && e.target !== q) { e.preventDefault(); q.focus(); }
  else if (e.key === 'Escape' && e.target === q) { q.value = ''; filter(); q.blur(); }
});
function sort(th) {
  const body = th.closest('table').tBodies[0], i = th.cellIndex;
  const next = {ascending: 'descending', descending: 'none'}[th.getAttribute('aria-sort')] || 'ascending';
  for (const h of th.parentNode.cells) h.removeAttribute('aria-sort');
  if (next !== 'none') th.setAttribute('aria-sort', next);
  const key = r => r.cells[i].dataset.k ?? r.cells[i].textContent, d = next === 'descending' ? -1 : 1;
  body.append(...[...body.rows].sort((a, b) => next === 'none' ? a.dataset.i - b.dataset.i : d * order.compare(key(a), key(b))));
}
function reveal() {
  let r;
  try { r = document.getElementById(decodeURIComponent(location.hash.slice(1))); } catch { return; }
  if (!r || r.tagName !== 'TR') return;
  if (r.hidden) { q.value = ''; filter(); }
  const group = r.closest('details');
  if (group) group.open = true;
  r.scrollIntoView({block: 'center'});
}
document.addEventListener('click', e => {
  const b = e.target.closest('th button'), a = e.target.closest('a[href^="#"]');
  if (b) sort(b.parentNode);
  if (a && a.hash === location.hash) reveal();
});
addEventListener('hashchange', reveal);
const links = new Map([...document.querySelectorAll('nav a:not(.top)')].map(a => [a.hash.slice(1), a]));
const seen = new IntersectionObserver(es => es.forEach(e => e.isIntersecting &&
  links.forEach((a, id) => a.classList.toggle('on', id === e.target.id))), {rootMargin: '-35% 0px -60% 0px'});
document.querySelectorAll('section').forEach(s => seen.observe(s));
let tipped = null;
function show(e) {
  const t = e.target.closest?.('[data-tip]');
  if (t !== tipped) { tipped = t; if (t) tip.textContent = t.dataset.tip; }
  tip.classList.toggle('on', !!t);
  if (!t) return;
  const r = t.getBoundingClientRect(), w = tip.offsetWidth, h = tip.offsetHeight;
  const x = e.type === 'focusin' ? r.left : e.clientX + 14, y = e.type === 'focusin' ? r.bottom + 6 : e.clientY + 18;
  tip.style.left = `${Math.max(8, Math.min(x, innerWidth - w - 8))}px`;
  tip.style.top = `${y + h + 8 > innerHeight ? (e.type === 'focusin' ? r.top : e.clientY) - h - 10 : y}px`;
}
document.addEventListener('mousemove', show);
document.addEventListener('focusin', show);
addEventListener('scroll', () => { tipped = null; tip.classList.remove('on'); }, true);
addEventListener('beforeprint', () => document.querySelectorAll('details').forEach(d => d.open = true));
reveal();
</script></body></html>
)HTML";

void CallWriter::write_html(const std::string& file, const std::string& command_line) const {
    using gapfill_html::json_string;
    const DenovoOpts& opts = filter_.opts_;
    const Child& child = filter_.children_[child_];
    std::ostringstream data;
    const auto write_list = [&](const auto& items, const auto& write_item) {
        data << '[';
        for (size_t i = 0; i < items.size(); ++i) {
            if (i) data << ',';
            write_item(items[i]);
        }
        data << ']';
    };
    const auto write_text = [&](const std::string& text) { data << json_string(text); };
    const auto write_pair = [&](const std::pair<std::string, std::string>& pair) { data << '[' << json_string(pair.first) << ',' << json_string(pair.second) << ']'; };
    const auto format_setting = [](const auto&... values) {
        std::string text;
        const auto append_number = [&](auto value) {
            constexpr size_t NUMBER_CHARS = 32;
            char number[NUMBER_CHARS];
            if (!text.empty()) text += ',';
            text.append(number, std::to_chars(number, number + NUMBER_CHARS, value).ptr);
        };
        (append_number(values), ...);
        return text;
    };
    std::array<uint64_t, STATUS_COUNT> statuses = child.dropped;
    for (const Candidate& c : filter_.cands_) {
        if (c.child == child_) ++statuses[c.status];
    }
    std::vector<std::pair<std::string, int>> offspring;
    for (const Sample& s : filter_.offspring_) {
        if (s.parent == child.genome.name) offspring.emplace_back(s.name, !s.reads.empty());
    }
    const auto join = [](const std::vector<std::string>& files) {
        std::string text;
        for (const std::string& file : files) text += (text.empty() ? "" : ",") + file;
        return text;
    };
    std::vector<std::pair<std::string, std::string>> inputs;
    for (const auto& [option, value] : {std::pair<std::string, std::string>{"-i", opts.input}, {"--vcf", join(child.vcfs)}, {"--vcf_genome", join(child.vcf_genomes)}, {"--offspring", opts.offspring}, {"--panel", opts.panel}, {"--ref", opts.ref}}) {
        if (!value.empty()) inputs.emplace_back(option, value);
    }
    const std::vector<std::pair<std::string, std::string>> thresholds{
        {"--child_reads", format_setting(opts.child_reads.reads, opts.child_reads.vaf)},
        {"--parent_reads", format_setting(opts.parent_reads.others, opts.parent_reads.reads, opts.parent_reads.vaf)},
        {"--max_len", format_setting(opts.max_len)},
        {"--flank", format_setting(opts.flank)},
        {"--min_mapq", format_setting(opts.min_mapq)},
        {"--ident", format_setting(opts.ident)},
        {"--span", format_setting(opts.span)},
        {"--copy_ident", format_setting(opts.copy_ident)},
        {"--copy_flank", format_setting(opts.copy_flank)},
        {"--max_copies", format_setting(opts.max_copies)},
        {"--child_indel", format_setting(opts.child_indel.depth, opts.child_indel.reads, opts.child_indel.vaf)},
        {"--child_snv", format_setting(opts.child_snv)},
        {"--min_odds", format_setting(opts.min_odds)},
        {"--read_pad", format_setting(opts.read_pad)},
        {"--carrier_reads", format_setting(opts.carrier_reads.depth, opts.carrier_reads.reads, opts.carrier_reads.vaf)},
        {"--noncarrier_reads", format_setting(opts.noncarrier_reads.depth, opts.noncarrier_reads.hap_depth)}};
    // ------ Page data ------
    data << "const P={child:" << json_string(child.genome.name) << ",father:" << json_string(filter_.names_[0]) << ",mother:" << json_string(filter_.names_[1])
         << ",ref:" << json_string(std::filesystem::path(opts.ref).filename().string()) << ",name:" << json_string(std::filesystem::path(child.prefix).filename().string())
         << ",command:" << json_string(command_line) << ",context:" << MIN_CONTEXT << ",max_allele:" << MAX_ALLELE << ",repeat_flank:" << REPEAT_FLANK << "};\nconst X=";
    write_list(child.skipped, [&](uint64_t n) { data << n; });
    data << ";\nconst S=";
    write_list(statuses, [&](uint64_t n) { data << n; });
    data << ";\nconst O=";
    write_list(offspring, [&](const std::pair<std::string, int>& s) { data << '[' << json_string(s.first) << ',' << s.second << ']'; });
    data << ";\nconst H=";
    write_list(columns_, write_text);
    data << ";\nconst C=[";
    for (size_t i = 0; i < rows_.size(); ++i) {
        const Candidate& c = filter_.cands_[rows_[i].cand];
        data << (i ? ",{f:" : "{f:");
        write_list(rows_[i].fields, write_text);
        data << ",hap:" << json_string(rows_[i].hap) << ",role:" << json_string(c.origin < 0 ? "unknown" : c.origin ? "mother" : "father") << ",copies:[" << c.copy_v[0] << ',' << c.copy_v[1] << "],o:";
        write_list(c.offspring, [&](const Transmission& t) { data << json_string(format_transmission(t)); });
        data << '}';
    }
    data << "];\nconst I=";
    write_list(inputs, write_pair);
    data << ";\nconst T=";
    write_list(thresholds, write_pair);
    data << ";\n";
    std::string script;
    for (const char ch : data.str()) script += ch == '<' ? std::string_view("\\u003c") : std::string_view(&ch, 1);
    SAVE out(file, static_cast<uint32_t>(opts.threads));
    out.save(PAGE_TOP);
    out.save(script);
    out.save(PAGE_SCRIPT);
}

CallWriter::Window CallWriter::select_window_(const Candidate& c) const {
    const Genome& g = filter_.children_[child_].genome;
    const int first = filter_.find_first_hap_(c);
    std::array<int, 2> haps{0, 1};
    const auto rank = [&](int h) { return std::make_tuple(!(c.carriers >> h & 1), !c.positive[h], h != first, h); };
    std::sort(haps.begin(), haps.end(), [&](int x, int y) { return rank(x) < rank(y); });
    for (int h : haps) {
        const Locus& at = c.strict[CHILD][h];
        if (!at.placed() || g.fetch(h, at.contig, at.start, at.end) != (at.rev ? revcomp(c.alt) : c.alt)) continue;
        const int64_t lo = std::max<int64_t>(0, at.start - BAM_FLANK), hi = std::min(g.length(h, at.contig), at.end + BAM_FLANK);
        return {g.fetch(h, at.contig, lo, hi), &g, static_cast<uint8_t>(h), at.contig, lo, hi, at.start - lo, at.end - lo, at.rev, false};
    }
    const Genome& source = filter_.children_[child_].find_vcf_genome();
    const Bubble& b = filter_.bubbles_[c.bubble];
    Context context = fetch_context(source, c, b, BAM_FLANK);
    const int64_t bubble = context.start - c.offset, lo = b.pos - bubble;
    const int64_t hi = b.pos + static_cast<int64_t>(b.ref.size() + context.seq.size() - b.alt.size()) - bubble;
    return {std::move(context.seq), &source, c.hap, c.contig, lo, hi, context.start, context.end, false, true};
}

void CallWriter::write_reads(const std::string& fasta, const std::string& bam, const ReadStore& store, ThreadPool& pool) const {
    static const char* const LABELS[] = {"new", "other", "unknown"};
    const DenovoOpts& opts = filter_.opts_;
    const Child& child = filter_.children_[child_];
    std::vector<Window> windows;
    std::string header = "@HD\tVN:1.6\tSO:coordinate\n";
    {
        SAVE out(fasta);
        for (const Row& row : rows_) {
            const Candidate& c = filter_.cands_[row.cand];
            const Window& w = windows.emplace_back(select_window_(c));
            const bool hap_known = !w.reconstructed || child.vcf_genomes.size() != 1;
            out.save(">" + c.id() + " ctg=" + w.genome->contigs[w.hap][w.contig].name + ":" + std::to_string(w.lo + 1) + "-" + std::to_string(w.hi) + " strand=" + (w.rev ? "-" : "+")
                     + " hap=" + (hap_known ? child.genome.name + ".hap" + std::to_string(w.hap + 1) : std::string(".")) + " allele=" + std::to_string(w.start + 1) + "-" + std::to_string(w.end)
                     + (!opts.ref.empty() && row.rank != UINT32_MAX ? " ref=" + row.chrom + ":" + std::to_string(row.pos) : "") + (w.reconstructed ? " source=reconstructed" : "") + "\n");
            out.save(w.seq);
            out.save("\n");
            header += "@SQ\tSN:" + c.id() + "\tLN:" + std::to_string(w.seq.size()) + "\n";
        }
    }
    if (rows_.empty()) SAVE(fasta + ".fai");
    else if (fai_build(fasta.c_str()) != 0) exit_error("Write error: " + fasta + ".fai", Exit::io);
    std::vector<std::string> people{"3_pat_" + filter_.names_[0], "2_mat_" + filter_.names_[1]};  // the number prefix orders the groups in IGV
    for (const Child& x : filter_.children_) people.push_back("1_child_" + x.genome.name);
    for (const Sample& s : filter_.offspring_) people.push_back("4_offspring_" + s.name);
    for (size_t p = 0; p < people.size(); ++p) {
        if (p < PARENTS || p == PARENTS + child_ || (p >= PARENTS + filter_.children_.size() && filter_.offspring_[p - PARENTS - filter_.children_.size()].parent == child.genome.name)) header += "@RG\tID:" + people[p] + "\tSM:" + people[p] + "\n";
    }
    header += "@PG\tID:kinasm\tPN:kinasm\n";
    const std::string index_file = bam + ".bai";
    htsFile* out = sam_open(bam.c_str(), "wb");
    if (out && opts.threads > 1) hts_set_threads(out, std::min<int>(static_cast<int>(opts.threads), HTS_MAX_THREADS));
    sam_hdr_t* hdr = out ? sam_hdr_parse(header.size(), header.c_str()) : nullptr;
    if (hdr == nullptr || sam_hdr_write(out, hdr) < 0 || sam_idx_init(out, hdr, 0, index_file.c_str()) < 0) exit_error("Write error: " + bam, Exit::io);
    // ------ Align each call's reads to its window ------
    uint64_t reads = 0, unaligned = 0, reconstructed = 0;
    for (size_t r = 0; r < rows_.size(); ++r) {
        const Candidate& c = filter_.cands_[rows_[r].cand];
        const Window& w = windows[r];
        reconstructed += w.reconstructed;
        const MmIndex index(w.seq, c.id(), READS, pool);
        std::vector<std::pair<std::tuple<int64_t, bool, uint16_t, uint64_t, uint64_t>, bam1_t*>> records(c.used.size());
        pool.parallel_for(c.used.size(), [&](size_t k, size_t worker) {
            const UsedRead& u = c.used[k];
            const aligner::ReadRec& read = store[u.person].at(u.name);
            const std::vector<Hit> hits = index.map(read.seq, read.name.c_str(), worker);
            const auto hit = std::find_if(hits.begin(), hits.end(), [](const Hit& x) { return x.primary; });
            const bool mapped = hit != hits.end(), rev = mapped && hit->rev;
            std::string seq = rev ? revcomp(read.seq) : read.seq, qual = read.qual;
            if (rev) std::reverse(qual.begin(), qual.end());
            for (char& q : qual) q = static_cast<char>(q - PHRED_OFFSET);
            std::vector<uint32_t> cigar;
            if (mapped) {
                const int64_t head = rev ? hit->qlen - hit->qe : hit->qs, tail = rev ? hit->qs : hit->qlen - hit->qe;
                if (head > 0) cigar.push_back(bam_cigar_gen(head, BAM_CSOFT_CLIP));
                cigar.insert(cigar.end(), hit->cigar.begin(), hit->cigar.end());
                if (tail > 0) cigar.push_back(bam_cigar_gen(tail, BAM_CSOFT_CLIP));
            }
            const int64_t pos = mapped ? hit->ts : w.start;
            bam1_t* b = bam_init1();
            bam_set1(b, read.name.size(), read.name.c_str(), mapped ? (rev ? BAM_FREVERSE : 0) : BAM_FUNMAP, static_cast<int32_t>(r), pos, mapped ? hit->mapq : 0,
                     cigar.size(), cigar.data(), -1, -1, 0, seq.size(), seq.c_str(), qual.empty() ? nullptr : qual.c_str(), 0);
            const std::string& group = people[u.person];
            const char* label = LABELS[u.label == 'v' ? 0 : u.label == 'r' ? 1 : 2];
            const char* source = u.source == ReadSource::SITE ? "site" : "copy";
            bam_aux_append(b, "RG", 'Z', static_cast<int>(group.size() + 1), reinterpret_cast<const uint8_t*>(group.c_str()));
            bam_aux_append(b, "YA", 'Z', static_cast<int>(std::strlen(label) + 1), reinterpret_cast<const uint8_t*>(label));
            bam_aux_append(b, "YL", 'Z', static_cast<int>(std::strlen(source) + 1), reinterpret_cast<const uint8_t*>(source));
            records[k] = {{pos, rev, u.person, u.serial, u.name}, b};
        });
        std::sort(records.begin(), records.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        for (const auto& [key, b] : records) {
            if (sam_write1(out, hdr, b) < 0) exit_error("Write error: " + bam, Exit::io);
            unaligned += (b->core.flag & BAM_FUNMAP) != 0;
            bam_destroy1(b);
        }
        reads += records.size();
    }
    if (sam_idx_save(out) < 0 || sam_close(out) < 0) exit_error("Write error: " + bam, Exit::io);
    sam_hdr_destroy(hdr);
    log_stream() << "  - Windows: " << rows_.size() << " (" << reconstructed << " reconstructed), reads: " << reads << " (" << unaligned << " not aligned)\n";
}
