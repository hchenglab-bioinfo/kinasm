#include "../include/sexchr_kmers.hpp"

#include "../include/ThreadPool.hpp"
#include "../include/logger.hpp"
#include "../include/progress_tracker.hpp"

#include <fnmatch.h>
#include <htslib/bgzf.h>
#include <htslib/kseq.h>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cstdio>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

KSEQ_INIT(BGZF*, bgzf_read)


namespace {

#include "chm13v2.0_sexchr_kmers.inc"  // SEXCHR_KMERS_LIBRARY, SEXCHR_KMERS_SPACING, SEXCHR_KMERS[]

constexpr int K = 31;
constexpr uint64_t KMER_MASK = (uint64_t{1} << (2 * K)) - 1;

constexpr std::array<uint8_t, 256> NT4 = [] {
    std::array<uint8_t, 256> code{};
    code.fill(4);
    code['A'] = code['a'] = 0;
    code['C'] = code['c'] = 1;
    code['G'] = code['g'] = 2;
    code['T'] = code['t'] = 3;
    return code;
}();

// Calls visit(position, canonical k-mer) for every k-mer of a sequence without N
template <class F>
void for_each_kmer(std::string_view sequence, F&& visit) {
    uint64_t forward = 0, reverse = 0;
    int valid = 0;
    for (size_t i = 0; i < sequence.size(); ++i) {
        const uint64_t code = NT4[static_cast<uint8_t>(sequence[i])];
        if (code > 3) {
            valid = 0;
            continue;
        }
        forward = ((forward << 2) | code) & KMER_MASK;
        reverse = (reverse >> 2) | ((3 - code) << (2 * K - 2));
        valid = std::min(valid + 1, K);
        if (valid == K) visit(i + 1 - K, std::min(forward, reverse));
    }
}

// sexchr << 62 | k-mer
struct KmerTable {
    std::vector<uint64_t> slots;
    int shift{0};

    explicit KmerTable(std::span<const uint64_t> entries) {
        const size_t size = std::bit_ceil(2 * entries.size());
        shift = 64 - std::countr_zero(size);
        slots.assign(size, 0);
        for (const uint64_t entry : entries) {
            size_t slot = home_slot(entry & KMER_MASK);
            while (slots[slot]) slot = (slot + 1) & (size - 1);
            slots[slot] = entry;
        }
    }
    size_t home_slot(uint64_t kmer) const { return (kmer * 0x9E3779B97F4A7C15ULL) >> shift; }

    size_t find(uint64_t kmer) const {
        for (size_t slot = home_slot(kmer); slots[slot]; slot = (slot + 1) & (slots.size() - 1)) {
            if ((slots[slot] & KMER_MASK) == kmer) return slot;
        }
        return SIZE_MAX;
    }
};

// 1 chrX, 2 chrY (names matching --chrx / --chry), 4 any other
struct Sequence { std::string bases; uint8_t sexchr; };
std::vector<Sequence> read_sequences(const std::string& path, const SexKmersOpts& options, bool first) {
    const auto matches = [](const std::vector<std::string>& patterns, const char* name) {
        return std::any_of(patterns.begin(), patterns.end(), [&](const std::string& pattern) { return fnmatch(pattern.c_str(), name, 0) == 0; });
    };
    std::vector<Sequence> sequences;
    BGZF* file = bgzf_open(path.c_str(), "r");
    if (!file) {
        error_stream() << "cannot open " << path << '\n';
        std::exit(1);
    }
    if (options.threads > 1) bgzf_mt(file, options.threads, 0);
    kseq_t* record = kseq_init(file);
    while (kseq_read(record) >= 0) {
        const uint8_t sexchr = matches(options.chrx, record->name.s) ? 1 : matches(options.chry, record->name.s) ? 2 : 4;
        sequences.push_back({std::string(record->seq.s, record->seq.l), sexchr});
    }
    kseq_destroy(record);
    bgzf_close(file);

    uint64_t bp[3] = {0, 0, 0};
    for (const Sequence& sequence : sequences) {
        if (sequence.sexchr < 4) bp[sequence.sexchr] += sequence.bases.size();
    }
    log_stream() << "  - " << path << ": chrX " << bp[1] << " bp, chrY " << bp[2] << " bp\n";
    if (first && (bp[1] == 0 || bp[2] == 0)) {
        error_stream() << "no chrX or no chrY in " << path << ": check --chrx and --chry\n";
        std::exit(1);
    }
    return sequences;
}

}  // namespace


const char* sexchr_kmers_library() { return SEXCHR_KMERS_LIBRARY; }

std::array<uint32_t, 2> count_sexchr_bp(std::string_view sequence) {
    static const KmerTable table(SEXCHR_KMERS);
    uint64_t hits[2] = {0, 0};
    for_each_kmer(sequence, [&](size_t, uint64_t kmer) {
        const size_t slot = table.find(kmer);
        if (slot != SIZE_MAX) ++hits[(table.slots[slot] >> 62) - 1];
    });
    const auto covered = [&](uint64_t n) { return static_cast<uint32_t>(std::min<uint64_t>(n * SEXCHR_KMERS_SPACING, sequence.size())); };
    return {covered(hits[0]), covered(hits[1])};
}

void write_sexchr_kmers(const SexKmersOpts& options, const std::string& command_line) {
    stage_stream() << "Finding the k-mers found only on chrX or only on chrY ...\n";
    const uint64_t spacing = (options.spacing + options.step - 1) / options.step * options.step;

    // ------------------------------------------------ Candidates every --step bp on chrX and chrY of the first FASTA ------------------------------------------------
    std::vector<Sequence> sequences = read_sequences(options.ref[0], options, true);
    struct Candidate { uint64_t entry; uint32_t sequence; uint64_t pos; };  // sexchr << 62 | k-mer
    std::vector<Candidate> candidates;
    for (uint32_t s = 0; s < sequences.size(); ++s) {
        if (sequences[s].sexchr == 4) continue;
        for_each_kmer(sequences[s].bases, [&](size_t pos, uint64_t kmer) {
            if (pos % options.step == 0) candidates.push_back({static_cast<uint64_t>(sequences[s].sexchr) << 62 | kmer, s, pos});
        });
    }
    std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
        return std::make_tuple(a.entry & KMER_MASK, a.sequence, a.pos) < std::make_tuple(b.entry & KMER_MASK, b.sequence, b.pos);
    });
    candidates.erase(std::unique(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) { return (a.entry & KMER_MASK) == (b.entry & KMER_MASK); }), candidates.end());
    if (candidates.empty()) {
        error_stream() << "no k-mer without N on chrX or chrY of " << options.ref[0] << '\n';
        std::exit(1);
    }
    std::vector<uint64_t> entries(candidates.size());
    for (size_t i = 0; i < candidates.size(); ++i) entries[i] = candidates[i].entry;
    const KmerTable table(entries);

    // ------------------------------------------------ Where each candidate occurs in all FASTAs ------------------------------------------------
    std::vector<std::atomic<uint8_t>> seen(table.slots.size());
    ThreadPool pool(options.threads);
    for (size_t f = 0; f < options.ref.size(); ++f) {
        if (f > 0) {
            sequences = {}; 
            sequences = read_sequences(options.ref[f], options, false);
        }
        ProgressTracker progress(sequences.size());
        pool.parallel_for(sequences.size(), [&](size_t s) {
            for_each_kmer(sequences[s].bases, [&](size_t, uint64_t kmer) {
                const size_t slot = table.find(kmer);
                if (slot != SIZE_MAX) seen[slot].fetch_or(sequences[s].sexchr, std::memory_order_relaxed);
            });
            progress.hit();
        });
        progress.finish();
    }

    // ------------------------------------------------ Keep those found only on their chromosome, one per --spacing bp along it ------------------------------------------------
    std::vector<Candidate> specific;
    for (const Candidate& candidate : candidates) {
        if (seen[table.find(candidate.entry & KMER_MASK)] == candidate.entry >> 62) specific.push_back(candidate);
    }
    std::sort(specific.begin(), specific.end(), [](const Candidate& a, const Candidate& b) { return std::tie(a.sequence, a.pos) < std::tie(b.sequence, b.pos); });
    std::vector<uint64_t> kept;
    size_t counts[3] = {0, 0, 0};
    uint32_t last_sequence = UINT32_MAX;
    uint64_t next_pos = 0;
    for (const Candidate& candidate : specific) {
        if (candidate.sequence == last_sequence && candidate.pos < next_pos) continue;
        last_sequence = candidate.sequence;
        next_pos = candidate.pos + spacing;
        kept.push_back(candidate.entry);
        ++counts[candidate.entry >> 62];
    }
    if (counts[1] == 0 || counts[2] == 0) {
        error_stream() << "no k-mer found only on chrX, or none only on chrY: check --chrx and --chry\n";
        std::exit(1);
    }
    std::sort(kept.begin(), kept.end(), [](uint64_t a, uint64_t b) { return (a & KMER_MASK) < (b & KMER_MASK); });

    // ------------------------------------------------ Write ------------------------------------------------
    FILE* out = std::fopen(options.output.c_str(), "w");
    if (!out) {
        error_stream() << "cannot write " << options.output << '\n';
        std::exit(1);
    }
    std::fprintf(out, "// Library %s: canonical %d-mers found only on chrX, or only on chrY, of the FASTAs\n", options.library.c_str(), K);
    std::fprintf(out, "// Written by: %s\n", command_line.c_str());
    std::fprintf(out, "// %zu chrX and %zu chrY k-mers, one per %llu bp along each chromosome; do not edit\n", counts[1], counts[2], static_cast<unsigned long long>(spacing));
    std::string name;  // as a C++ string literal
    for (const char c : options.library) name += c == '"' || c == '\\' ? std::string{'\\', c} : std::string{c};
    std::fprintf(out, "constexpr const char* SEXCHR_KMERS_LIBRARY = \"%s\";\n", name.c_str());
    std::fprintf(out, "constexpr uint64_t SEXCHR_KMERS_SPACING = %llu;\n", static_cast<unsigned long long>(spacing));
    std::fprintf(out, "constexpr uint64_t SEXCHR_KMERS[] = {  // sexchr << 62 | k-mer (A0 C1 G2 T3, first base highest); sexchr 1 chrX, 2 chrY\n");
    for (size_t i = 0; i < kept.size(); ++i) std::fprintf(out, "0x%016llxULL,%c", static_cast<unsigned long long>(kept[i]), i % 4 == 3 || i + 1 == kept.size() ? '\n' : ' ');
    std::fprintf(out, "};\n");
    std::fclose(out);
    log_stream() << "  - Written " << options.output << ": " << counts[1] << " chrX and " << counts[2] << " chrY k-mers, one per " << spacing << " bp\n";
}
