#include "input_check.hpp"
#include "GZ_chunk_reader.hpp"
#include "gfa_ctg_collapser.hpp"
#include "gfa_name_check.hpp"
#include "gfa_parser.hpp"
#include "logger.hpp"
#include "sys.hpp"

#include <htslib/bgzf.h>
#include <htslib/kseq.h>
#include <htslib/sam.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <map>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

KSEQ_INIT(BGZF*, bgzf_read)

namespace input_check {

// ------ Files ------

std::vector<std::string> split_files(const std::string& cell, const std::string& where, Exit code) {
    std::vector<std::string> files;
    if (cell.empty()) return files;
    std::stringstream list(cell);
    for (std::string file; std::getline(list, file, ',');) files.push_back(file);
    if (cell.back() == ',' || std::count(files.begin(), files.end(), "")) exit_error(where + ": an empty file name in " + cell, code);
    return files;
}

void check_input_file(const std::string& file) {
    struct stat st{};
    if (stat(file.c_str(), &st) != 0) exit_file_error(file);
    if (!S_ISREG(st.st_mode)) exit_error(file + ": not a regular file", Exit::input);
    if (st.st_size == 0) exit_error(file + " is empty", Exit::input);
    if (access(file.c_str(), R_OK) != 0) exit_error(file + " is not readable", Exit::io);
}

void check_distinct_files(const std::vector<std::string>& files, Exit code) {
    std::map<std::pair<dev_t, ino_t>, std::string> seen;
    for (const std::string& file : files) {
        struct stat st{};
        if (stat(file.c_str(), &st) != 0) exit_file_error(file);
        const auto [it, added] = seen.emplace(std::make_pair(st.st_dev, st.st_ino), file);
        if (!added) exit_error(file + " and " + it->second + " are the same file; give each file once", code);
    }
}

void check_output_file(const std::string& output, const std::vector<std::string>& inputs) {
    struct stat out{};
    if (output.empty() || output == "-" || stat(output.c_str(), &out) != 0) return;
    for (const std::string& input : inputs) {
        struct stat in{};
        if (stat(input.c_str(), &in) == 0 && in.st_dev == out.st_dev && in.st_ino == out.st_ino) exit_error(output + " is also an input (" + input + "); give another output file", Exit::usage);
    }
}

void check_fasta(const std::string& file, const std::string& option) {
    check_input_file(file);
    GzChunkReader in(file);
    std::string header, bases;
    if (!in.readLine(header) || !header.starts_with('>') || !in.readLine(bases) || bases.empty() || !std::isalpha(static_cast<unsigned char>(bases[0]))) {
        exit_error(option + " " + file + ": no FASTA record with bases at the start", Exit::input);
    }
}

// ------ Reads ------

static void check_read_file(const std::string& file) {
    check_input_file(file);
    BGZF* fp = bgzf_open(file.c_str(), "r");
    if (!fp) exit_file_error(file);
    kseq_t* ks = kseq_init(fp);
    const int ret = kseq_read(ks);
    const size_t length = ret >= 0 ? ks->seq.l : 0;
    kseq_destroy(ks);
    bgzf_close(fp);
    if (ret < -1) exit_kseq_error(file, ret);
    if (ret < 0 || length == 0) exit_error(file + ": no FASTA or FASTQ read with bases at the start", Exit::input);
}

std::string find_bam_index(const std::string& bam) {
    const std::string stem = bam.substr(0, bam.rfind('.'));
    for (const std::string& index : {bam + ".csi", stem + ".csi", bam + ".bai", stem + ".bai"}) {
        if (std::filesystem::exists(index)) return index;
    }
    return {};
}

void check_bam(const std::string& bam, const ContigLengths& contigs, const std::string& assembly) {
    check_input_file(bam);
    samFile* fp = sam_open(bam.c_str(), "r");
    if (!fp) exit_file_error(bam);
    sam_hdr_t* header = sam_hdr_read(fp);
    if (!header) exit_error(bam + ": not a BAM file", Exit::input);
    const std::string index_file = find_bam_index(bam);
    hts_idx_t* index = index_file.empty() ? nullptr : sam_index_load3(fp, bam.c_str(), index_file.c_str(), HTS_IDX_SILENT_FAIL);
    kstring_t order = KS_INITIALIZE;
    const bool sorted = sam_hdr_find_tag_hd(header, "SO", &order) == 0 && std::string(order.s) == "coordinate";
    ks_free(&order);
    if (sam_hdr_nref(header) == 0) exit_error(bam + " has no @SQ lines: a BAM column is reads aligned to ctg1, ctg2; convert an unaligned BAM with samtools fastq", Exit::input);
    if (!sorted) exit_error(bam + " is not sorted by coordinate: run samtools sort and samtools index", Exit::input);
    if (!index) exit_error(bam + (index_file.empty() ? " has no index: run samtools index" : ": cannot read its index " + index_file), Exit::input);
    std::unordered_map<std::string, uint64_t> length_of(contigs.begin(), contigs.end());
    for (int tid = 0; tid < sam_hdr_nref(header); ++tid) {
        const auto found = length_of.find(sam_hdr_tid2name(header, tid));
        const uint64_t length = static_cast<uint64_t>(sam_hdr_tid2len(header, tid));
        if (found == length_of.end() || found->second != length) exit_error(bam + " is not aligned to " + assembly + ": @SQ " + sam_hdr_tid2name(header, tid) + " of " + std::to_string(length) + " bp is not one of its contigs", Exit::input);
        length_of.erase(found);
    }
    const auto missing = std::find_if(contigs.begin(), contigs.end(), [&](const auto& contig) { return length_of.count(contig.first) > 0; });
    if (missing != contigs.end()) exit_error(bam + " is not aligned to all of " + assembly + ": contig " + missing->first + " has no @SQ line; align the reads to ctg1 and ctg2 together", Exit::input);
    hts_idx_destroy(index);
    sam_hdr_destroy(header);
    sam_close(fp);
}

ReadSet select_reads(const table_reader::Row& row, Reads kind, const std::string& table) {
    const bool hifi = kind == Reads::hifi;
    const std::string& bam = hifi ? row.hifi_bam : row.ont_bam;
    const std::string column = std::string(READS_NAMES[static_cast<int>(kind)]) + (bam.empty() ? "" : "_bam");
    return {split_files(bam.empty() ? (hifi ? row.hifi : row.ont) : bam, table + ": " + row.sample + ": " + column, Exit::input), !bam.empty()};
}

// The first read of each read file; each BAM against the row's ctg1 and ctg2, read once for all
void check_reads(const table_reader::Row& row, const std::vector<ReadSet>& sets, const std::string& table) {
    std::vector<std::string> bams;
    for (const ReadSet& reads : sets) {
        if (reads.bam) bams.insert(bams.end(), reads.files.begin(), reads.files.end());
        else for (const std::string& file : reads.files) check_read_file(file);
    }
    if (bams.empty()) return;
    if (row.ctg1.empty() || row.ctg2.empty()) exit_error(table + ": " + row.sample + ": a BAM needs ctg1 and ctg2, the contigs its reads are aligned to", Exit::input);
    ContigLengths contigs = read_contig_lengths(row.ctg1);
    const ContigLengths other = read_contig_lengths(row.ctg2);
    contigs.insert(contigs.end(), other.begin(), other.end());
    for (const std::string& bam : bams) check_bam(bam, contigs, row.ctg1 + ", " + row.ctg2);
}

void note_unused_reads(const table_reader::SampleTable& table, const std::vector<std::string>& used, const std::string& command) {
    std::string unused;
    for (const std::string& column : table_reader::READ_COLUMNS) {
        if (table.has_column(column) && !std::count(used.begin(), used.end(), column)) unused += " " + column;
    }
    if (!unused.empty()) log_stream() << "  - " << table.file << ": not used by " << command << ":" << unused << "\n";
    for (const table_reader::Row& row : table.rows) {
        if (!row.hifi.empty() && !row.hifi_bam.empty() && std::count(used.begin(), used.end(), "hifi_bam")) log_stream() << "  - " << row.sample << ": hifi is not used, hifi_bam is\n";
        if (!row.ont.empty() && !row.ont_bam.empty() && std::count(used.begin(), used.end(), "ont_bam")) log_stream() << "  - " << row.sample << ": ont is not used, ont_bam is\n";
    }
}

// ------ Assemblies ------

bool is_fasta(const std::string& assembly) {
    BGZF* fp = bgzf_open(assembly.c_str(), "r");
    if (!fp) exit_file_error(assembly);
    const bool fasta = bgzf_peek(fp) == '>';
    bgzf_close(fp);
    return fasta;
}

// Calls on_contig on each contig of a FASTA or GFA until it returns false; returns the calls
size_t read_contigs(const std::string& assembly, const std::function<bool(std::string_view name, std::string_view seq)>& on_contig, bool lengths) {
    size_t count = 0;
    if (is_fasta(assembly)) {
        BGZF* fp = bgzf_open(assembly.c_str(), "r");
        kseq_t* ks = kseq_init(fp);
        int ret = 0;
        while ((ret = kseq_read(ks)) >= 0 && ++count && on_contig(std::string_view(ks->name.s, ks->name.l), std::string_view(ks->seq.s, ks->seq.l))) {}
        kseq_destroy(ks);
        bgzf_close(fp);
        if (ret < -1) exit_kseq_error(assembly, ret);
        return count;
    }
    GzChunkReader in(assembly);
    for (std::string line; in.readLine(line);) {
        if (line.empty() || line[0] != 'S') continue;
        const gfa_name_check::SFields s = gfa_name_check::read_s_fields(line);
        if (lengths) parse_segment_length(line, assembly);
        else if (s.seq == "*" || s.seq.empty()) exit_error(assembly + ": S " + std::string(s.name) + " has no sequence; give a GFA with sequences", Exit::input);
        ++count;
        if (!on_contig(s.name, s.seq)) break;
    }
    return count;
}

uint64_t parse_segment_length(std::string_view line, const std::string& assembly) {
    if (line.ends_with('\r')) line.remove_suffix(1);
    const size_t name_end = std::min(line.find('\t', 2), line.size()), seq_end = name_end == line.size() ? name_end : std::min(line.find('\t', name_end + 1), line.size());
    const std::string name(line.substr(2, name_end - 2));
    const size_t ln = line.find("\tLN:i:", seq_end);
    if (ln == std::string_view::npos) {
        if (seq_end <= name_end + 1 || line.substr(name_end + 1, seq_end - name_end - 1) == "*") exit_error(assembly + ": S " + name + " has no sequence and no LN:i length", Exit::input);
        return seq_end - name_end - 1;
    }
    const std::string_view text = line.substr(ln + 6, std::min(line.find('\t', ln + 6), line.size()) - ln - 6);
    uint64_t length = 0;
    if (!parse_number(text, length)) exit_error(assembly + ": S " + name + ": LN:i:" + std::string(text) + " is not a length", Exit::input);
    return length;
}

ContigLengths read_contig_lengths(const std::string& assembly) {
    ContigLengths contigs;
    read_contigs(assembly, [&](std::string_view name, std::string_view seq) {
        contigs.emplace_back(std::string(name), seq.size());
        return true;
    });
    if (contigs.empty()) exit_error(assembly + ": no contigs; give a GFA with S lines or a FASTA", Exit::input);
    return contigs;
}

void check_assemblies(const table_reader::SampleTable& table, AssemblyUse use) {
    const bool contigs = use == AssemblyUse::contigs;
    for (const char* column : {"utg", "ctg1", "ctg2"}) {
        if ((contigs || column == std::string("utg")) && !table.has_column(column)) exit_error(table.file + ": column " + column + " is missing", Exit::input);
    }
    std::vector<std::string> files;
    for (const table_reader::Row& row : table.rows) {
        if (row.utg.empty() || (contigs && (row.ctg1.empty() || row.ctg2.empty()))) exit_error(table.file + ": " + row.sample + (contigs ? " needs utg, ctg1 and ctg2" : " needs utg"), Exit::input);
        for (const std::string* file : {&row.utg, &row.ctg1, &row.ctg2, &row.vcf}) {
            if (file->empty() || (!contigs && file != &row.utg)) continue;
            check_input_file(*file);
            files.push_back(*file);
            if (file == &row.vcf) continue;
            if (is_fasta(*file)) exit_error(*file + " is a FASTA; give hifiasm's GFA", Exit::input);
            std::string first, sample;
            if (read_contigs(*file, [&](std::string_view name, std::string_view) { first = name; return false; }, file == &row.utg && use != AssemblyUse::unitigs) == 0) exit_error(*file + ": no S lines; give hifiasm's GFA", Exit::input);
            if (file == &row.utg) continue;
            const std::string hap = file == &row.ctg1 ? "1" : "2";
            uint8_t named = 0;
            if (!parse_haplotype_name(row.sample + "." + first, sample, named) || sample != row.sample || std::to_string(named) != hap) {
                exit_error(*file + ": contig " + first + " is not named h" + hap + "tg...; give hifiasm's hap" + hap + " p_ctg GFA as ctg" + hap, Exit::input);
            }
        }
    }
    check_distinct_files(files, Exit::input);
    for (const table_reader::Row& row : contigs ? table.rows : std::vector<table_reader::Row>()) {
        if (row.vcf.empty()) continue;
        const std::unordered_set<std::string> chroms = GfaCtgCollapser(CollapseOpts()).list_vcf_chroms(row.ctg1, row.ctg2, row.sample);
        GzChunkReader in(row.vcf);
        std::string line;
        for (uint64_t line_no = 1; in.readLine(line); ++line_no) {
            if (line.ends_with('\r')) line.pop_back();
            if (line.empty() || line[0] == '#') continue;
            const std::string contig = line.substr(0, line.find('\t'));
            if (!chroms.count(contig)) exit_error(row.vcf + ": line " + std::to_string(line_no) + ": " + contig + " is not a contig of " + row.sample + "'s ctg1 or ctg2", Exit::input);
        }
    }
}

}  // namespace input_check
