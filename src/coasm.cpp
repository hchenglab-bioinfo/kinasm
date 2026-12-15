#include "coasm.hpp"
#include "input_check.hpp"
#include "ThreadPool.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"
#include "save.hpp"
#include "sys.hpp"
#include "table_reader.hpp"

#include <htslib/bgzf.h>
#include <htslib/kseq.h>
#include <htslib/sam.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

KSEQ_INIT(BGZF*, bgzf_read)

namespace {

const std::vector<std::string> PLACEHOLDERS{"{hifi}", "{ont}", "{hic_r1}", "{hic_r2}", "{threads}", "{out}"};
constexpr size_t COPY_CHUNK = 1 << 20;

bool uses_placeholder(const std::string& hifiasm, const std::string& placeholder) {
    return hifiasm.find(placeholder) != std::string::npos;
}

bool has_contigs(const std::string& gfa) {
    return input_check::read_contigs(gfa, [](std::string_view, std::string_view) { return false; }) > 0;
}

void append_gzip(const std::string& file, const std::string& text) {
    gzFile out = gzopen(file.c_str(), "ab1");
    if (!out || gzwrite(out, text.data(), static_cast<unsigned>(text.size())) != static_cast<int>(text.size()) || gzclose(out) != Z_OK) exit_error(file + ": write error", Exit::io);
}

void append_record(std::string& out, const kseq_t* ks) {
    out += ks->qual.l ? '@' : '>';
    out.append(ks->name.s, ks->name.l);
    if (ks->comment.l) out.append(1, ' ').append(ks->comment.s, ks->comment.l);
    out.append(1, '\n').append(ks->seq.s, ks->seq.l).append(1, '\n');
    if (ks->qual.l) out.append("+\n").append(ks->qual.s, ks->qual.l).append(1, '\n');
}

void append_record(std::string& out, const bam1_t* b) {
    const bool reverse = b->core.flag & BAM_FREVERSE;
    const int32_t n = b->core.l_qseq;
    const uint8_t* seq = bam_get_seq(b);
    const uint8_t* qual = bam_get_qual(b);
    const bool fastq = qual[0] != 0xff;
    const auto complement = [](int code) { return ((code & 1) << 3) | ((code & 2) << 1) | ((code & 4) >> 1) | ((code & 8) >> 3); };
    out.append(1, fastq ? '@' : '>').append(bam_get_qname(b)).append(1, '\n');
    for (int32_t i = 0; i < n; ++i) out += seq_nt16_str[reverse ? complement(bam_seqi(seq, n - 1 - i)) : bam_seqi(seq, i)];
    out += '\n';
    if (!fastq) return;
    out += "+\n";
    for (int32_t i = 0; i < n; ++i) out += static_cast<char>(33 + qual[reverse ? n - 1 - i : i]);
    out += '\n';
}

bool skip_record(const bam1_t* b) {
    return (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) || b->core.l_qseq == 0;
}

}  // namespace

// ------ Coasm ------

Coasm::Coasm(CoasmOpts opts, const resume::Stages& stages)
    : opts_(std::move(opts)), stages_(stages), words_(split_template_(opts_.hifiasm)), program_(find_program_(words_[0])), samples_(list_samples_(opts_)),
      windows_(samples_.size()), sample_regions_(samples_.size()), sample_files_(samples_.size()) {
    for (const Sample& s : samples_) {
        std::vector<std::string> args{stages_.program()};
        for (Reads kind : {Reads::hifi, Reads::ont}) {
            const input_check::ReadSet& set = s.listed[static_cast<int>(kind)];
            std::string listed = std::string(input_check::READS_NAMES[static_cast<int>(kind)]) + (set.bam ? " bam" : " fastq") + " by name";
            for (const std::string& file : set.files) listed += " " + resume::Stages::make_canonical(file);
            args.push_back(listed);
        }
        args.push_back(std::string("ont bam by window ") + (s.windows ? "yes" : "no"));
        sample_args_.push_back(args);
    }
}

std::vector<Coasm::Sample> Coasm::list_samples_(const CoasmOpts& opts) {
    const auto uses = [&](const std::string& placeholder) { return uses_placeholder(opts.hifiasm, placeholder); };
    std::vector<Sample> samples;
    for (const table_reader::Row& row : opts.table.rows) {
        Sample& s = samples.emplace_back();
        s.name = row.sample;
        for (Reads kind : {Reads::hifi, Reads::ont}) {
            if (uses("{" + std::string(input_check::READS_NAMES[static_cast<int>(kind)]) + "}")) s.listed[static_cast<int>(kind)] = input_check::select_reads(row, kind, opts.input);
        }
        s.windows = (!row.hifi.empty() || !row.hifi_bam.empty()) && s.listed[1].bam;
        if (!uses("{hic_r1}")) continue;
        s.hic_r1 = input_check::split_files(row.hic_r1, opts.input + ": " + row.sample + ": hic_r1", Exit::input);
        s.hic_r2 = input_check::split_files(row.hic_r2, opts.input + ": " + row.sample + ": hic_r2", Exit::input);
        if (s.hic_r1.size() != s.hic_r2.size()) exit_error(opts.input + ": " + row.sample + ": hic_r1 and hic_r2 list different numbers of files", Exit::input);
    }
    return samples;
}

std::vector<std::string> Coasm::list_input_files(const CoasmOpts& opts) {
    std::vector<std::string> files;
    for (const Sample& s : list_samples_(opts)) {
        const std::vector<std::string> reads = list_read_files_(s);
        for (const std::vector<std::string>* list : {&reads, &s.hic_r1, &s.hic_r2}) files.insert(files.end(), list->begin(), list->end());
    }
    return files;
}

std::vector<std::string> Coasm::split_template_(const std::string& hifiasm) {
    std::vector<std::string> words;
    std::istringstream in(hifiasm);
    for (std::string word; in >> word;) words.push_back(word);
    if (words.empty()) exit_error("--hifiasm needs a command", Exit::usage);
    return words;
}

std::string Coasm::find_program_(const std::string& word) {
    const auto runnable = [](const std::string& path) { return std::filesystem::is_regular_file(path) && access(path.c_str(), X_OK) == 0; };
    if (word.find('/') != std::string::npos && runnable(word)) return word;
    std::stringstream folders(word.find('/') == std::string::npos && std::getenv("PATH") ? std::getenv("PATH") : "");
    for (std::string folder; std::getline(folders, folder, ':');) {
        const std::string path = (folder.empty() ? "." : folder) + "/" + word;
        if (runnable(path)) return path;
    }
    exit_error("--hifiasm: cannot run " + word, Exit::usage);
}

std::string Coasm::region_file_(const std::string& sample, uint32_t region, Reads reads) const {
    return opts_.prefix + ".coasm." + sample + "." + std::to_string(region) + "." + input_check::READS_NAMES[static_cast<int>(reads)] + ".fq.gz";
}

// A read placeholder with no reads in the region is left out, with its option: a bare -word just before it
std::vector<std::string> Coasm::expand_template_(uint32_t region, const std::string& tmp, const std::string& threads, bool canonical) const {
    std::string hic[2];
    for (const Sample& s : samples_) {
        for (const std::string& file : s.hic_r1) hic[0] += (hic[0].empty() ? "" : ",") + (canonical ? resume::Stages::make_canonical(file) : file);
        for (const std::string& file : s.hic_r2) hic[1] += (hic[1].empty() ? "" : ",") + (canonical ? resume::Stages::make_canonical(file) : file);
    }
    const std::string out = tmp + "/asm/region";
    const std::pair<std::string, std::string> values[] = {{"{hifi}", out + ".hifi.fq.gz"}, {"{ont}", out + ".ont.fq.gz"}, {"{hic_r1}", hic[0]}, {"{hic_r2}", hic[1]}, {"{threads}", threads}, {"{out}", out}};
    std::vector<bool> kept(words_.size(), true);
    for (Reads kind : {Reads::hifi, Reads::ont}) {
        const std::string placeholder = "{" + std::string(input_check::READS_NAMES[static_cast<int>(kind)]) + "}";
        if (!list_region_parts_(region, kind).empty()) continue;
        for (size_t i = 0; i < words_.size(); ++i) {
            if (words_[i].find(placeholder) == std::string::npos) continue;
            kept[i] = false;
            if (words_[i] == placeholder && i > 0 && words_[i - 1][0] == '-' && words_[i - 1].find_first_of("={") == std::string::npos) kept[i - 1] = false;
        }
    }
    std::vector<std::string> words;
    for (size_t i = 0; i < words_.size(); ++i) {
        if (!kept[i]) continue;
        std::string& word = words.emplace_back(words_[i]);
        for (const auto& [placeholder, value] : values) {
            for (size_t at = word.find(placeholder); at != std::string::npos; at = word.find(placeholder, at + value.size())) word.replace(at, placeholder.size(), value);
        }
    }
    return words;
}

void Coasm::check_inputs(const CoasmOpts& opts) {
    // ------ Template ------
    const std::string& hifiasm = opts.hifiasm;
    const auto uses = [&](const std::string& placeholder) { return uses_placeholder(hifiasm, placeholder); };
    if (hifiasm.find_first_of("'\"") != std::string::npos) exit_error("--hifiasm: give the command without inner quotes; it is split at spaces and run without a shell", Exit::usage);
    for (size_t at = hifiasm.find_first_of("{}"); at != std::string::npos; at = hifiasm.find_first_of("{}", at + 1)) {
        const size_t close = hifiasm.find('}', at);
        const std::string token = hifiasm[at] == '}' || close == std::string::npos ? hifiasm.substr(at, 1) : hifiasm.substr(at, close - at + 1);
        if (!std::count(PLACEHOLDERS.begin(), PLACEHOLDERS.end(), token)) exit_error("--hifiasm: unknown placeholder " + token + "; use {hifi} {ont} {hic_r1} {hic_r2} {threads} {out}", Exit::usage);
        at += token.size() - 1;
    }
    if (!uses("{out}") || !(uses("{hifi}") || uses("{ont}")) || uses("{hic_r1}") != uses("{hic_r2}")) exit_error("--hifiasm needs {out}, {hifi} or {ont}, and {hic_r1} with {hic_r2}", Exit::usage);
    find_program_(split_template_(hifiasm)[0]);

    // ------ Reads ------
    const std::vector<Sample> samples = list_samples_(opts);
    bool filled[3] = {false, false, false};
    for (size_t k = 0; k < samples.size(); ++k) {
        const Sample& s = samples[k];
        filled[0] |= !s.listed[0].files.empty();
        filled[1] |= !s.listed[1].files.empty();
        filled[2] |= !s.hic_r1.empty();
        input_check::check_reads(opts.table.rows[k], {s.listed[0], s.listed[1], {s.hic_r1, false}, {s.hic_r2, false}}, opts.input);
    }
    input_check::check_distinct_files(list_input_files(opts), Exit::input);
    const char* columns[] = {"hifi or hifi_bam", "ont or ont_bam", "hic_r1 and hic_r2"};
    for (int k = 0; k < 3; ++k) {
        if (!filled[k] && uses(PLACEHOLDERS[k])) exit_error("--hifiasm uses " + PLACEHOLDERS[k] + ", but no row of " + opts.input + " has " + columns[k], Exit::usage);
    }
}

void Coasm::read_lists_() {
    stage_stream() << "Reading the msreads lists ...\n";
    const std::string reads_file = opts_.msreads + ".msreads.reads.tsv", samples_file = opts_.msreads + ".msreads.samples.tsv";
    std::unordered_map<std::string, size_t> index;
    for (size_t s = 0; s < samples_.size(); ++s) index.emplace(samples_[s].name, s);
    std::set<uint32_t> regions;
    std::vector<std::set<uint32_t>> sample_regions(samples_.size());
    const auto read_row = [&](const auto& field, const std::string& file) {
        const std::string& text = field("region");
        const auto found = index.find(field("sample"));
        uint32_t region = 0;
        const bool number = parse_number(text, region) && region > 0;
        if (!number || found == index.end()) exit_error(file + ": " + (number ? "sample " + field("sample") + " is not in " + opts_.input : "region " + text + " is not a positive number"), Exit::input);
        regions.insert(region);
        return std::make_pair(region, found->second);
    };
    table_reader::read_table(reads_file, {"region", "sample", "read"}, [&](const auto& field) {
        const auto [region, s] = read_row(field, reads_file);
        if (!samples_[s].listed[0].files.empty() || !samples_[s].listed[1].files.empty()) sample_regions[s].insert(region);
    });
    table_reader::read_table(samples_file, {"region", "sample", "left_contigs", "right_contigs", "contig_parts"}, [&](const auto& field) {
        const auto [region, s] = read_row(field, samples_file);
        if (!samples_[s].windows) return;
        const std::string prefix = samples_[s].name + ".";
        std::vector<Window>& windows = windows_[s][region];
        for (const char* column : {"left_contigs", "right_contigs", "contig_parts"}) {
            std::stringstream items(field(column) == "." ? std::string() : field(column));
            for (std::string item; std::getline(items, item, ';');) {
                const size_t colon = item.rfind(':'), dash = colon == std::string::npos ? colon : item.find('-', colon);
                const std::string_view text(item);
                int64_t begin = 0, end = 0;
                const bool range = dash != std::string::npos && parse_number(text.substr(colon + 1, dash - colon - 1), begin) && parse_number(text.substr(dash + 1, text.size() - dash - 2), end);
                if (!range || (item.back() != '+' && item.back() != '-') || begin < 0 || begin > end) {
                    exit_error(samples_file + ": region " + std::to_string(region) + ", sample " + samples_[s].name + ": " + item + " is not contig:begin-end+ or -", Exit::input);
                }
                const std::string contig = item.compare(0, prefix.size(), prefix) == 0 ? item.substr(prefix.size(), colon - prefix.size()) : item.substr(0, colon);
                auto window = std::find_if(windows.begin(), windows.end(), [&](const Window& w) { return w.contig == contig; });
                if (window == windows.end()) windows.push_back({contig, begin, end});
                else window->begin = std::min(window->begin, begin), window->end = std::max(window->end, end);
            }
        }
        if (!windows.empty()) sample_regions[s].insert(region);
    });
    for (size_t s = 0; s < samples_.size(); ++s) {
        sample_regions_[s].assign(sample_regions[s].begin(), sample_regions[s].end());
        for (const std::string& bam : windows_[s].empty() ? std::vector<std::string>() : samples_[s].listed[1].files) {
            samFile* fp = sam_open(bam.c_str(), "r");
            if (!fp) exit_file_error(bam);
            sam_hdr_t* header = sam_hdr_read(fp);
            if (!header) exit_error(bam + ": cannot read its header", Exit::input);
            for (const auto& [region, windows] : windows_[s]) {
                for (const Window& window : windows) {
                    if (sam_hdr_name2tid(header, window.contig.c_str()) < 0) exit_error(bam + " has no contig " + window.contig + " of region " + std::to_string(region) + " in " + samples_file, Exit::input);
                }
            }
            sam_hdr_destroy(header);
            sam_close(fp);
        }
    }
    regions_.assign(regions.begin(), regions.end());
    log_stream() << "  - Regions: " << regions_.size() << "; samples with reads in them: "
                 << std::count_if(sample_regions_.begin(), sample_regions_.end(), [](const std::vector<uint32_t>& r) { return !r.empty(); }) << "\n";
}

void Coasm::extract_reads_(size_t index) {
    const Sample& s = samples_[index];
    std::unordered_map<std::string, std::pair<std::vector<uint32_t>, bool>> names;
    if (!s.listed[0].files.empty() || !s.listed[1].files.empty()) {
        table_reader::read_table(opts_.msreads + ".msreads.reads.tsv", {"region", "sample", "read"}, [&](const auto& field) {
            if (field("sample") == s.name) {
                uint32_t region = 0;
                parse_number(field("region"), region);
                names[field("read")].first.push_back(region);
            }
        });
    }

    // ------ Region buffers, appended to the region files as one gzip member each ------
    std::unordered_map<uint64_t, std::string> buffers;
    size_t buffered = 0;
    const auto flush = [&]() {
        std::vector<std::pair<const uint64_t, std::string>*> items;
        for (auto& item : buffers) items.push_back(&item);
        ThreadPool pool(opts_.threads);
        pool.parallel_for(items.size(), [&](size_t k) { append_gzip(region_file_(s.name, static_cast<uint32_t>(items[k]->first >> 1), static_cast<Reads>(items[k]->first & 1)), items[k]->second); });
        buffers.clear();
        buffered = 0;
    };
    const auto add = [&](uint32_t region, Reads reads, const auto& record) {
        std::string& buffer = buffers[static_cast<uint64_t>(region) << 1 | static_cast<uint64_t>(reads)];
        const size_t before = buffer.size();
        append_record(buffer, record);
        buffered += buffer.size() - before;
        if (buffered >= EXTRACT_BUFFER) flush();
    };
    const auto open_bam = [](const std::string& file, int threads, sam_hdr_t*& header) {
        samFile* fp = sam_open(file.c_str(), "r");
        if (!fp) exit_file_error(file);
        header = sam_hdr_read(fp);
        if (!header) exit_error(file + ": cannot read its header", Exit::input);
        hts_set_threads(fp, threads);
        return fp;
    };
    const int hts_threads = std::min(opts_.threads, HTS_MAX_THREADS);
    bam1_t* b = bam_init1();

    // ------ Listed reads, by name in the HiFi files, then in the ONT files ------
    for (Reads kind : {Reads::hifi, Reads::ont}) {
        const input_check::ReadSet& set = s.listed[static_cast<int>(kind)];
        for (const std::string& file : names.empty() ? std::vector<std::string>() : set.files) {
            int ret = 0;
            if (set.bam) {
                sam_hdr_t* header = nullptr;
                samFile* fp = open_bam(file, hts_threads, header);
                while ((ret = sam_read1(fp, header, b)) >= 0) {
                    const auto found = skip_record(b) ? names.end() : names.find(bam_get_qname(b));
                    if (found == names.end()) continue;
                    found->second.second = true;
                    for (uint32_t region : found->second.first) add(region, kind, b);
                }
                sam_hdr_destroy(header);
                sam_close(fp);
                if (ret < -1) exit_error(file + ": a broken read record", Exit::input);
            } else {
                BGZF* fp = bgzf_open(file.c_str(), "r");
                if (!fp) exit_file_error(file);
                if (hts_threads > 1) bgzf_mt(fp, hts_threads, 0);
                kseq_t* ks = kseq_init(fp);
                while ((ret = kseq_read(ks)) >= 0) {
                    const auto found = names.find(std::string(ks->name.s, ks->name.l));
                    if (found == names.end()) continue;
                    found->second.second = true;
                    for (uint32_t region : found->second.first) add(region, kind, ks);
                }
                kseq_destroy(ks);
                bgzf_close(fp);
                if (ret < -1) exit_kseq_error(file, ret);
            }
        }
    }
    if (!names.empty()) {
        const auto missing = std::find_if(names.begin(), names.end(), [](const auto& item) { return !item.second.second; });
        const size_t found = std::count_if(names.begin(), names.end(), [](const auto& item) { return item.second.second; });
        log_stream() << "  - " << s.name << ": " << found << " of " << names.size() << " listed reads found\n";
        if (found == 0 && windows_[index].empty()) {
            std::string files;
            for (const input_check::ReadSet& set : s.listed) {
                for (const std::string& file : set.files) files += " " + file;
            }
            exit_error(s.name + ": no listed read is in" + files, Exit::input);
        }
        if (missing != names.end()) warning_stream() << "  ! " << s.name << ": " << names.size() - found << " listed reads not found, e.g. " << missing->first << "\n";
    }

    // ------ ONT reads in the region windows, not the listed reads again ------
    size_t fetched = 0;
    std::unordered_map<uint32_t, std::unordered_set<std::string>> seen;
    if (!windows_[index].empty()) {
        for (const auto& [name, item] : names) {
            if (item.second) for (uint32_t region : item.first) seen[region].insert(name);
        }
    }
    for (const std::string& file : windows_[index].empty() ? std::vector<std::string>() : s.listed[1].files) {
        sam_hdr_t* header = nullptr;
        samFile* fp = open_bam(file, hts_threads, header);
        hts_idx_t* idx = sam_index_load3(fp, file.c_str(), input_check::find_bam_index(file).c_str(), 0);
        if (!idx) exit_error(file + ": cannot read its index", Exit::input);
        for (const auto& [region, windows] : windows_[index]) {
            for (const Window& window : windows) {
                hts_itr_t* itr = sam_itr_queryi(idx, sam_hdr_name2tid(header, window.contig.c_str()), window.begin, window.end);
                if (!itr) exit_error(file + ": cannot fetch " + window.contig, Exit::input);
                int ret = 0;
                while ((ret = sam_itr_next(fp, itr, b)) >= 0) {
                    if (skip_record(b) || !seen[region].insert(bam_get_qname(b)).second) continue;
                    add(region, Reads::ont, b);
                    ++fetched;
                }
                hts_itr_destroy(itr);
                if (ret < -1) exit_error(file + ": a broken BAM record in " + window.contig, Exit::input);
            }
        }
        hts_idx_destroy(idx);
        sam_hdr_destroy(header);
        sam_close(fp);
    }
    if (!windows_[index].empty()) log_stream() << "  - " << s.name << ": " << fetched << " more ONT reads in the region windows\n";
    bam_destroy1(b);
    flush();
}

std::string Coasm::sample_key_(const Sample& s) const {
    return resume::Stages::make_stage_key(opts_.prefix + ".coasm", STAGES[0], s.name);
}

std::vector<std::string> Coasm::list_read_files_(const Sample& s) {
    std::vector<std::string> inputs;
    const auto add = [&](const std::vector<std::string>& files, bool bam) {
        for (const std::string& file : files) {
            inputs.push_back(file);
            if (bam) inputs.push_back(input_check::find_bam_index(file));
        }
    };
    for (const input_check::ReadSet& set : s.listed) add(set.files, set.bam);
    return inputs;
}

std::vector<std::string> Coasm::list_sample_inputs_(size_t index) const {
    std::vector<std::string> inputs = list_read_files_(samples_[index]);
    inputs.push_back(opts_.msreads + ".msreads.reads.tsv");
    inputs.push_back(opts_.msreads + ".msreads.samples.tsv");
    return inputs;
}

std::string Coasm::region_key_(uint32_t region) const {
    return resume::Stages::make_stage_key(opts_.prefix + ".coasm", STAGES[1], std::to_string(region));
}

std::vector<std::string> Coasm::list_region_parts_(uint32_t region, Reads kind) const {
    std::vector<std::string> parts;
    for (size_t s = 0; s < samples_.size(); ++s) {
        const std::string file = region_file_(samples_[s].name, region, kind);
        if (sample_files_[s].count(file)) parts.push_back(file);
    }
    return parts;
}

std::vector<std::string> Coasm::list_region_inputs_() const {
    std::vector<std::string> inputs;
    for (const Sample& s : samples_) {
        inputs.insert(inputs.end(), s.hic_r1.begin(), s.hic_r1.end());
        inputs.insert(inputs.end(), s.hic_r2.begin(), s.hic_r2.end());
    }
    inputs.push_back(program_);
    return inputs;
}

std::vector<std::string> Coasm::region_args_(uint32_t region) const {
    std::vector<std::string> args = expand_template_(region, resume::Stages::make_canonical_prefix(region_key_(region) + ".tmp"), "{threads}", true);
    for (Reads kind : {Reads::hifi, Reads::ont}) {
        for (const std::string& part : list_region_parts_(region, kind)) args.push_back("part " + resume::Stages::make_canonical(part) + " " + resume::hash_file(part));
    }
    return args;
}

void Coasm::run() {
    const auto uses = [&](const char* placeholder) { return uses_placeholder(opts_.hifiasm, placeholder); };
    std::vector<std::string> used;
    if (uses("{hifi}")) used.insert(used.end(), {"hifi", "hifi_bam"});
    if (uses("{ont}")) used.insert(used.end(), {"ont", "ont_bam"});
    if (uses("{hic_r1}")) used.insert(used.end(), {"hic_r1", "hic_r2"});
    input_check::note_unused_reads(opts_.table, used, "kinasm coasm");
    std::vector<resume::Stage> checked;
    for (size_t s = 0; s < samples_.size(); ++s) checked.push_back(stages_.check(sample_key_(samples_[s]), list_sample_inputs_(s), sample_args_[s]));
    read_lists_();

    std::vector<std::string> keep;
    for (uint32_t region : regions_) keep.push_back(region_key_(region));
    for (size_t s = 0; s < samples_.size(); ++s) {
        if (!sample_regions_[s].empty()) keep.push_back(sample_key_(samples_[s]));
    }
    resume::Stages::remove_stages(opts_.prefix + ".coasm", STAGES, keep);

    // ------ Region reads of each sample ------
    for (size_t s = 0; s < samples_.size(); ++s) {
        if (sample_regions_[s].empty()) continue;
        stage_stream() << "Collecting the region reads of " << samples_[s].name << " ...\n";
        if (!checked[s].reused) {
            std::vector<std::string> parts;
            for (uint32_t region : sample_regions_[s]) {
                for (Reads kind : {Reads::hifi, Reads::ont}) parts.push_back(region_file_(samples_[s].name, region, kind));
            }
            stages_.start(checked[s], parts);
            extract_reads_(s);
            stages_.finish(checked[s], parts);
        }
        const std::vector<std::string> written = resume::Stages::read_outputs(sample_key_(samples_[s]));
        sample_files_[s].insert(written.begin(), written.end());
    }

    // ------ One hifiasm run per region ------
    const size_t workers = std::max(1, opts_.threads / opts_.hifiasm_threads);
    stage_stream() << "Co-assembling " << regions_.size() << " regions with hifiasm, up to " << workers << " at once ...\n";
    const std::vector<std::string> region_inputs = list_region_inputs_();
    std::vector<resume::Stage> region_stages;
    for (uint32_t region : regions_) region_stages.push_back(stages_.check(region_key_(region), region_inputs, region_args_(region)));
    ProgressTracker progress(regions_.size());
    {
        ThreadPool pool(workers);
        pool.parallel_for(regions_.size(), [&](size_t k) {
            if (!region_stages[k].reused) assemble_region_(regions_[k], region_stages[k]);
            progress.hit();
        });
    }

    write_table_();
}

void Coasm::assemble_region_(uint32_t region, const resume::Stage& stage) {
    const std::string key = region_key_(region), folder = key + ".tmp/asm", log = key + ".hifiasm.log";
    const std::vector<std::string> outputs{key + ".hap1.gfa.gz", key + ".hap2.gfa.gz", log};
    stages_.start(stage, outputs);
    std::filesystem::create_directory(folder);

    // ------ The region files in the sample records, concatenated in table order ------
    bool reads = false;
    for (Reads kind : {Reads::hifi, Reads::ont}) {
        const std::string label = input_check::READS_NAMES[static_cast<int>(kind)], file = folder + "/region." + label + ".fq.gz";
        const std::vector<std::string> parts = list_region_parts_(region, kind);
        if (parts.empty()) continue;
        std::ofstream out(file, std::ios::binary);
        for (const std::string& part_file : parts) {
            std::ifstream part(part_file, std::ios::binary);
            if (!part) exit_file_error(part_file);
            out << part.rdbuf();
        }
        if (!out.flush()) exit_error(file + ": write error", Exit::io);
        reads = true;
    }

    // ------ hifiasm; a region it does not assemble stays unpatched and runs again on resume ------
    if (!reads) warning_stream() << "  ! Region " << region << ": no reads; the region stays unpatched\n";
    else {
        const ProgramExit exit = run_program(program_, expand_template_(region, key + ".tmp", std::to_string(std::min(opts_.hifiasm_threads, opts_.threads)), false), log);
        std::vector<std::string> found[2];
        for (const auto& entry : std::filesystem::directory_iterator(folder)) {
            const std::string file = entry.path().filename().string();
            for (int hap = 1; hap <= 2; ++hap) {
                if (file.starts_with("region.") && file.ends_with(".hap" + std::to_string(hap) + ".p_ctg.gfa")) found[hap - 1].push_back(entry.path().string());
            }
        }
        if (exit.status != 0 || exit.signal != 0 || found[0].size() != 1 || found[1].size() != 1) {
            const std::string why = exit.signal ? "killed by signal " + std::to_string(exit.signal) : exit.status ? "exit " + std::to_string(exit.status) : "gave no single hap1 and hap2 p_ctg.gfa";
            warning_stream() << "  ! Region " << region << ": hifiasm " << why << "; the region stays unpatched; log: " << log << "\n";
            resume::Stages::remove_stage(key, {log});
            return;
        }
        for (int hap = 1; hap <= 2; ++hap) {
            input_check::read_contigs(found[hap - 1][0], [](std::string_view, std::string_view) { return true; });
            std::ifstream in(found[hap - 1][0], std::ios::binary);
            SAVE out(outputs[hap - 1]);
            std::string chunk(COPY_CHUNK, '\0');
            while (in.read(chunk.data(), static_cast<std::streamsize>(chunk.size())) || in.gcount() > 0) out.save(std::string_view(chunk.data(), static_cast<size_t>(in.gcount())));
            if (in.bad()) exit_error(found[hap - 1][0] + ": read error", Exit::io);
        }
    }
    stages_.finish(stage, outputs);
}

void Coasm::write_table_() {
    stage_stream() << "Writing the co-assembly table ...\n";
    const std::string file = opts_.prefix + ".coasm.tsv";
    std::string text = "region\tctg1\tctg2\n";
    size_t kept = 0;
    for (uint32_t region : regions_) {
        const std::string gfa = region_key_(region) + ".hap";
        const std::vector<std::string> written = resume::Stages::read_outputs(region_key_(region));
        if (!std::count(written.begin(), written.end(), gfa + "1.gfa.gz")) continue;
        if (!has_contigs(gfa + "1.gfa.gz") && !has_contigs(gfa + "2.gfa.gz")) {
            warning_stream() << "  ! Region " << region << ": hifiasm gave no contigs; the region stays unpatched\n";
            continue;
        }
        text += std::to_string(region) + '\t' + resume::Stages::make_canonical(gfa + "1.gfa.gz") + '\t' + resume::Stages::make_canonical(gfa + "2.gfa.gz") + '\n';
        ++kept;
    }
    std::ifstream in(file);
    std::stringstream old;
    old << in.rdbuf();
    if (old.str() != text) {
        {
            SAVE out(file + ".tmp");
            out.save(text);
        }
        std::filesystem::rename(file + ".tmp", file);
    }
    log_stream() << "  - Co-assemblies: " << kept << " of " << regions_.size() << " regions\n";
}
