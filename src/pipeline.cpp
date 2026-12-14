#include "pipeline.hpp"
#include "OptionParser.hpp"
#include "OptionParser_helper.hpp"
#include "coasm.hpp"
#include "denovo.hpp"
#include "input_check.hpp"
#include "logger.hpp"
#include "resume.hpp"
#include "sys.hpp"

#include <fcntl.h>
#include <getopt.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <string_view>

// ------ Options and help ------

namespace {

using enum PipelineStep;

struct StepRow { const char* mode; PipelineStep step; const char* name; };
struct HelpText { const char* mode; const char* name; const char* type; const char* text; };

const char* const STEP_NAMES[] = {"collapse", "msreads", "coasm", "msfix", "gapfill", "denovo"};
void (*const ADD_OPTIONS[])(HelpPrinter&, bool) = {add_collapse_options, add_msreads_options, add_coasm_options, add_msfix_options, add_gapfill_options, add_denovo_options};
AppConfig (*const MAIN_STEPS[])(int, char**) = {main_collapse, main_msreads, main_coasm, main_msfix, main_gapfill, main_denovo};
constexpr PipelineStep ALL_STEPS[] = {collapse, msreads, coasm, msfix, gapfill, denovo};
constexpr const char* MARKER_NAME = "kinasm.pipeline";
constexpr const char* EMPTY_COASM_NAME = "empty.coasm.tsv";
const std::vector<std::string> PIPELINE_NAMES{"input", "outdir", "threads"};  // options the pipeline reads itself
const std::vector<std::string> SET_NAMES{"input", "prefix", "gfa", "map", "msreads", "regions", "asm", "vcf", "vcf_genome", "threads", "resume", "help", "advanced"};  // step options the pipeline sets or handles itself; not all are passed on
const std::vector<std::string> CLASH_NAMES{"min_cov", "zdrop", "min_ali_ratio", "min_eq", "ctg_side", "repeat_mask", "haploid_overlap", "misplaced_overlap"};  // step options renamed <step>_<name>

const StepRow SET_IN_MODE[] = {{"trio", gapfill, "vcf_sample"}, {"trio", gapfill, "vcf_coord"}};

const StepRow LEFT_OUT[] = {  // step options not offered; "" = every mode
    {"", collapse, "debug"}, {"", gapfill, "debug"}, {"", denovo, "debug"},
    {"", collapse, "no_cx"}, {"", collapse, "cx_branch_deg"}, {"", collapse, "cx_hub_deg"}, {"", collapse, "cx_min_nodes"},
    {"", collapse, "cx_min_branches"}, {"", collapse, "repeat_norm_len"}, {"", collapse, "use_wfa"},
    {"trio", collapse, "repeat_sample"}, {"trio", gapfill, "part_phase"}, {"trio", gapfill, "phase_prob"}, {"trio", gapfill, "phase_guides"},
    {"trio", gapfill, "phase_sites"}, {"trio", gapfill, "utg_votes"}, {"trio", gapfill, "mosaic_freq"}, {"trio", gapfill, "mosaic_flank"},
    {"trio", gapfill, "haploid_overlap"}, {"trio", gapfill, "haploid_dup"}, {"trio", gapfill, "misplaced_overlap"}, {"trio", gapfill, "haploid_ref"},
    {"trio", gapfill, "haploid_ratio"}, {"trio", gapfill, "misasm_len"}, {"trio", gapfill, "min_cov"}, {"trio", gapfill, "min_haps"},
    {"trio", gapfill, "ctg_side"}, {"trio", gapfill, "dedup_len"},
    {"samples", gapfill, "repeat_mask"},
    {"samples", msfix, "haploid_overlap"}, {"samples", msfix, "misplaced_overlap"},
};

const StepRow HIDDEN_NOTES[] = {{"samples", gapfill, " * trio: the children by default"}};

const HelpText HELP_TEXTS[] = {
    {"", "min_match", "FLOAT", ""},
    {"samples", "preset", "", "minimap2 preset asm5/asm10/asm20; -k, -w and the *_zdrop options override it"},
    {"trio", "preset", "", "minimap2 preset asm5/asm10/asm20/sr/lr:hq; -k, -w and the *_zdrop options override it"},
    {"samples", "min_contig", "", "leave out contigs shorter than INT bp"},
    {"trio", "min_contig", "", "use contigs of at least INT bp for gaps"},
    {"trio", "max_gap", "", "fill gaps of at most INT bp"},
    {"samples", "min_ali_len", "", "keep alignments of INT bp, or --collapse_min_cov, --msfix_min_cov of a shorter sequence; 0 disables"},
    {"samples", "hifiasm", "", "hifiasm command for each region, quoted; without it no co-assembly"},
};

bool is_listed(const auto& list, const char* mode, PipelineStep step, const std::string& name) {
    return std::any_of(std::begin(list), std::end(list), [&](const StepRow& row) {
        return (!*row.mode || std::string(row.mode) == mode) && row.step == step && name == row.name;
    });
}

std::string name_of_row(const std::string& opt) {
    return opt.substr(opt.rfind("--") + 2);
}

bool is_mode_step(PipelineMode mode, PipelineStep step) {
    return mode == PipelineMode::samples ? step != denovo : step == collapse || step == gapfill || step == denovo;
}

std::string name_step_folder(PipelineMode mode, PipelineStep step) {
    const auto number = std::count_if(ALL_STEPS, std::find(ALL_STEPS, std::end(ALL_STEPS), step), [&](PipelineStep earlier) { return is_mode_step(mode, earlier); });
    return "0" + std::to_string(number) + "-" + STEP_NAMES[static_cast<int>(step)];
}

}  // namespace

int run_pipeline(PipelineMode mode, int argc, char** argv) {
    Pipeline pipeline(mode);
    pipeline.parse_options(argc, argv);
    pipeline.run();
    return 0;
}

Pipeline::Pipeline(PipelineMode mode) : mode_(mode) {}

const char* Pipeline::mode_name_() const {
    return mode_ == PipelineMode::trio ? "trio" : "samples";
}

std::string Pipeline::find_step_folder_(Step step) const {
    return outdir_ + "/" + name_step_folder(mode_, step);
}

bool Pipeline::has_folder_(Step step) const {
    return is_mode_step(mode_, step) && (step != Step::denovo || denovo_);
}

std::vector<Pipeline::Step> Pipeline::list_steps_() const {
    std::vector<Step> steps;
    for (Step step : ALL_STEPS) {
        if (has_folder_(step) && (step != coasm || coasm_)) steps.push_back(step);
    }
    return steps;
}

const Pipeline::Option* Pipeline::find_option_(const std::string& name) const {
    const auto found = std::find_if(options_.begin(), options_.end(), [&](const Option& option) { return option.name == name; });
    return found == options_.end() ? nullptr : &*found;
}

bool Pipeline::is_given_(const std::string& name) const {
    const Option* option = find_option_(name);
    return option && !option->given.empty();
}

void Pipeline::add_step_options_(Step step) {
    const uint8_t id = static_cast<uint8_t>(step);
    HelpPrinter basic, all;
    ADD_OPTIONS[id](basic, false);
    ADD_OPTIONS[id](all, true);
    std::set<std::string> basic_rows;
    for (const HelpPrinter::Row& row : basic.rows()) basic_rows.insert(row.opt);
    std::vector<std::pair<std::string, std::string>> clashes;
    for (const std::string& clash : CLASH_NAMES) clashes.emplace_back("--" + clash, "--" + std::string(STEP_NAMES[id]) + "_" + clash);
    const auto offered = [&](const std::string& name) {
        return !std::count(SET_NAMES.begin(), SET_NAMES.end(), name) && !is_listed(SET_IN_MODE, mode_name_(), step, name) && !is_listed(LEFT_OUT, mode_name_(), step, name);
    };
    const auto names_unoffered = [&](const std::string& note) {
        return is_listed(HIDDEN_NOTES, mode_name_(), step, note) || std::any_of(all.rows().begin(), all.rows().end(), [&](const HelpPrinter::Row& row) {
            return !row.opt.empty() && !row.plain && !offered(name_of_row(row.opt)) && note.find("--" + name_of_row(row.opt)) != std::string::npos;
        });
    };
    std::string section;
    Option* current = nullptr;
    for (const HelpPrinter::Row& row : all.rows()) {
        if (row.plain) {
            if (row.opt.ends_with(':')) section = row.opt.substr(0, row.opt.size() - 1);
            continue;
        }
        if (row.opt.empty()) {
            if (current && !names_unoffered(row.desc)) current->notes.push_back(logger_detail::rename_options(row.desc.substr(0, row.desc.find("; UTG:")), clashes));
            continue;
        }
        current = nullptr;
        const std::string name = name_of_row(row.opt);
        if (!offered(name)) continue;
        const bool clash = std::count(CLASH_NAMES.begin(), CLASH_NAMES.end(), name) || step == Step::denovo;
        const std::string option_name = clash ? std::string(STEP_NAMES[id]) + "_" + name : name;
        const bool basic_row = basic_rows.count(row.opt) && (clash ? step == msreads || step == Step::denovo : step == coasm || step == gapfill);
        const auto found = std::find_if(options_.begin(), options_.end(), [&](const Option& option) { return option.name == option_name; });
        if (found != options_.end()) {
            found->targets.emplace_back(step, name);
            found->advanced &= !basic_row;
            continue;
        }
        Option& option = options_.emplace_back(Option{option_name, row.type, logger_detail::rename_options(row.desc, clashes), section, clash || row.opt[1] == '-' ? '\0' : row.opt[1], {}, !basic_row, {{step, name}}, {}});
        if (step == msreads && (name == "haploid_overlap" || name == "misplaced_overlap")) option.targets.emplace_back(msfix, name);
        current = &option;
    }
}

void Pipeline::print_help_(std::ostream& out, bool advanced) const {
    const bool trio = mode_ == PipelineMode::trio;
    const std::string program = std::filesystem::path(program_).filename().string();
    HelpPrinter hp(out);
    out << "Usage: " << program_ << " " << mode_name_() << " -i FILE [options]\n\n"
        << (trio ? "Merge a family's assemblies, fill gaps and check the children's de novo calls\n" : "Merge samples of one person, co-assemble weak regions and fill the gaps\n")
        << "  e.g. " << program << (trio ? " trio -i family.tsv -o family -t 64 --denovo_ref GRCh38.fa\n" : " samples -i tissues.tsv -o donor -t 64 --hifiasm 'hifiasm -t {threads} -o {out} {hifi}' --haploid_ref chm13v2.0.chrXY.fa\n")
        << "  * (steps) after a group: the steps given its options; --<step>_<name> is --<name> of that step, e.g. " << (trio ? "--denovo_ref" : "--collapse_min_cov") << "\n";

    hp.blank();

    hp.section("Input/Output");
    if (trio) {
        hp.line("-i, --input", "FILE", "sample table; uses sample, role, utg, ctg1, ctg2[, vcf, hifi, hifi_bam]");
        hp.note(" * role pat, mat, child (1+); a child's GFAs are trio-binned");
        hp.note(" * de novo filter: when pat, mat, children have hifi or hifi_bam (a,b for several; the BAM when both)");
    } else {
        hp.line("-i, --input", "FILE", "sample table; uses sample, utg, ctg1, ctg2[, vcf, hifi, hifi_bam, ont, ont_bam, hic_r1, hic_r2]");
        hp.note(" * reads: only with --hifiasm; beside HiFi, ONT as ont_bam (aligned to ctg1 ctg2)");
        hp.note(" * a,b lists several files; a BAM is used when both are given");
    }
    hp.line("-o, --outdir", "DIR", "output folder; rerun the same command to resume [out]");
    hp.note(trio ? " * DIR/01-gapfill: filled haplotypes, VCFs; DIR/02-denovo: de novo calls" : " * DIR/04-gapfill/out.*: filled haplotypes of each sample, primary");

    const auto section_of = [](const Option& option) {
        std::string steps;
        for (Step step : ALL_STEPS) {
            if (std::any_of(option.targets.begin(), option.targets.end(), [&](const auto& target) { return target.first == step; })) steps += (steps.empty() ? "" : ", ") + std::string(STEP_NAMES[static_cast<int>(step)]);
        }
        return option.section + " (" + steps + ")";
    };
    std::vector<std::string> purposes, sections;  // groups of one purpose stay together
    for (const Option& option : options_) {
        if ((advanced || !option.advanced) && !std::count(purposes.begin(), purposes.end(), option.section)) purposes.push_back(option.section);
    }
    for (const std::string& purpose : purposes) {
        for (const Option& option : options_) {
            if ((advanced || !option.advanced) && option.section == purpose && !std::count(sections.begin(), sections.end(), section_of(option))) sections.push_back(section_of(option));
        }
    }
    for (const std::string& section : sections) {
        hp.blank();
        hp.section(section);
        for (const Option& option : options_) {
            if ((!advanced && option.advanced) || section_of(option) != section) continue;
            std::string type = option.type, text = option.help;
            for (const HelpText& help : HELP_TEXTS) {
                if ((*help.mode && std::string(help.mode) != mode_name_()) || help.name != option.name) continue;
                if (*help.type) type = help.type;
                if (*help.text) text = help.text + (text.rfind(" [") == std::string::npos ? "" : text.substr(text.rfind(" [")));
            }
            hp.line(option.letter ? std::string("-") + option.letter + ", --" + option.name : "--" + option.name, type, text);
            for (const std::string& note : option.notes) hp.note(note);
        }
    }

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", trio ? "show all options, also those of collapse, gapfill and denovo" : "show all options, also those of collapse, msreads, msfix, gapfill");

    hp.blank();
}

void Pipeline::explain_option_(const std::string& token) const {
    std::string name = token[1] == '-' ? token.substr(2, token.find('=') - 2) : token.substr(1, 1);
    std::string reason = "unknown option";
    for (Step step : ALL_STEPS) {
        if (!is_mode_step(mode_, step)) continue;
        HelpPrinter rows;
        ADD_OPTIONS[static_cast<int>(step)](rows, true);
        for (const HelpPrinter::Row& row : rows.rows()) {
            if (row.plain || row.opt.empty()) continue;
            if (token[1] != '-' && row.opt.starts_with("-" + name + ", ")) name = name_of_row(row.opt);
            if (name_of_row(row.opt) != name) continue;
            if (std::count(SET_NAMES.begin(), SET_NAMES.end(), name) || is_listed(SET_IN_MODE, mode_name_(), step, name)) reason = "set by the pipeline";
            else if (reason == "unknown option" && is_listed(LEFT_OUT, mode_name_(), step, name)) reason = std::string("not used by kinasm ") + mode_name_();
        }
    }
    std::string prefixed;
    for (const Option& option : options_) {
        if (option.name != name && std::any_of(option.targets.begin(), option.targets.end(), [&](const auto& target) { return target.second == name; })) prefixed += ", --" + option.name;
    }
    exit_error(token + ": " + (prefixed.empty() ? reason : "use " + prefixed.substr(2)), Exit::usage);
}

void Pipeline::parse_options(int argc, char** argv) {
    program_ = argv[0];
    resume::check_args(argc, argv);
    for (Step step : {coasm, collapse, msreads, msfix, gapfill, Step::denovo}) {
        if (is_mode_step(mode_, step)) add_step_options_(step);
    }
    if (argc < 3) {
        print_help_(diagnostic_stream(), false);
        std::exit(1);
    }
    std::set<std::string> pipeline_given;
    for (int i = 2; i < argc; ++i) {
        const std::string token = argv[i];
        if (token == "-h" || token == "--help" || token == "-H" || token == "--advanced") {
            print_help_(output_stream(), token == "-H" || token == "--advanced");
            std::exit(0);
        }
        if (token.size() < 2 || token[0] != '-') exit_error("unexpected argument: " + token, Exit::usage);
        const bool long_name = token.starts_with("--");
        const size_t equal = token.find('=');
        const std::string name = long_name ? token.substr(2, equal - 2) : token.substr(1, 1);
        if (name.empty() || name[0] == '-' || (!long_name && !std::isalpha(static_cast<unsigned char>(name[0])))) exit_error("unexpected argument: " + token, Exit::usage);
        const bool attached = long_name ? equal != std::string::npos : token.size() > 2;
        std::string value = !attached ? std::string() : long_name ? token.substr(equal + 1) : token.substr(2);
        const auto take_value = [&]() {
            if (attached) return;
            if (i + 1 >= argc || std::string_view(argv[i + 1]).starts_with("--")) exit_error(token + " needs a value", Exit::usage);
            value = argv[++i];
        };

        // ------ Pipeline options ------
        const auto pipeline_name = std::find_if(PIPELINE_NAMES.begin(), PIPELINE_NAMES.end(), [&](const std::string& option) { return name == (long_name ? option : option.substr(0, 1)); });
        if (pipeline_name != PIPELINE_NAMES.end()) {
            take_value();
            if (!pipeline_given.insert(*pipeline_name).second) exit_error("--" + *pipeline_name + " is given twice", Exit::usage);
            if (*pipeline_name == "input") input_ = value;
            else if (*pipeline_name == "outdir") outdir_ = value;
            else threads_ = parse_int_arg_(value.c_str(), "--threads");
            continue;
        }

        // ------ Step options ------
        const auto found = std::find_if(options_.begin(), options_.end(), [&](const Option& option) { return long_name ? option.name == name : option.letter == name[0]; });
        if (found == options_.end()) explain_option_(token);
        std::vector<std::string> tokens;
        if (found->type.empty() && attached) exit_error(token + " takes no value", Exit::usage);
        if (!found->type.empty()) {
            take_value();
            tokens.push_back(value);
            while (i + 1 < argc && argv[i + 1][0] != '-') tokens.push_back(argv[++i]);
        }
        found->given.push_back(std::move(tokens));
    }
    while (outdir_.size() > 1 && (outdir_.back() == '/' || outdir_.ends_with("/."))) outdir_.pop_back();
    if (input_.empty() || outdir_.empty() || threads_ < 1) exit_error(input_.empty() ? "-i/--input is required" : outdir_.empty() ? "-o/--outdir needs a folder" : "--threads must be >= 1", Exit::usage);
    if (outdir_.find(',') != std::string::npos) exit_error("-o: " + outdir_ + " contains a comma; choose another -o", Exit::usage);
    coasm_ = is_given_("hifiasm");
}

// ------ Table ------

void Pipeline::read_table_() {
    const bool trio = mode_ == PipelineMode::trio;
    stage_stream() << "Reading the sample table ...\n";
    input_check::check_input_file(input_);
    table_ = table_reader::read_sample_table(input_, trio);
    const table_reader::Family& family = table_.family;
    if (trio != family.has_roles()) exit_error(input_ + (trio ? ": kinasm trio needs the roles pat, mat and child" : ": kinasm samples takes no roles; run kinasm trio for a family"), Exit::input);
    if (!trio && table_.rows.size() < 2) exit_error(input_ + ": kinasm samples needs two or more samples", Exit::input);
    for (const char* column : {"utg", "ctg1", "ctg2"}) {
        if (!table_.has_column(column)) exit_error(input_ + ": column " + column + " is missing", Exit::input);
    }
    for (const table_reader::Row& row : table_.rows) {
        if (family.has(row.sample) && row.hifi.empty() && row.hifi_bam.empty()) lacking_ += (lacking_.empty() ? "" : ", ") + row.sample;
    }
    denovo_ = trio && lacking_.empty();
    log_stream() << "  - " << table_.rows.size() << (trio ? " people" : " samples") << "\n";
    if (trio) log_stream() << "  - De novo filter: " << (denovo_ ? "on" : "off: no HiFi for " + lacking_) << "\n";
    else log_stream() << "  - Co-assembly: " << (coasm_ ? "on" : "off: no --hifiasm") << "\n";
    if (trio ? !denovo_ : !coasm_) input_check::note_unused_reads(table_, {}, std::string("kinasm ") + mode_name_());
}

void Pipeline::check_table_() const {
    bool denovo_options = false, coasm_options = false;
    for (const Option& option : options_) {
        denovo_options |= option.targets[0].first == Step::denovo && !option.given.empty();
        coasm_options |= option.targets[0].first == coasm && option.name != "hifiasm" && !option.given.empty();
    }
    if (mode_ == PipelineMode::trio && !denovo_ && denovo_options) exit_error("--denovo_* options need the de novo filter, which needs hifi or hifi_bam of pat, mat and every child; none for " + lacking_, Exit::usage);
    if (!coasm_ && coasm_options) exit_error("--hifiasm_threads needs --hifiasm", Exit::usage);
    const std::vector<std::vector<std::string>>& min_match = find_option_("min_match")->given;
    if (min_match.size() > 1) exit_error("--min_match is given twice", Exit::usage);
    if (!min_match.empty() && (min_match[0].size() > 1 || min_match[0][0].find(',') != std::string::npos)) exit_error("--min_match takes one value, used by every step", Exit::usage);
}

void Pipeline::check_files_() const {
    std::vector<std::string> files{input_};
    for (const table_reader::Row& row : table_.rows) {
        for (const std::string& cell : {row.utg, row.ctg1, row.ctg2, row.vcf}) {
            if (!cell.empty()) files.push_back(cell);
        }
        if (!denovo_ || !table_.family.has(row.sample)) continue;
        for (const std::string& file : input_check::split_files(row.hifi_bam.empty() ? row.hifi : row.hifi_bam, input_, Exit::input)) files.push_back(file);
    }
    files.insert(files.end(), step_files_.begin(), step_files_.end());
    for (const Option& option : options_) {
        if (!option.given.empty() && std::count(std::begin(resume::SHARED_FILE_NAMES), std::end(resume::SHARED_FILE_NAMES), option.targets[0].second)) files.push_back(option.given.back()[0]);
    }
    const std::string folder = resume::Stages::make_canonical(outdir_) + "/";
    for (const std::string& file : files) {
        if (resume::Stages::make_canonical_prefix(file).starts_with(folder) || resume::Stages::make_canonical(file).starts_with(folder)) exit_error(file + " is inside -o " + outdir_ + ": move it out or choose another -o", Exit::usage);
    }
}

void Pipeline::lock_outdir_() {
    const auto check_folder = [](const std::string& folder, bool make) {
        struct stat st{};
        if (lstat(folder.c_str(), &st) == 0 && S_ISLNK(st.st_mode)) exit_error(folder + " is a symbolic link: give the real folder", Exit::usage);
        if (!make) return;
        std::error_code error;
        std::filesystem::create_directories(folder, error);
        if (error || !std::filesystem::is_directory(folder)) exit_error(folder + ": " + (error ? error.message() : "not a folder"), Exit::io);
    };
    const std::string marker = outdir_ + "/" + MARKER_NAME;
    check_folder(outdir_, true);
    if (!std::filesystem::exists(marker) && !std::filesystem::is_empty(outdir_)) exit_error(outdir_ + " is not a kinasm pipeline folder: choose a new -o", Exit::usage);
    lock_fd_ = open(marker.c_str(), O_RDWR | O_CREAT | O_CLOEXEC | O_NOFOLLOW, 0644);
    if (lock_fd_ < 0) exit_file_error(marker);
    struct flock lock{};
    lock.l_type = F_WRLCK;
    lock.l_whence = SEEK_SET;
    if (fcntl(lock_fd_, F_SETLK, &lock) < 0) {
        if (errno == EACCES || errno == EAGAIN) exit_error("another kinasm run is using " + outdir_, Exit::usage);
        exit_file_error(marker);
    }
    char text[16] = {};
    const ssize_t length = read(lock_fd_, text, sizeof(text) - 1);
    const std::string mode = std::string(text, length > 0 ? static_cast<size_t>(length) : 0);
    if (!mode.empty() && mode != std::string(mode_name_()) + "\n") exit_error(outdir_ + " holds a " + mode.substr(0, mode.find('\n')) + " run: choose another -o", Exit::usage);
    for (Step step : ALL_STEPS) {
        if (is_mode_step(mode_, step)) check_folder(find_step_folder_(step), has_folder_(step));
    }
}

void Pipeline::write_mode_() const {
    const std::string mode = std::string(mode_name_()) + "\n";
    if (lseek(lock_fd_, 0, SEEK_END) == 0 && write(lock_fd_, mode.c_str(), mode.size()) < 0) exit_file_error(outdir_ + "/" + MARKER_NAME);
}

void Pipeline::remove_off_steps_() const {
    const PipelineMode other = mode_ == PipelineMode::trio ? PipelineMode::samples : PipelineMode::trio;
    std::error_code error;
    const auto is_folder = [&](const std::string& folder) { return std::filesystem::is_directory(std::filesystem::symlink_status(folder, error)); };
    const std::string denovo_folder = find_step_folder_(Step::denovo);
    if (is_mode_step(mode_, Step::denovo) && !denovo_ && is_folder(denovo_folder)) {
        resume::Stages::remove_stages(denovo_folder + "/out.denovo", DenovoFilter::STAGES, {});
        std::filesystem::remove(denovo_folder, error);
        log_stream() << "  - De novo filter off: removed the earlier de novo results in " << denovo_folder << "\n";
    }
    for (Step step : ALL_STEPS) {
        const std::string folder = find_step_folder_(step), other_folder = outdir_ + "/" + name_step_folder(other, step);
        if (is_mode_step(other, step) && (!is_mode_step(mode_, step) || other_folder != folder) && is_folder(other_folder)) std::filesystem::remove(other_folder, error);
    }
}

// An empty co-assembly table for msfix when --hifiasm is not given; coasm's own results stay for a later run with it
void Pipeline::write_coasm_table_() const {
    if (mode_ != PipelineMode::samples) return;
    const std::string path = find_step_folder_(coasm) + "/" + EMPTY_COASM_NAME, text = "region\tctg1\tctg2\n";
    std::error_code error;
    if (coasm_) {
        std::filesystem::remove(path, error);
        return;
    }
    std::ifstream in(path);
    std::stringstream old;
    old << in.rdbuf();
    if (in && old.str() == text) return;
    std::ofstream out(path + ".tmp");
    out << text;
    if (!out.flush()) exit_error(path + ".tmp: write error", Exit::io);
    std::filesystem::rename(path + ".tmp", path);
}

std::vector<std::string> Pipeline::list_vcfs_() const {
    std::vector<std::string> vcfs;
    for (const std::string& child : table_.family.children) {
        const std::string prefix = find_step_folder_(gapfill) + "/out." + child;
        vcfs.insert(vcfs.end(), {prefix + ".hap1.bubbles.vcf.gz", prefix + ".hap2.bubbles.vcf.gz"});
    }
    return vcfs;
}

// ------ Steps ------

std::string Pipeline::find_graph_() const {
    const std::string prefix = find_step_folder_(collapse) + "/out.";
    return prefix + "iter" + std::to_string(iterations_) + ".collapse.gfa.gz";
}

std::string Pipeline::find_coasm_table_() const {
    return find_step_folder_(coasm) + "/" + (coasm_ ? "out.coasm.tsv" : EMPTY_COASM_NAME);
}

std::vector<std::string> Pipeline::make_args_(Step step) const {
    const std::string folder = find_step_folder_(step) + "/";
    std::vector<std::string> args;
    if (step == collapse) {
        args = {"-i", input_, "-p", folder + "out"};
    } else if (step == msreads) {
        args = {"-g", find_graph_(), "-i", input_, "-m"};
        args.insert(args.end(), maps_.begin(), maps_.end());
        args.insert(args.end(), {"-p", folder + "out"});
    } else if (step == coasm) {
        args = {"-i", input_, "--msreads", find_step_folder_(msreads) + "/out", "-p", folder + "out"};
    } else if (step == msfix) {
        args = {"-g", find_graph_(), "-r", find_step_folder_(msreads) + "/out.msreads.regions.tsv", "-a", find_coasm_table_(), "-p", folder + "out"};
    } else if (step == gapfill) {
        args = {"-i", input_, "-g", mode_ == PipelineMode::samples ? find_step_folder_(msfix) + "/out.msfix.gfa.gz" : find_graph_(), "-p", folder + "out"};
        if (mode_ == PipelineMode::trio) args.insert(args.end(), {"--vcf_coord", "original"});
    } else {
        args = {"-i", input_, "-p", folder + "out", "--vcf"};
        const std::vector<std::string> vcfs = list_vcfs_();
        args.insert(args.end(), vcfs.begin(), vcfs.end());
    }
    args.push_back("--resume");
    args.insert(args.end(), {"-t", std::to_string(threads_)});
    for (const Option& option : options_) {
        for (const auto& [target, name] : option.targets) {
            if (target != step) continue;
            for (const std::vector<std::string>& tokens : option.given) {
                args.push_back("--" + name);
                args.insert(args.end(), tokens.begin(), tokens.end());
            }
        }
    }
    return args;
}

void Pipeline::check_steps_() {
    for (const table_reader::Row& row : table_.rows) {
        maps_.push_back(find_step_folder_(collapse) + "/out." + row.sample + ".reads.map.gz");
        maps_.push_back(find_step_folder_(collapse) + "/out." + row.sample + ".collapse.map.gz");
    }
    for (Step step : list_steps_()) {
        std::vector<std::string> args = make_args_(step);
        args.insert(args.begin(), {program_, STEP_NAMES[static_cast<int>(step)]});
        std::vector<char*> argv;
        for (std::string& arg : args) argv.push_back(arg.data());
        argv.push_back(nullptr);
        std::vector<std::pair<std::string, std::string>> names;
        for (const Option& option : options_) {
            for (const auto& [target, name] : option.targets) {
                if (target == step && name != option.name) names.emplace_back("--" + name, "--" + option.name);
            }
        }
        logger_detail::option_names = std::move(names);
        optind = 0;
        const AppConfig cfg = MAIN_STEPS[static_cast<int>(step)](static_cast<int>(args.size()), argv.data());
        logger_detail::option_names.clear();
        if (step == collapse) iterations_ = cfg.collapse.iterations;
        const std::vector<std::string> files = step == coasm ? Coasm::list_input_files(cfg.coasm) : step == Step::denovo ? DenovoFilter::list_input_files(cfg.denovo) : std::vector<std::string>();
        step_files_.insert(step_files_.end(), files.begin(), files.end());
    }
}

void Pipeline::find_maps_() {
    std::vector<std::string> keys;
    const std::string prefix = find_step_folder_(collapse) + "/out.";
    for (const table_reader::Row& row : table_.rows) keys.push_back(prefix + row.sample);
    for (uint32_t iter = 0; iter <= iterations_; ++iter) keys.push_back(prefix + "iter" + std::to_string(iter));
    maps_.clear();
    for (const std::string& key : keys) {
        for (const std::string& file : resume::Stages::read_outputs(key)) {
            if (file.ends_with(".map.gz")) maps_.push_back(file);
        }
    }
    std::sort(maps_.begin(), maps_.end());
    const size_t reads = std::count_if(maps_.begin(), maps_.end(), MsReadsOpts::is_reads_map);
    if (reads == 0) exit_error("collapse left no .reads.map.gz maps in " + find_step_folder_(collapse), Exit::input);
    if (reads == maps_.size()) exit_error("collapse merged nothing, so msreads has no coordinate map: the samples in " + input_ + " share no contigs at these collapse options", Exit::input);
}

void Pipeline::run_step_(Step step) {
    const std::vector<Step> steps = list_steps_();
    const std::string name = STEP_NAMES[static_cast<int>(step)];
    stage_stream() << "Pipeline " << std::find(steps.begin(), steps.end(), step) - steps.begin() + 1 << "/" << steps.size() << ": " << name << "\n";
    std::vector<std::string> argv = make_args_(step);
    argv.insert(argv.begin(), {program_, name});
    const ProgramExit exit = run_program("/proc/self/exe", argv, "");
    if (exit.signal != 0) exit_error(name + " was killed by signal " + std::to_string(exit.signal) + "; rerun the same command, finished steps are reused", Exit::program);
    if (exit.status != 0) exit_error(name + " failed (exit " + std::to_string(exit.status) + "), see its message above; fix it and rerun, finished steps are reused", static_cast<Exit>(exit.status));
}

void Pipeline::run() {
    read_table_();
    check_table_();
    lock_outdir_();
    check_steps_();
    check_files_();
    write_mode_();
    remove_off_steps_();
    write_coasm_table_();
    for (Step step : list_steps_()) {
        run_step_(step);
        if (step == collapse && mode_ == PipelineMode::samples) find_maps_();
    }
    stage_stream() << "Results in " << find_step_folder_(gapfill) << (denovo_ ? " and " + find_step_folder_(Step::denovo) : "") << "\n";
    if (mode_ == PipelineMode::trio && !denovo_) log_stream() << "  - No de novo filter: no hifi or hifi_bam for " << lacking_ << "\n";
}
