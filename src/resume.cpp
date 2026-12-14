#include "resume.hpp"
#include "logger.hpp"

#include <sys/stat.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string_view>

namespace resume {

static constexpr uint64_t FNV_OFFSET = 14695981039346656037ULL, FNV_PRIME = 1099511628211ULL;
static constexpr size_t HASH_CHUNK = 1 << 20;
static constexpr std::string_view STEP_FILE_NAMES[] = {"i", "input", "g", "gfa", "r", "regions", "a", "asm"};
static constexpr std::string_view LIST_NAMES[] = {"m", "map", "vcf", "vcf_genome"};  // options naming several files
static constexpr std::string_view PREFIX_NAMES[] = {"p", "prefix", "msreads"};

enum class PathKind : uint8_t { none, file, list, prefix };

static bool stat_file(const std::string& path, int64_t& size, int64_t& mtime_ns) {
    struct stat st;
    if (::stat(path.c_str(), &st) != 0) return false;
    size = st.st_size;
    mtime_ns = static_cast<int64_t>(st.st_mtim.tv_sec) * 1'000'000'000 + st.st_mtim.tv_nsec;
    return true;
}

static std::string make_input_line(const std::string& input) {
    int64_t size = -1, mtime_ns = -1;
    stat_file(input, size, mtime_ns);
    return "in " + std::to_string(size) + " " + std::to_string(mtime_ns) + " " + input + "\n";
}

static std::string find_folder(const std::string& key) {
    return key.substr(0, key.rfind('/') + 1);
}

static bool is_output_name(const std::string& name) {
    return !name.empty() && name != "." && name != ".." && name.find('/') == std::string::npos;
}

static PathKind find_path_kind(std::string_view option) {
    const std::string_view name = option.substr(std::min(option.find_first_not_of('-'), option.size()));
    const auto listed = [&](const auto& names) { return std::count(std::begin(names), std::end(names), name) > 0; };
    return listed(PREFIX_NAMES) ? PathKind::prefix : listed(LIST_NAMES) ? PathKind::list : listed(STEP_FILE_NAMES) || listed(SHARED_FILE_NAMES) ? PathKind::file : PathKind::none;
}

static std::string make_canonical_value(std::string_view value, PathKind kind, std::vector<std::string>& files) {
    if (kind == PathKind::prefix) return Stages::make_canonical_prefix(std::string(value));
    std::string paths;
    for (size_t begin = 0, end = 0; begin <= value.size(); begin = end + 1) {
        end = kind == PathKind::list ? std::min(value.find(',', begin), value.size()) : value.size();
        files.push_back(Stages::make_canonical(std::string(value.substr(begin, end - begin))));
        paths += (begin ? "," : "") + files.back();
    }
    return paths;
}

// ------ Records: program <args[0]>, arg <args[i]>, in <size> <mtime> <absolute path>, out <size> <file name next to the key>, end <outputs> ------

static std::string find_change(std::istream& record, const std::string& key, const std::string& lines, const std::string& program) {
    std::istringstream expected(lines);
    std::string line;
    for (std::string want; std::getline(expected, want);) {
        if (!std::getline(record, line)) return "record incomplete";
        if (line == want) continue;
        if (want.starts_with("program ")) return want.substr(8) == program ? "kinasm changed" : "options or table changed";
        if (want.starts_with("arg ") || line.starts_with("arg ")) return "options or table changed";
        return want.substr(want.find(' ', want.find(' ', 3) + 1) + 1) + (want.starts_with("in -1 ") ? " missing" : " changed");
    }
    size_t outputs = 0;
    int64_t size = 0, mtime_ns = 0;
    while (std::getline(record, line) && line.starts_with("out ")) {
        const size_t space = line.find(' ', 4);
        const std::string name = line.substr(space + 1), path = find_folder(key) + name;
        if (!is_output_name(name)) return "record incomplete";
        if (line.starts_with("out -1 ")) return "stopped before the end";
        if (!stat_file(path, size, mtime_ns)) return path + " missing";
        if (std::to_string(size) != line.substr(4, space - 4)) return path + " changed";
        ++outputs;
    }
    return line == "end " + std::to_string(outputs) ? "" : line.starts_with("in ") ? "inputs changed" : "record incomplete";
}

// ------ Stages ------

std::string hash_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) exit_file_error(path);
    std::string chunk(HASH_CHUNK, '\0');
    uint64_t hash = FNV_OFFSET;
    while (in.read(chunk.data(), static_cast<std::streamsize>(chunk.size())) || in.gcount() > 0) {
        for (std::streamsize i = 0; i < in.gcount(); ++i) hash = (hash ^ static_cast<uint8_t>(chunk[i])) * FNV_PRIME;
    }
    if (in.bad()) exit_error(path + ": read error", Exit::io);
    char text[17];
    std::snprintf(text, sizeof text, "%016llx", static_cast<unsigned long long>(hash));
    return text;
}

void check_args(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        if (const char* end = std::strchr(argv[i], '\n')) exit_error("an argument holds a line break, which the resume records cannot keep: " + std::string(argv[i], end - argv[i]) + "...", Exit::usage);
    }
}

// Record args: program hash, arguments with canonical paths (no -t, -d, --indexes, --resume), table args; the files named on the command line
Stages::Stages(int argc, char** argv, bool resume, const std::string& table_args) : args_{hash_file("/proc/self/exe")}, resume_(resume) {
    check_args(argc, argv);
    PathKind kind = PathKind::none;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i];
        if (arg == "--resume" || arg == "-d" || arg == "--debug") continue;
        if (arg == "-t" || arg == "--threads" || arg == "--indexes") {
            ++i;
            continue;
        }
        if ((arg.starts_with("-t") && std::isdigit(static_cast<unsigned char>(arg[2]))) || arg.starts_with("--threads=") || arg.starts_with("--indexes=")) continue;
        if (!arg.starts_with('-')) {
            args_.push_back(kind == PathKind::none ? std::string(arg) : make_canonical_value(arg, kind, files_));
            continue;
        }
        const size_t name_end = std::min(arg.starts_with("--") ? arg.find('=') : 2, arg.size()), value = name_end + (arg.substr(name_end).starts_with('='));
        kind = find_path_kind(arg.substr(0, name_end));
        args_.push_back(kind != PathKind::none && value < arg.size() ? std::string(arg.substr(0, value)) + make_canonical_value(arg.substr(value), kind, files_) : std::string(arg));
    }
    if (!table_args.empty()) args_.push_back(table_args);
}

const std::vector<std::string>& Stages::args() const { return args_; }

const std::string& Stages::program() const { return args_[0]; }

std::string Stages::find_record(const std::string& key) { return key + ".done"; }

std::string Stages::make_canonical(const std::string& path) {
    if (path.empty()) return path;
    std::error_code error;
    std::filesystem::path canonical = std::filesystem::absolute(path, error);
    if (!error) canonical = std::filesystem::weakly_canonical(canonical, error);
    if (error) exit_error(path + ": " + error.message(), Exit::io);
    return canonical.string();
}

std::string Stages::make_canonical_prefix(const std::string& prefix) {
    const std::filesystem::path path(prefix);
    return (std::filesystem::path(make_canonical(path.has_parent_path() ? path.parent_path().string() : ".")) / path.filename()).string();
}

Stage Stages::check(const std::string& key, const std::vector<std::string>& inputs, const std::vector<std::string>& args) const {
    Stage stage{key, "program " + args[0] + "\n", {}, false};
    for (size_t i = 1; i < args.size(); ++i) stage.lines += "arg " + args[i] + "\n";
    for (const std::string& input : inputs) {
        stage.inputs.push_back(make_canonical(input));
        stage.lines += make_input_line(stage.inputs.back());
    }
    if (!resume_) return stage;
    std::ifstream record(find_record(key));
    if (!record) return stage;
    const std::string reason = find_change(record, key, stage.lines, program());
    stage.reused = reason.empty();
    log_stream() << (stage.reused ? "  - Reused from an earlier run: " + key + "\n" : "  - Run again (" + reason + "): " + key + "\n");
    return stage;
}

// The record: the stage lines, an out line per output, then end; while the stage runs every output is listed with size -1, so a stopped stage is cleaned up but never reused
static void write_record(const Stage& stage, const std::vector<std::string>& outputs, bool running) {
    std::string text = stage.lines;
    size_t written = 0;
    int64_t size = 0, mtime_ns = 0;
    for (const std::string& file : outputs) {
        if (!running && !stat_file(file, size, mtime_ns)) continue;
        text += "out " + std::to_string(running ? -1 : size) + " " + std::filesystem::path(file).filename().string() + "\n";
        ++written;
    }
    text += "end " + std::to_string(written) + "\n";
    const std::string record = Stages::find_record(stage.key);
    {
        std::ofstream out(record + ".tmp");
        out << text;
        if (!out.flush()) exit_error(record + ".tmp: write error", Exit::io);
    }
    std::filesystem::rename(record + ".tmp", record);
}

void Stages::start(const Stage& stage, const std::vector<std::string>& outputs) const {
    std::vector<std::string> removed = read_outputs(stage.key);
    removed.insert(removed.end(), outputs.begin(), outputs.end());
    for (const std::string& file : removed) {
        const std::string path = make_canonical(file);
        if (std::count(stage.inputs.begin(), stage.inputs.end(), path) + std::count(files_.begin(), files_.end(), path) > 0) exit_error(file + ": an output would overwrite this input; use another -p", Exit::usage);
    }
    remove_stage(stage.key);
    std::error_code error;
    for (const std::string& file : outputs) std::filesystem::remove(file, error);
    std::filesystem::create_directory(stage.key + ".tmp", error);
    if (error) exit_error(stage.key + ".tmp: " + error.message(), Exit::io);
    write_record(stage, outputs, true);
}

void Stages::finish(const Stage& stage, const std::vector<std::string>& outputs) const {
    std::filesystem::remove_all(stage.key + ".tmp");
    write_record(stage, outputs, false);
}

std::vector<std::string> Stages::read_outputs(const std::string& key) {
    std::vector<std::string> files;
    std::ifstream record(find_record(key));
    for (std::string line; std::getline(record, line);) {
        if (line.starts_with("end ")) return line.substr(4) == std::to_string(files.size()) ? files : std::vector<std::string>();
        if (!line.starts_with("out ")) continue;
        const std::string name = line.substr(line.find(' ', 4) + 1);
        if (!is_output_name(name)) return {};
        files.push_back(find_folder(key) + name);
    }
    return {};
}

void Stages::remove_stage(const std::string& key, const std::vector<std::string>& kept) {
    std::error_code error;
    for (const std::string& file : read_outputs(key)) {
        if (!std::count(kept.begin(), kept.end(), file)) std::filesystem::remove(file, error);
    }
    std::filesystem::remove(find_record(key), error);
    std::filesystem::remove_all(key + ".tmp", error);
}

std::string Stages::make_stage_key(const std::string& key, std::string_view stage, const std::string& id) {
    return key + "." + std::string(stage.substr(0, stage.find('*'))) + id;
}

void Stages::remove_stages(const std::string& key, std::span<const std::string_view> stages, const std::vector<std::string>& keep) {
    const std::string folder = find_folder(key), record = find_record("");
    const auto is_id = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; };
    const auto is_key = [&](std::string_view name) {
        if (std::count(keep.begin(), keep.end(), name)) return false;
        if (name == key) return true;
        if (!name.starts_with(key + '.')) return false;
        name.remove_prefix(key.size() + 1);
        return std::any_of(stages.begin(), stages.end(), [&](std::string_view stage) {
            if (!stage.ends_with('*')) return name == stage;
            stage.remove_suffix(1);
            return name.size() > stage.size() && name.starts_with(stage) && std::all_of(name.begin() + stage.size(), name.end(), is_id);
        });
    };
    std::error_code error;
    std::vector<std::string> keys, tmps;
    for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator(folder.empty() ? "." : folder, error)) {
        const std::string path = folder + entry.path().filename().string();
        std::string_view name = path;
        if (name.ends_with(".tmp")) {
            name.remove_suffix(4);
            if (name.ends_with(record)) name.remove_suffix(record.size());
            if (is_key(name)) tmps.push_back(path);
        } else if (name.ends_with(record)) {
            name.remove_suffix(record.size());
            if (is_key(name)) keys.emplace_back(name);
        }
    }
    for (const std::string& stage_key : keys) remove_stage(stage_key);
    for (const std::string& tmp : tmps) std::filesystem::remove_all(tmp, error);
}

}  // namespace resume
