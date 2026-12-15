#pragma once
// resume.hpp: --resume: a stage writes its outputs under their own names and lists them in its record <key>.done; <key>.tmp/ is its scratch folder
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace resume {

inline constexpr std::string_view SHARED_FILE_NAMES[] = {"haploid_ref", "ref", "panel", "offspring"};

struct Stage {
    std::string key, lines;
    std::vector<std::string> inputs;  // canonical paths
    bool reused;
};

void check_args(int argc, char** argv);
std::string hash_file(const std::string& path);

class Stages {
public:
    Stages(int argc, char** argv, bool resume, const std::string& table_args);
    const std::vector<std::string>& args() const;
    const std::string& program() const;
    Stage check(const std::string& key, const std::vector<std::string>& inputs, const std::vector<std::string>& args) const;
    void start(const Stage& stage, const std::vector<std::string>& outputs) const;
    void finish(const Stage& stage, const std::vector<std::string>& outputs) const;
    static std::string find_record(const std::string& key);
    static std::string make_canonical(const std::string& path);
    static std::string make_canonical_prefix(const std::string& prefix);
    static std::string make_stage_key(const std::string& key, std::string_view stage, const std::string& id = "");
    static std::vector<std::string> read_outputs(const std::string& key);
    static void remove_stage(const std::string& key, const std::vector<std::string>& kept = {});
    static void remove_stages(const std::string& key, std::span<const std::string_view> stages, const std::vector<std::string>& keep);
private:
    std::vector<std::string> args_;  // program hash, canonical arguments, then the table args
    std::vector<std::string> files_;  // canonical files of the command line; no output may overwrite them
    bool resume_;
};

}  // namespace resume
