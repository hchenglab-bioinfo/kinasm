#pragma once
// trio and samples: collapse, msreads, coasm, msfix, gapfill and denovo as child processes of this binary, resumable
#include "table_reader.hpp"

#include <cstdint>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

enum class PipelineMode : uint8_t { trio, samples };
enum class PipelineStep : uint8_t { collapse, msreads, coasm, msfix, gapfill, denovo };

int run_pipeline(PipelineMode mode, int argc, char** argv);

class Pipeline {
public:
    explicit Pipeline(PipelineMode mode);
    void parse_options(int argc, char** argv);
    void run();
private:
    using Step = PipelineStep;
    struct Option {
        std::string name, type, help, section;
        char letter = 0;
        std::vector<std::string> notes;
        bool advanced = true;  // shown only with -H
        std::vector<std::pair<Step, std::string>> targets;  // (step, its option name)
        std::vector<std::vector<std::string>> given;
    };

    PipelineMode mode_;
    std::string program_, input_, outdir_ = "out", lacking_;  // lacking_: family members without HiFi reads
    int threads_ = 4, lock_fd_ = -1;
    uint32_t iterations_ = 0;
    bool denovo_ = false, coasm_ = false;
    std::vector<Option> options_;
    table_reader::SampleTable table_;
    std::vector<std::string> maps_, step_files_;
    const char* mode_name_() const;
    std::string find_step_folder_(Step step) const;
    bool has_folder_(Step step) const;
    std::vector<Step> list_steps_() const;
    const Option* find_option_(const std::string& name) const;
    bool is_given_(const std::string& name) const;
    void add_step_options_(Step step);
    void print_help_(std::ostream& out, bool advanced) const;
    [[noreturn]] void explain_option_(const std::string& token) const;
    std::string find_graph_() const;
    std::string find_coasm_table_() const;
    std::vector<std::string> list_vcfs_() const;
    std::vector<std::string> make_args_(Step step) const;
    void read_table_();
    void check_table_() const;
    void check_steps_();
    void check_files_() const;
    void lock_outdir_();
    void write_mode_() const;
    void remove_off_steps_() const;
    void write_coasm_table_() const;
    void find_maps_();
    void run_step_(Step step);
};
