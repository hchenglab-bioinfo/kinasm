#pragma once
// coasm: each msreads region's reads from every sample, the user's hifiasm command per region
#include "CommandOptions.hpp"
#include "input_check.hpp"
#include "resume.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

class Coasm {
public:
    static constexpr std::string_view STAGES[] = {"sample.*", "region*"};
    Coasm(CoasmOpts opts, const resume::Stages& stages);
    static void check_inputs(const CoasmOpts& opts);
    static std::vector<std::string> list_input_files(const CoasmOpts& opts);
    void run();
private:
    using Reads = input_check::Reads;
    struct Sample {
        std::string name;
        Reads kind;  // hifi when the row has HiFi, else ont
        input_check::ReadSet listed;
        std::vector<std::string> window_bams, hic_r1, hic_r2;  // window_bams: ONT BAMs read by region window
    };
    struct Window { std::string contig; int64_t begin, end; };
    static constexpr size_t EXTRACT_BUFFER = 1ULL << 30;
    static constexpr size_t FAILED_LOG_LINES = 5;
    CoasmOpts opts_;
    const resume::Stages& stages_;
    std::vector<std::string> words_;
    std::string program_;
    std::vector<Sample> samples_;
    std::vector<std::vector<std::string>> sample_args_;
    std::vector<uint32_t> regions_;
    std::vector<std::map<uint32_t, std::vector<Window>>> windows_;  // sample -> region -> ONT windows
    std::vector<std::vector<uint32_t>> sample_regions_;  // sample -> regions listing its reads or ONT windows
    std::vector<std::unordered_set<std::string>> sample_files_;
    static std::vector<Sample> list_samples_(const CoasmOpts& opts);
    static std::vector<std::string> list_read_files_(const Sample& s);
    static std::vector<std::string> split_template_(const std::string& hifiasm);
    static std::string find_program_(const std::string& word);
    std::string region_file_(const std::string& sample, uint32_t region, Reads reads) const;
    std::vector<std::string> expand_template_(const std::string& tmp, const std::string& threads, bool canonical) const;
    std::string sample_key_(const Sample& s) const;
    std::vector<std::string> list_sample_inputs_(size_t sample) const;
    std::string region_key_(uint32_t region) const;
    std::vector<std::string> list_region_parts_(uint32_t region, Reads kind) const;
    std::vector<std::string> list_region_inputs_() const;
    std::vector<std::string> region_args_(uint32_t region) const;
    void read_lists_();
    void extract_reads_(size_t sample);
    bool assemble_region_(uint32_t region, const resume::Stage& stage);
    void write_table_();
};
