#pragma once

#include <string>
#include <vector>

// One row per sample. UTG mode fills utgFiles only; CTG mode fills utgFiles, ctg1Files and ctg2Files.
struct CollapseConfig {
    std::vector<std::string> sampleNames;
    std::vector<std::string> utgFiles;   // p_utg GFA; the read source in CTG mode
    std::vector<std::string> ctg1Files;  // haplotype-1 p_ctg GFA (CTG mode)
    std::vector<std::string> ctg2Files;  // haplotype-2 p_ctg GFA (CTG mode)
    std::vector<std::string> vcfFiles;   // optional per-sample VCF (CTG mode); empty when absent

    bool ctg_mode() const noexcept { return !ctg1Files.empty(); }
};

CollapseConfig parse_collapse_config(const std::string& filename);
