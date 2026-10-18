#include "../include/CollapseConfig.hpp"
#include "../include/gfa_name_check.hpp"
#include "../include/logger.hpp"

#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace {

[[noreturn]] void config_error(
    const char* section,
    const std::string& filename,
    size_t line_no,
    const std::string& reason,
    const std::string& sample = {}
) {
    error_stream() << "Invalid collapse input " << section << "\n";
    const std::string location = line_no > 0
        ? filename + ':' + std::to_string(line_no)
        : filename;
    error_stream() << "  - File: " << location << "\n";
    if (!sample.empty()) error_stream() << "  - Sample: " << sample << "\n";
    error_stream() << "  - Reason: " << reason << "\n";
    std::exit(1);
}

struct Columns {
    static constexpr size_t absent = std::numeric_limits<size_t>::max();

    size_t sample{absent};
    size_t utg{absent};
    size_t ctg1{absent};
    size_t ctg2{absent};
    size_t vcf{absent};
    size_t count{0};

    bool has(size_t column) const noexcept { return column != absent; }
    bool ctg_mode() const noexcept { return has(ctg1); }
};

// Accepted schemas: `sample utg` (UTG mode) or `sample utg ctg1 ctg2 [vcf]` (CTG mode).
Columns parse_header(
    const std::vector<std::string>& header,
    const std::string& filename,
    size_t line_no
) {
    Columns columns;
    columns.count = header.size();

    for (size_t i = 0; i < header.size(); ++i) {
        size_t* column = nullptr;
        if      (header[i] == "sample") column = &columns.sample;
        else if (header[i] == "utg")    column = &columns.utg;
        else if (header[i] == "ctg1")   column = &columns.ctg1;
        else if (header[i] == "ctg2")   column = &columns.ctg2;
        else if (header[i] == "vcf")    column = &columns.vcf;
        else {
            config_error(
                "header", filename, line_no,
                "unknown column '" + header[i] +
                    "'; supported columns are sample, utg, ctg1, ctg2, and vcf"
            );
        }

        if (*column != Columns::absent) {
            config_error(
                "header", filename, line_no,
                "duplicate column '" + header[i] + "'"
            );
        }
        *column = i;
    }

    if (!columns.has(columns.sample)) {
        config_error("header", filename, line_no, "missing required column 'sample'");
    }
    if (!columns.has(columns.utg)) {
        config_error("header", filename, line_no, "missing required column 'utg'");
    }
    if (columns.has(columns.ctg1) != columns.has(columns.ctg2)) {
        config_error(
            "header", filename, line_no,
            "columns 'ctg1' and 'ctg2' must be provided together"
        );
    }
    if (columns.has(columns.vcf) && !columns.ctg_mode()) {
        config_error(
            "header", filename, line_no,
            "column 'vcf' requires CTG mode (columns 'ctg1' and 'ctg2')"
        );
    }

    return columns;
}

}  // namespace

CollapseConfig parse_collapse_config(const std::string& filename) {
    std::ifstream input(filename);
    if (!input) config_error("file", filename, 0, "cannot open file");

    CollapseConfig config;
    std::unordered_map<std::string, size_t> sample_lines;
    Columns layout;
    bool header_read = false;
    size_t line_no = 0;
    std::string line;

    while (std::getline(input, line)) {
        ++line_no;

        std::istringstream fields(line);
        std::vector<std::string> values;
        for (std::string value; fields >> value;) values.push_back(std::move(value));

        if (values.empty() || values.front().front() == '#') continue;
        if (!header_read) {
            layout = parse_header(values, filename, line_no);
            header_read = true;
            continue;
        }

        const std::string raw_sample = layout.sample < values.size()
            ? values[layout.sample]
            : std::string{};
        if (values.size() != layout.count) {
            config_error(
                "row", filename, line_no,
                "expected " + std::to_string(layout.count) +
                    " fields from the header, found " + std::to_string(values.size()),
                raw_sample
            );
        }

        auto require_value = [&](size_t column, const char* name) -> const std::string& {
            if (values[column] == ".") {
                config_error(
                    "row", filename, line_no,
                    "column '" + std::string(name) + "' cannot be '.'",
                    raw_sample
                );
            }
            return values[column];
        };

        require_value(layout.sample, "sample");
        require_value(layout.utg, "utg");
        if (layout.ctg_mode()) {
            require_value(layout.ctg1, "ctg1");
            require_value(layout.ctg2, "ctg2");
        }

        std::string sample = gfa_name_check::normalize_name(raw_sample);
        values[layout.sample] = sample;

        const auto [it, inserted] = sample_lines.emplace(sample, line_no);
        if (!inserted) {
            config_error(
                "row", filename, line_no,
                "duplicate sample name (first at line " + std::to_string(it->second) + "; ':', ';', ',', '-' and '+' count as '_')",
                raw_sample
            );
        }

        config.sampleNames.push_back(std::move(values[layout.sample]));
        config.utgFiles.push_back(std::move(values[layout.utg]));
        if (layout.ctg_mode()) {
            config.ctg1Files.push_back(std::move(values[layout.ctg1]));
            config.ctg2Files.push_back(std::move(values[layout.ctg2]));
            if (layout.has(layout.vcf)) {
                std::string vcf = std::move(values[layout.vcf]);
                if (vcf == ".") vcf.clear();
                config.vcfFiles.push_back(std::move(vcf));
            }
        }
    }

    if (!header_read) config_error("header", filename, 0, "missing header");
    if (config.sampleNames.empty()) {
        config_error("file", filename, 0, "no sample rows after the header");
    }

    return config;
}
