#pragma once
// Tables with a header line, plain or gz: tab-separated (an empty cell reads as .) or whitespace-separated; a repeated read column joins its cells with ,
#include "GZ_chunk_reader.hpp"
#include "logger.hpp"

#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace table_reader {

inline const std::vector<std::string> TABLE_COLUMNS{"sample", "role", "utg", "ctg1", "ctg2", "vcf", "hifi", "hifi_bam", "ont", "ont_bam", "hic_r1", "hic_r2"};
inline const std::vector<std::string> READ_COLUMNS{"hifi", "hifi_bam", "ont", "ont_bam", "hic_r1", "hic_r2"};  // read columns; only these may repeat

struct Family {
    std::string pat, mat;
    std::vector<std::string> children;
    bool has_roles() const { return !pat.empty(); }
    bool has(const std::string& name) const;
    const std::string& parent(int k) const { return k ? mat : pat; }
    std::string format_roles() const;
};

struct Row {
    std::string sample, utg, ctg1, ctg2, vcf, hifi, hifi_bam, ont, ont_bam, hic_r1, hic_r2;
};

struct SampleTable {
    std::string file;
    std::vector<std::string> columns;
    std::vector<Row> rows;
    Family family;
    bool has_column(const std::string& column) const { return std::count(columns.begin(), columns.end(), column) > 0; }
    bool has_sample(const std::string& name) const { return std::any_of(rows.begin(), rows.end(), [&](const Row& row) { return row.sample == name; }); }
};

std::vector<std::string> split_fields(const std::string& line, bool tabs);
std::string read_sample_name(const std::string& cell, const std::string& table);
SampleTable read_sample_table(const std::string& file, bool needs_child);

// Calls on_row(field) per row, field(column) giving its cell or "."; returns the header
template <typename OnRow> std::vector<std::string> read_table(const std::string& file, const std::vector<std::string>& required, OnRow on_row, const std::vector<std::string>& known = {}) {
    static const std::string none = ".";
    std::vector<std::string> header;
    std::unordered_map<std::string, std::vector<size_t>> column_of;
    std::vector<std::string> repeated;
    bool tabs = false;
    GzChunkReader reader(file);
    std::string line;
    for (uint64_t line_no = 1; reader.readLine(line); ++line_no) {
        if (line.empty() || line[0] == '#') continue;
        if (header.empty()) tabs = line.find('\t') != std::string::npos;
        std::vector<std::string> fields = split_fields(line, tabs);
        if (fields.empty()) continue;
        if (header.empty()) {
            while (!fields.empty() && fields.back() == none) fields.pop_back();
            header = fields;
            std::string names;
            for (const std::string& column : known) names += ' ' + column;
            for (size_t i = 0; i < header.size(); ++i) {
                std::vector<size_t>& list = column_of[header[i]];
                list.push_back(i);
                if (!known.empty() && !std::count(known.begin(), known.end(), header[i])) exit_error(file + ": unknown column " + header[i] + "; the columns are" + names, Exit::input);
                if (list.size() == 2 && !std::count(READ_COLUMNS.begin(), READ_COLUMNS.end(), header[i])) exit_error(file + ": column " + header[i] + " appears twice", Exit::input);
                if (list.size() == 2) repeated.push_back(header[i]);
            }
            for (const std::string& column : required) {
                if (!column_of.count(column)) exit_error(file + ": column " + column + " is missing", Exit::input);
            }
            continue;
        }
        while (fields.size() > header.size() && fields.back() == none) fields.pop_back();
        if (fields.size() != header.size()) exit_error(file + ": line " + std::to_string(line_no) + " has " + std::to_string(fields.size()) + " fields, the header " + std::to_string(header.size()), Exit::input);
        std::unordered_map<std::string, std::string> joined;
        for (const std::string& column : repeated) {
            std::string& cell = joined[column];
            for (size_t i : column_of[column]) {
                if (fields[i] != none) cell += (cell.empty() ? "" : ",") + fields[i];
            }
            if (cell.empty()) cell = none;
        }
        on_row([&](const std::string& column) -> const std::string& {
            const auto it = column_of.find(column);
            if (it == column_of.end()) return none;
            return it->second.size() == 1 ? fields[it->second[0]] : joined[column];
        });
    }
    if (header.empty()) exit_error(file + ": no header line", Exit::input);
    return header;
}

}  // namespace table_reader
