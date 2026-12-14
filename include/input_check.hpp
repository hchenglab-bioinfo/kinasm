#pragma once
// Start checks of user input files: names, existence, reads at the start, BAMs sorted, indexed and aligned to the person's contigs
#include "table_reader.hpp"

#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace input_check {

using ContigLengths = std::vector<std::pair<std::string, uint64_t>>;

enum class Reads : uint8_t { hifi, ont };
enum class AssemblyUse : uint8_t { unitigs, placements, contigs };  // what a command needs of the GFAs

struct ReadSet {
    std::vector<std::string> files;
    bool bam = false;
};

inline constexpr const char* READS_NAMES[] = {"hifi", "ont"};

std::vector<std::string> split_files(const std::string& cell, const std::string& where, Exit code);
void check_input_file(const std::string& file);
void check_distinct_files(const std::vector<std::string>& files, Exit code);
void check_output_file(const std::string& output, const std::vector<std::string>& inputs);
void check_fasta(const std::string& file, const std::string& option);
std::string find_bam_index(const std::string& bam);
bool is_fasta(const std::string& assembly);
size_t read_contigs(const std::string& assembly, const std::function<bool(std::string_view name, std::string_view seq)>& on_contig, bool lengths = false);
uint64_t parse_segment_length(std::string_view line, const std::string& assembly);
ContigLengths read_contig_lengths(const std::string& assembly);
void check_bam(const std::string& bam, const ContigLengths& contigs, const std::string& assembly);
ReadSet select_reads(const table_reader::Row& row, Reads kind, const std::string& table);
void check_reads(const table_reader::Row& row, const std::vector<ReadSet>& sets, const std::string& table);
void check_assemblies(const table_reader::SampleTable& table, AssemblyUse use);
void note_unused_reads(const table_reader::SampleTable& table, const std::vector<std::string>& used, const std::string& command);

}  // namespace input_check
