#pragma once
#include <algorithm>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "gfa_parser_types.hpp"

constexpr uint32_t NO_UTG = UINT32_MAX;  // no unitig number

struct PathEdit {
    uint64_t begin{0}, end{0}, length{0};
};

struct ContigRange {
    uint64_t begin{0}, end{0};
    bool edited{false};
};

template <class Path>
const std::string& original_contig(const Path& path) { return path.contig.empty() ? path.name : path.contig; }

template <class Path>
uint64_t edit_path_begin(const Path& path, const ContigEdit& edit) { return edit.begin - path.trimmed_bp + edit.shift; }

// Contig bp of path bp [begin, end); a bound in edited sequence goes to the far side of the edit
template <class Path>
ContigRange path_to_contig_range(const Path& path, uint64_t begin, uint64_t end) {
    const std::vector<ContigEdit>& edits = path.contig_edits;
    const auto contig = [&](uint64_t bp, bool upper) {  // the last edit starting at bp or before (an upper bound: before)
        const auto it = std::upper_bound(edits.begin(), edits.end(), bp, [&](uint64_t value, const ContigEdit& edit) { return upper ? value <= edit_path_begin(path, edit) : value < edit_path_begin(path, edit); });
        if (it == edits.begin()) return std::make_pair(path.trimmed_bp + bp, it);
        const ContigEdit& edit = *std::prev(it);
        const uint64_t edit_end = edit_path_begin(path, edit) + edit.length;
        if (upper ? bp <= edit_end : bp < edit_end) return std::make_pair(upper ? edit.end : edit.begin, it);
        return std::make_pair(edit.end + bp - edit_end, it);
    };
    const auto [contig_begin, first] = contig(begin, false);
    ContigRange range{contig_begin, contig(end, true).first, false};
    for (auto it = first == edits.begin() ? first : std::prev(first); it != edits.end() && edit_path_begin(path, *it) < end && !range.edited; ++it) {
        range.edited = it->length > 0 ? edit_path_begin(path, *it) + it->length > begin : edit_path_begin(path, *it) > begin;
    }
    return range;
}

// Path bp of a contig bp; in an edited stretch, where the edit starts on the path; at an insertion, after it, or before it when the bp begins a stretch
template <class Path>
uint64_t contig_to_path_bp(const Path& path, uint64_t bp, bool begin) {
    const std::vector<ContigEdit>& edits = path.contig_edits;
    const auto it = std::upper_bound(edits.begin(), edits.end(), bp, [&](uint64_t value, const ContigEdit& edit) { return begin ? value <= edit.begin : value < edit.begin; });
    if (it == edits.begin()) return bp - path.trimmed_bp;
    const ContigEdit& edit = *std::prev(it);
    return bp < edit.end ? edit_path_begin(path, edit) : edit_path_begin(path, edit) + edit.length + (bp - edit.end);
}

// Length of the original contig of a P line spelling path_length bp
template <class Path>
uint64_t path_to_contig_length(const Path& path, uint64_t path_length) {
    const std::vector<ContigEdit>& edits = path.contig_edits;
    const int64_t added = edits.empty() ? 0 : edits.back().shift + static_cast<int64_t>(edits.back().length) - static_cast<int64_t>(edits.back().end - edits.back().begin);
    return path.trimmed_bp + path_length + path.trimmed_end_bp - added;
}

// The longest chain of index pairs (sorted by the first) whose second indices rise, in order
std::vector<std::pair<uint32_t, uint32_t>> find_rising_pairs(const std::vector<std::pair<uint32_t, uint32_t>>& pairs);

// Edits (by position) of a P line stretch from path bp begin_bp that walked old_walk and now walks new_walk; vertices both walks have in the same order stay unedited
std::vector<PathEdit> find_path_edits(std::span<const Vertex> old_walk, std::span<const Vertex> new_walk, uint64_t begin_bp, const std::vector<GfaNode>& nodes);

// Record edits of a P line (by position, in path bp before any of them): its contig edits follow, those they touch joined
void record_path_edits(GfaPath& path, const std::vector<PathEdit>& bp_edits);

// Record that a P line of path_length bp lost front bp at its start and back bp at its end: TB, TE, CE and UT follow
void record_path_cut(GfaPath& path, uint64_t front, uint64_t back, uint64_t path_length);

// The number of the sample's unitig holding the whole contig stretch (utg000123l: 123); NO_UTG when none does
uint32_t find_utg_number(const GfaPath& path, const ContigRange& range);

// P line tags CE:Z and UT:Z, without the tag name
std::string format_contig_edits(const std::vector<ContigEdit>& edits);
std::vector<ContigEdit> parse_contig_edits(std::string_view text);
std::string format_utg_blocks(const std::vector<UtgBlock>& blocks);
std::vector<UtgBlock> parse_utg_blocks(std::string_view text);
