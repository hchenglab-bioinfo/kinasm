#include "gfa_origin.hpp"
#include "gfa_ctg_collapser.hpp"

#include <queue>
#include <unordered_map>

namespace {

void set_edit_shifts(std::vector<ContigEdit>& edits) {
    int64_t shift = 0;
    for (ContigEdit& edit : edits) {
        edit.shift = shift;
        shift += static_cast<int64_t>(edit.length) - static_cast<int64_t>(edit.end - edit.begin);
    }
}

void record_path_edit(GfaPath& path, uint64_t begin, uint64_t end, uint64_t length) {
    if (begin == end && length == 0) return;
    std::vector<ContigEdit>& edits = path.contig_edits;
    const auto touches = [&](const ContigEdit& edit) {  // overlaps it, or is a deletion inside it or at its ends
        const uint64_t start = edit_path_begin(path, edit);
        return edit.length > 0 ? start < end && start + edit.length > begin : start >= begin && start <= end;
    };
    size_t first = 0;  // the edits it touches: [first, last); those before first end before it
    while (first < edits.size() && (edits[first].length > 0 ? edit_path_begin(path, edits[first]) + edits[first].length <= begin : edit_path_begin(path, edits[first]) < begin)) ++first;
    size_t last = first;
    while (last < edits.size() && touches(edits[last])) ++last;

    const ContigRange range = path_to_contig_range(path, begin, end);
    ContigEdit joined{std::min(range.begin, range.end), std::max(range.begin, range.end), length, 0};
    if (first < last) {
        const uint64_t path_begin = std::min(begin, edit_path_begin(path, edits[first]));
        const uint64_t path_end = std::max(end, edit_path_begin(path, edits[last - 1]) + edits[last - 1].length);
        joined.begin = std::min(joined.begin, edits[first].begin);
        joined.end = std::max(joined.end, edits[last - 1].end);
        joined.length += (begin - path_begin) + (path_end - end);
    }
    edits.erase(edits.begin() + first, edits.begin() + last);
    if (joined.begin < joined.end || joined.length > 0) edits.insert(edits.begin() + first, joined);  // else it undid an insertion exactly
    set_edit_shifts(edits);
}

}  // namespace

std::vector<std::pair<uint32_t, uint32_t>> find_rising_pairs(const std::vector<std::pair<uint32_t, uint32_t>>& pairs) {
    std::vector<uint32_t> tails, previous(pairs.size(), UINT32_MAX);  // tails[k] ends the chain of k + 1 with the lowest end
    for (uint32_t f = 0; f < pairs.size(); ++f) {
        const auto at = std::lower_bound(tails.begin(), tails.end(), pairs[f].second, [&](uint32_t t, uint32_t second) { return pairs[t].second < second; });
        if (at != tails.begin()) previous[f] = *std::prev(at);
        if (at == tails.end()) tails.push_back(f);
        else *at = f;
    }
    std::vector<std::pair<uint32_t, uint32_t>> chain;
    for (uint32_t f = tails.empty() ? UINT32_MAX : tails.back(); f != UINT32_MAX; f = previous[f]) chain.push_back(pairs[f]);
    std::reverse(chain.begin(), chain.end());
    return chain;
}

std::vector<PathEdit> find_path_edits(std::span<const Vertex> old_walk, std::span<const Vertex> new_walk, uint64_t begin_bp, const std::vector<GfaNode>& nodes) {
    // ------------------------------------------------ Vertices both walks have in the same order ------------------------------------------------
    std::unordered_map<Vertex, uint32_t> old_index;  // vertex -> its index on old_walk (a P line visits a node once)
    for (uint32_t i = 0; i < old_walk.size(); ++i) old_index.emplace(old_walk[i], i);
    std::vector<std::pair<uint32_t, uint32_t>> found;  // new and old index of each vertex on both walks
    for (uint32_t j = 0; j < new_walk.size(); ++j) {
        if (const auto it = old_index.find(new_walk[j]); it != old_index.end()) found.emplace_back(j, it->second);
    }
    std::vector<std::pair<uint32_t, uint32_t>> kept = find_rising_pairs(found);  // the vertices that stay (new and old index)
    kept.emplace_back(static_cast<uint32_t>(new_walk.size()), static_cast<uint32_t>(old_walk.size()));  // then a stop at the ends of both walks

    // ------------------------------------------------ Edits between them ------------------------------------------------
    std::vector<PathEdit> edits;
    uint64_t path_bp = begin_bp;
    uint32_t i = 0, j = 0;
    for (auto it = kept.begin(); it != kept.end(); ++it) {
        uint64_t old_length = 0, new_length = 0;
        for (; i < it->second; ++i) old_length += nodes[old_walk[i].node()].length;
        for (; j < it->first; ++j) new_length += nodes[new_walk[j].node()].length;
        if (old_length > 0 || new_length > 0) edits.push_back({path_bp, path_bp + old_length, new_length});
        path_bp += old_length;
        if (i < old_walk.size()) {  // a vertex that stays, not the stop at the ends
            path_bp += nodes[old_walk[i].node()].length;
            ++i;
            ++j;
        }
    }
    return edits;
}

void record_path_edits(GfaPath& path, const std::vector<PathEdit>& bp_edits) {
    for (auto it = bp_edits.rbegin(); it != bp_edits.rend(); ++it) record_path_edit(path, it->begin, it->end, it->length);  // the last first: the earlier ones keep their place
}

void record_path_cut(GfaPath& path, uint64_t front, uint64_t back, uint64_t path_length) {
    if (front == 0 && back == 0) return;
    const uint64_t length = path_to_contig_length(path, path_length);
    const uint64_t last = path_length - back;  // the new end on the path
    const ContigRange kept = path_to_contig_range(path, front, last);
    std::vector<ContigEdit> edits;
    for (ContigEdit edit : path.contig_edits) {
        const uint64_t start = edit_path_begin(path, edit), stop = start + edit.length;
        if (edit.length > 0 ? stop <= front || start >= last : start <= front || start >= last) continue;  // cut off
        edit.length = std::min(stop, last) - std::max(start, front);  // what is left of it
        if (edit.begin < edit.end || edit.length > 0) edits.push_back(edit);
    }
    path.trimmed_bp = kept.begin;
    path.trimmed_end_bp = length - std::max(kept.begin, kept.end);  // an empty path at a deletion: both at its far side
    set_edit_shifts(edits);
    path.contig_edits = std::move(edits);
    for (UtgBlock& block : path.utg_blocks) {
        block.begin = std::max(block.begin, kept.begin);
        block.end = std::min(block.end, kept.end);
    }
    std::erase_if(path.utg_blocks, [](const UtgBlock& block) { return block.begin >= block.end; });  // outside what is kept
}

uint32_t find_utg_number(const GfaPath& path, const ContigRange& range) {
    if (range.edited) return NO_UTG;
    const auto it = std::upper_bound(path.utg_blocks.begin(), path.utg_blocks.end(), range.begin, [](uint64_t bp, const UtgBlock& block) { return bp < block.begin; });
    if (it == path.utg_blocks.begin() || range.end > std::prev(it)->end) return NO_UTG;
    return static_cast<uint32_t>(std::stoul(std::prev(it)->utg.substr(3)));  // hifiasm names unitigs utg<number>l
}

// ------------------------------------------------ P line tags ------------------------------------------------
std::string format_contig_edits(const std::vector<ContigEdit>& edits) {
    std::string text;
    for (const ContigEdit& edit : edits) {
        if (!text.empty()) text += ',';
        text += std::to_string(edit.begin) + '-' + std::to_string(edit.end) + ':' + std::to_string(edit.length);
    }
    return text;
}

std::vector<ContigEdit> parse_contig_edits(std::string_view text) {
    std::vector<ContigEdit> edits;
    for (size_t begin = 0; begin < text.size();) {
        const size_t end = std::min(text.find(',', begin), text.size());
        const std::string item(text.substr(begin, end - begin));
        const size_t dash = item.find('-'), colon = item.find(':');
        edits.push_back({std::stoull(item.substr(0, dash)), std::stoull(item.substr(dash + 1, colon - dash - 1)), std::stoull(item.substr(colon + 1)), 0});
        begin = end + 1;
    }
    set_edit_shifts(edits);
    return edits;
}

std::string format_utg_blocks(const std::vector<UtgBlock>& blocks) {
    std::string text;
    for (const UtgBlock& block : blocks) {
        if (!text.empty()) text += ',';
        text += block.utg + ':' + std::to_string(block.begin) + '-' + std::to_string(block.end);
    }
    return text;
}

std::vector<UtgBlock> parse_utg_blocks(std::string_view text) {
    std::vector<UtgBlock> blocks;
    for (size_t begin = 0; begin < text.size();) {
        const size_t end = std::min(text.find(',', begin), text.size());
        const std::string_view item = text.substr(begin, end - begin);
        const size_t colon = item.rfind(':'), dash = item.find('-', colon);
        blocks.push_back({std::stoull(std::string(item.substr(colon + 1, dash - colon - 1))), std::stoull(std::string(item.substr(dash + 1))), std::string(item.substr(0, colon))});
        begin = end + 1;
    }
    return blocks;
}

// ------------------------------------------------ Unitig blocks ------------------------------------------------
// Unitig blocks of the sample's contigs from its read placements (contig rows first, as alignments_): a unitig holds the contig where they share reads, the longest (LN) where unitigs overlap
std::unordered_map<std::string, std::vector<UtgBlock>> GfaCtgCollapser::build_utg_blocks_(const std::vector<ReadPlacement>& rows, const std::unordered_map<std::string, uint64_t>& utg_lengths, size_t prefix_size) const {
    // ------------------------------------------------ The unitig of each read ------------------------------------------------
    std::unordered_map<std::string_view, uint32_t> utg_of_name, utg_of_read;
    std::vector<std::string_view> utg_names;
    std::vector<uint64_t> utg_bp;  // LN
    utg_of_read.reserve(rows.size() - alignments_.size());
    for (size_t i = alignments_.size(); i < rows.size(); ++i) {
        const ReadPlacement& row = rows[i];
        const auto [found, added] = utg_of_name.emplace(row.node, static_cast<uint32_t>(utg_names.size()));
        if (added) {
            utg_names.push_back(row.node);
            utg_bp.push_back(utg_lengths.at(row.node));
        }
        utg_of_read.emplace(row.read, found->second);
    }

    // ------------------------------------------------ Pieces: the reads a contig shares with a unitig, joined where they overlap ------------------------------------------------
    struct Piece {
        uint32_t contig{0}, utg{0};
        uint64_t begin{0}, end{0};
    };
    std::vector<Piece> pieces;
    pieces.reserve(alignments_.size());
    for (size_t i = 0; i < alignments_.size(); ++i) {
        const auto found = utg_of_read.find(rows[i].read);
        if (found == utg_of_read.end()) continue;
        const uint32_t contig = alignments_[i].unitig_node_id;
        const uint64_t begin = rows[i].node_beg, end = std::min<uint64_t>(begin + rows[i].read_end - rows[i].read_beg, nodes_[contig].length);  // a circular contig's reads run past its end
        if (begin < end) pieces.push_back({contig, found->second, begin, end});
    }
    std::sort(pieces.begin(), pieces.end(), [](const Piece& a, const Piece& b) { return std::tie(a.contig, a.utg, a.begin) < std::tie(b.contig, b.utg, b.begin); });
    size_t joined = 0;
    for (size_t i = 0; i < pieces.size(); ++i) {
        Piece& last = pieces[joined];
        if (i > 0 && pieces[i].contig == last.contig && pieces[i].utg == last.utg && pieces[i].begin <= last.end) last.end = std::max(last.end, pieces[i].end);
        else pieces[joined += i > 0] = pieces[i];
    }
    pieces.resize(pieces.empty() ? 0 : joined + 1);
    std::sort(pieces.begin(), pieces.end(), [](const Piece& a, const Piece& b) { return std::tie(a.contig, a.begin) < std::tie(b.contig, b.begin); });

    // ------------------------------------------------ The longest unitig at each position ------------------------------------------------
    std::unordered_map<std::string, std::vector<UtgBlock>> blocks;
    const auto longer = [&](size_t a, size_t b) {  // heap order: the longest unitig on top, then the smaller name
        const uint32_t ua = pieces[a].utg, ub = pieces[b].utg;
        return utg_bp[ua] != utg_bp[ub] ? utg_bp[ua] < utg_bp[ub] : utg_names[ua] > utg_names[ub];
    };
    for (size_t first = 0, last = 0; first < pieces.size(); first = last) {
        while (last < pieces.size() && pieces[last].contig == pieces[first].contig) ++last;
        std::vector<uint64_t> bounds;
        for (size_t i = first; i < last; ++i) bounds.insert(bounds.end(), {pieces[i].begin, pieces[i].end});
        std::sort(bounds.begin(), bounds.end());
        bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());
        std::priority_queue<size_t, std::vector<size_t>, decltype(longer)> covering(longer);
        std::vector<UtgBlock>& contig_blocks = blocks[nodes_[pieces[first].contig].name];
        size_t next = first;
        for (size_t k = 0; k + 1 < bounds.size(); ++k) {
            while (next < last && pieces[next].begin <= bounds[k]) covering.push(next++);
            while (!covering.empty() && pieces[covering.top()].end <= bounds[k]) covering.pop();
            if (covering.empty()) continue;
            const std::string_view name = utg_names[pieces[covering.top()].utg].substr(prefix_size);  // without the sample prefix
            if (!contig_blocks.empty() && contig_blocks.back().end == bounds[k] && contig_blocks.back().utg == name) contig_blocks.back().end = bounds[k + 1];
            else contig_blocks.push_back({bounds[k], bounds[k + 1], std::string(name)});
        }
    }
    return blocks;
}
