#include "gfa_ctg_collapser.hpp"
#include "gfa_origin.hpp"

#include "ThreadPool.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"

#include <algorithm>
#include <deque>
#include <map>
#include <unordered_set>

namespace {

struct VertexPathHash {
    size_t operator()(const std::vector<Vertex>& path) const noexcept {
        size_t hash = path.size();
        for (Vertex vertex : path) {
            hash ^= static_cast<size_t>(vertex.id()) + 0x9e3779b9u + (hash << 6) + (hash >> 2);
        }
        return hash;
    }
};

uint8_t nucleotide(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

char complement(char c) {
    switch (c) {
        case 'A': return 'T'; case 'a': return 't';
        case 'C': return 'G'; case 'c': return 'g';
        case 'G': return 'C'; case 'g': return 'c';
        case 'T': return 'A'; case 't': return 'a';
        default: return c;
    }
}

void append_oriented(std::string& out, const GfaNode& node, bool reverse) {
    if (!reverse) {
        out += node.sequence;
        return;
    }

    const size_t old_size = out.size();
    out.resize(old_size + node.sequence.size());
    for (size_t i = 0; i < node.sequence.size(); ++i) {
        out[old_size + i] = complement(node.sequence[node.sequence.size() - i - 1]);
    }
}

bool interval_free(const std::map<uint32_t, uint32_t>& intervals, uint32_t begin, uint32_t end) {
    auto next = intervals.lower_bound(begin);
    if (next != intervals.end() && next->first < end) return false;
    return next == intervals.begin() || std::prev(next)->second <= begin;
}

} // namespace

std::vector<uint64_t> build_tandem_repeat_mask(
    const std::string& sequence,
    uint32_t min_len,
    uint32_t max_period,
    uint32_t max_mismatch
) {
    const uint32_t length = static_cast<uint32_t>(sequence.size());
    std::vector<uint64_t> mask((length + 63) >> 6, 0);
    if (min_len == 0 || max_period == 0 || length < min_len) return mask;

    std::vector<std::pair<uint32_t, uint32_t>> intervals;
    const uint32_t max_p = std::min(max_period, length >> 1);

    for (uint32_t period = 1; period <= max_p; ++period) {
        std::vector<std::pair<uint32_t, uint32_t>> period_intervals;
        std::deque<uint32_t> mismatches;
        uint32_t begin = 0;

        for (uint32_t i = 0; i + period < length; ++i) {
            const uint32_t right = i + period;
            const uint8_t left_base = nucleotide(sequence[i]);
            const uint8_t right_base = nucleotide(sequence[right]);

            // Unknown bases split a repeat instead of becoming an artificial motif.
            if (right_base > 3) {
                begin = right + 1;
                mismatches.clear();
                continue;
            }
            if (left_base > 3) {
                begin = std::max(begin, i + 1);
                while (!mismatches.empty() && mismatches.front() < begin) mismatches.pop_front();
                continue;
            }

            if (left_base != right_base) mismatches.push_back(i);
            while (mismatches.size() > max_mismatch) {
                begin = mismatches.front() + 1;
                mismatches.pop_front();
            }

            const uint32_t end = right + 1;
            if (end - begin < min_len) continue;

            if (!period_intervals.empty() && begin <= period_intervals.back().second) {
                period_intervals.back().second = end;
            } else {
                period_intervals.emplace_back(begin, end);
            }
        }

        intervals.insert(intervals.end(), period_intervals.begin(), period_intervals.end());
    }

    if (intervals.empty()) return mask;
    std::sort(intervals.begin(), intervals.end());

    std::vector<std::pair<uint32_t, uint32_t>> merged;
    merged.reserve(intervals.size());
    for (const auto& interval : intervals) {
        if (!merged.empty() && interval.first <= merged.back().second) {
            merged.back().second = std::max(merged.back().second, interval.second);
        } else {
            merged.push_back(interval);
        }
    }

    for (const auto& interval : merged) {
        for (uint32_t pos = interval.first; pos < interval.second; ++pos) {
            mask[pos >> 6] |= uint64_t(1) << (pos & 63);
        }
    }
    return mask;
}

bool range_is_repeat(const std::vector<uint64_t>& mask, uint32_t begin, uint32_t end) {
    if (begin >= end) return false;
    for (uint32_t pos = begin; pos < end; ++pos) {
        if ((mask[pos >> 6] & (uint64_t(1) << (pos & 63))) == 0) return false;
    }
    return true;
}

CtgRepeatNormalizer::CtgRepeatNormalizer(
    GfaCtgCollapser& graph,
    const CollapseOpts& options,
    BubbleOpts bubble_options
)
    : graph_(graph),
      min_repeat_len_(options.repeat_mask_min_len),
      max_repeat_period_(options.repeat_mask_max_period),
      max_repeat_mismatch_(options.repeat_mask_max_mismatch),
      repeat_sample_(options.repeat_sample),
      bubble_options_(std::move(bubble_options))
{}

void CtgRepeatNormalizer::rank_repeat_samples_() {
    struct Sample {
        std::string name;
        std::array<uint32_t, 2> haps{UINT32_MAX, UINT32_MAX};
        std::vector<uint64_t> lengths;
        uint64_t n50{0}, total{0};
    };
    std::vector<Sample> samples;
    std::unordered_map<std::string, size_t> sample_index;
    path_haps_.assign(graph_.paths_.size(), UINT32_MAX);
    for (size_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        const GfaPath& path = graph_.paths_[path_id];
        if (is_component_path(path.name)) continue;
        path_haps_[path_id] = graph_.SN_id_or_add_(path.sample);
        const size_t dot = path.sample.rfind(".hap");
        if (dot == std::string::npos) continue;

        const auto [it, added] = sample_index.emplace(path.sample.substr(0, dot), samples.size());
        if (added) samples.push_back({it->first});
        Sample& sample = samples[it->second];
        sample.haps[path.sample.back() == '2'] = path_haps_[path_id];
        uint64_t length = 0;
        for (Vertex vertex : path.vertices) length += graph_.nodes_[vertex.node()].length;
        sample.lengths.push_back(length);
        sample.total += length;
    }

    mate_haps_.assign(graph_.sample_id_to_name_.size(), UINT32_MAX);
    std::vector<size_t> order;
    for (size_t i = 0; i < samples.size(); ++i) {
        Sample& sample = samples[i];
        sample.n50 = compute_n50(std::move(sample.lengths));
        if (sample.haps[0] == UINT32_MAX || sample.haps[1] == UINT32_MAX) continue;
        mate_haps_[sample.haps[0]] = sample.haps[1];
        mate_haps_[sample.haps[1]] = sample.haps[0];
        order.push_back(i);
    }
    if (repeat_sample_.empty()) {
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return std::tie(samples[a].n50, samples[a].total) > std::tie(samples[b].n50, samples[b].total);
        });
    } else {
        std::vector<size_t> listed;
        for (const std::string& name : repeat_sample_) {
            for (size_t i : order) {
                if (samples[i].name == name) listed.push_back(i);
            }
        }
        order.swap(listed);
    }

    std::string names;
    for (size_t i : order) {
        repeat_haps_.push_back(samples[i].haps);
        names += (names.empty() ? "" : ", ") + samples[i].name;
    }
    log_stream() << "  - Repeat samples" << (repeat_sample_.empty() ? " by contig N50: " : ": ") << names << "\n";
}

std::vector<uint8_t> CtgRepeatNormalizer::annotate_path_(size_t path_id) const {
    std::vector<uint8_t> repeat;
    if (path_id >= graph_.paths_.size()) return repeat;

    const GfaPath& path = graph_.paths_[path_id];
    repeat.assign(path.vertices.size(), 0);
    if (path.vertices.empty()) return repeat;

    uint64_t total_length = 0;
    for (size_t i = 0; i < path.vertices.size(); ++i) {
        const Vertex vertex = path.vertices[i];
        const NodeId sid = vertex.node();
        if (sid >= graph_.nodes_.size()) return repeat;
        const GfaNode& node = graph_.nodes_[sid];
        if (node.deleted || node.sequence.empty() || node.sequence == "*" || node.sequence.size() != node.length) return repeat;
        if (i > 0 && graph_.get_arc_ow(path.vertices[i - 1], vertex) != 0) return repeat;
        total_length += node.length;
    }
    if (total_length > UINT32_MAX) return repeat;

    std::string sequence;
    sequence.reserve(static_cast<size_t>(total_length));
    std::vector<uint32_t> offsets(path.vertices.size() + 1, 0);

    for (size_t i = 0; i < path.vertices.size(); ++i) {
        const Vertex vertex = path.vertices[i];
        append_oriented(sequence, graph_.nodes_[vertex.node()], vertex.is_reverse());
        offsets[i + 1] = static_cast<uint32_t>(sequence.size());
    }

    const std::vector<uint64_t> mask = build_tandem_repeat_mask(
        sequence, min_repeat_len_, max_repeat_period_, max_repeat_mismatch_
    );
    for (size_t i = 0; i < path.vertices.size(); ++i) {
        repeat[i] = range_is_repeat(mask, offsets[i], offsets[i + 1]);
    }
    return repeat;
}

void CtgRepeatNormalizer::annotate_paths_() {
    stage_stream() << "Finding tandem repeats in contigs ...\n";
    annotations_.assign(graph_.paths_.size(), {});

    std::vector<size_t> path_ids;
    path_ids.reserve(graph_.paths_.size());
    uint64_t max_path_length = 0;
    for (size_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        const GfaPath& path = graph_.paths_[path_id];
        if (is_component_path(path.name) || path.vertices.empty()) continue;

        uint64_t length = 0;
        for (Vertex vertex : path.vertices) {
            if (vertex.node() < graph_.nodes_.size()) length += graph_.nodes_[vertex.node()].length;
        }
        max_path_length = std::max(max_path_length, length);
        path_ids.push_back(path_id);
    }
    if (path_ids.empty()) return;

    // Bound temporary sequence and bit-mask memory while processing contigs in parallel.
    constexpr uint64_t memory_budget = 100ULL << 30;  // Max memory budget (100 GB)
    const uint64_t bytes_per_worker = max_path_length + ((max_path_length + 7) >> 3) + 1;
    const size_t threads = static_cast<size_t>(std::max<uint64_t>(
        1, std::min<uint64_t>(bubble_options_.threads, memory_budget / bytes_per_worker)
    ));

    ThreadPool pool(threads);
    ProgressTracker progress(path_ids.size());
    pool.parallel_for(path_ids.size(), [this, &path_ids, &progress](size_t index) {
        const size_t path_id = path_ids[index];
        annotations_[path_id] = annotate_path_(path_id);
        progress.hit();
    });
    pool.stop();
    progress.finish();
}

void CtgRepeatNormalizer::index_bubble_starts_(const std::vector<GfaBubble::Bubble>& bubbles) {
    std::unordered_set<Vertex> wanted;
    wanted.reserve(bubbles.size() * 2 + 1);
    for (const GfaBubble::Bubble& bubble : bubbles) {
        wanted.insert(bubble.get_source());
        wanted.insert(bubble.get_sink().flip());
    }

    starts_.clear();
    starts_.reserve(wanted.size() * 2 + 1);
    path_occurrences_.assign(graph_.nodes_.size(), 0);

    for (uint32_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        const GfaPath& path = graph_.paths_[path_id];
        for (uint32_t pos = 0; pos < path.vertices.size(); ++pos) {
            const NodeId sid = path.vertices[pos].node();
            if (sid >= graph_.nodes_.size() || graph_.nodes_[sid].deleted) continue;
            ++path_occurrences_[sid];

            const Vertex vertex = path.vertices[pos];
            if (wanted.contains(vertex)) starts_[vertex].push_back({path_id, pos});
        }
    }
}

// Flags the bubbles whose contig walks share a tandem repeat with another bubble: they keep the contigs' own walks
std::vector<uint8_t> CtgRepeatNormalizer::find_repeat_sharing_bubbles_(const std::vector<GfaBubble::Bubble>& bubbles) const {
    std::vector<std::vector<uint32_t>> repeat_start(graph_.paths_.size());  // per path vertex: the first vertex of its repeat (a run of repeat vertices)
    for (size_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        const std::vector<uint8_t>& repeat = annotations_[path_id];
        repeat_start[path_id].resize(repeat.size());
        for (uint32_t i = 0; i < repeat.size(); ++i) {
            repeat_start[path_id][i] = !repeat[i] ? UINT32_MAX : i > 0 && repeat[i - 1] ? repeat_start[path_id][i - 1] : i;
        }
    }

    std::vector<std::vector<uint64_t>> repeats(bubbles.size());
    std::unordered_map<uint64_t, uint32_t> bubbles_in;
    for (size_t i = 0; i < bubbles.size(); ++i) {
        const GfaBubble::Bubble& bubble = bubbles[i];
        size_t steps = 0;
        for (const std::vector<Vertex>& branch : bubble.get_paths()) steps = std::max(steps, branch.size());
        for (const auto& [start, end] : {std::pair{bubble.get_source(), bubble.get_sink()}, std::pair{bubble.get_sink().flip(), bubble.get_source().flip()}}) {
            const auto it = starts_.find(start);
            if (it == starts_.end()) continue;
            for (const Occurrence& occurrence : it->second) {
                const std::vector<Vertex>& walk = graph_.paths_[occurrence.path].vertices;
                const std::vector<uint32_t>& first = repeat_start[occurrence.path];
                if (first.empty()) continue;
                const uint64_t path_key = static_cast<uint64_t>(occurrence.path) << 32;

                std::vector<uint64_t> keys;
                for (size_t pos = occurrence.pos + 1; pos < std::min(walk.size(), occurrence.pos + steps); ++pos) {
                    if (walk[pos] == end) {
                        if (pos == occurrence.pos + 1 && first[pos] != UINT32_MAX && first[pos - 1] == first[pos]) keys.push_back(path_key | first[pos]);
                        repeats[i].insert(repeats[i].end(), keys.begin(), keys.end());
                        break;
                    }
                    if (first[pos] != UINT32_MAX) keys.push_back(path_key | first[pos]);
                }
            }
        }
        std::sort(repeats[i].begin(), repeats[i].end());
        repeats[i].erase(std::unique(repeats[i].begin(), repeats[i].end()), repeats[i].end());
        for (uint64_t key : repeats[i]) ++bubbles_in[key];
    }

    std::vector<uint8_t> shared(bubbles.size(), 0);
    for (size_t i = 0; i < bubbles.size(); ++i) {
        shared[i] = std::any_of(repeats[i].begin(), repeats[i].end(), [&](uint64_t key) { return bubbles_in[key] > 1; });
    }
    return shared;
}

uint8_t CtgRepeatNormalizer::find_phase_(uint32_t path_id, uint32_t begin, uint32_t end, const std::array<uint32_t, 2>& template_haps) const {
    const std::vector<Vertex>& vertices = graph_.paths_[path_id].vertices;
    const std::vector<uint8_t>& repeat = annotations_[path_id];
    uint8_t side[2] = {0, 0};
    for (int s = 0; s < 2; ++s) {
        for (int64_t pos = s ? int64_t(end) + 1 : int64_t(begin) - 1; pos >= 0 && pos < int64_t(vertices.size()); pos += s ? 1 : -1) {
            if (repeat[pos]) continue;
            const std::vector<uint32_t>& ids = graph_.nodes_[vertices[pos].node()].sample_ids;
            const bool in1 = std::binary_search(ids.begin(), ids.end(), template_haps[0]);
            const bool in2 = std::binary_search(ids.begin(), ids.end(), template_haps[1]);
            if (in1 && in2) continue;
            side[s] = in1 ? 1 : in2 ? 2 : 0;
            break;
        }
    }
    const uint8_t phase = side[0] | side[1];
    return phase == 3 ? 0 : phase;
}

bool CtgRepeatNormalizer::build_candidate_(
    const GfaBubble::Bubble& bubble,
    Candidate& candidate
) const {
    struct Slice {
        uint32_t path{0};
        uint32_t begin{0}, end{0};
        uint32_t branch{0}, new_branch{0};
        bool reverse{false};
    };

    const Vertex source = bubble.get_source();
    const Vertex sink = bubble.get_sink();
    if (source == Vertex::none() || sink == Vertex::none()) return false;

    // ------ Branches ------
    std::vector<std::vector<Vertex>> branches;
    std::unordered_map<std::vector<Vertex>, uint32_t, VertexPathHash> branch_index;
    std::unordered_set<Vertex> allowed_vertices;
    std::unordered_set<uint64_t> represented_edges;

    for (const std::vector<Vertex>& path : bubble.get_paths()) {
        if (path.size() < 3 || path.front() != source || path.back() != sink) return false;
        if (branch_index.contains(path)) continue;
        for (size_t i = 1; i + 1 < path.size(); ++i) {
            if (graph_.nodes_[path[i].node()].deleted) return false;
        }

        branch_index.emplace(path, static_cast<uint32_t>(branches.size()));
        for (Vertex vertex : path) allowed_vertices.insert(vertex);
        for (size_t i = 1; i < path.size(); ++i) {
            represented_edges.insert(arc_key(path[i - 1], path[i]));
        }
        branches.push_back(path);
    }
    if (branches.size() < 2) return false;

    // Every local graph edge must be represented by an enumerated bubble path.
    for (Vertex vertex : allowed_vertices) {
        if (vertex != sink) {
            for (const GfaArc& arc : graph_.out_arcs(vertex)) {
                const uint64_t edge = arc_key(vertex, arc.target);
                if (!represented_edges.contains(edge)) return false;
            }
        }
        if (vertex != source) {
            for (const GfaArc* arc : graph_.in_arcs(vertex)) {
                const uint64_t edge = arc_key(arc->source, vertex);
                if (!represented_edges.contains(edge)) return false;
            }
        }
    }

    // ------ Slices ------
    std::vector<Slice> slices;
    std::vector<uint8_t> walked(branches.size(), 0);
    for (const bool reverse : {false, true}) {
        const Vertex start = reverse ? sink.flip() : source;
        const Vertex target = reverse ? source.flip() : sink;
        const auto found = starts_.find(start);
        if (found == starts_.end()) continue;

        for (const Occurrence& occurrence : found->second) {
            const std::vector<Vertex>& vertices = graph_.paths_[occurrence.path].vertices;
            std::vector<Vertex> walk{start};
            uint32_t end = occurrence.pos;
            for (uint32_t pos = occurrence.pos + 1; pos < vertices.size(); ++pos) {
                const Vertex vertex = vertices[pos];
                if (vertex == target) {
                    walk.push_back(vertex);
                    end = pos;
                    break;
                }
                if (!allowed_vertices.contains(reverse ? vertex.flip() : vertex)) break;
                walk.push_back(vertex);
            }
            if (end == occurrence.pos) continue;

            if (reverse) reverse_walk(walk);
            const auto branch_found = branch_index.find(walk);
            if (branch_found == branch_index.end()) return false;
            const auto overlap = std::find_if(slices.begin(), slices.end(), [&](const Slice& slice) {
                return slice.path == occurrence.path && slice.begin < end && occurrence.pos < slice.end;
            });
            if (overlap != slices.end() && (overlap->begin != occurrence.pos || overlap->end != end)) return false;
            if (overlap != slices.end()) continue;

            const uint32_t branch = branch_found->second;
            slices.push_back({occurrence.path, occurrence.pos, end, branch, branch, reverse});
            if (path_haps_[occurrence.path] == UINT32_MAX) continue;

            walked[branch] = 1;
            const std::vector<uint8_t>& repeat = annotations_[occurrence.path];
            if (std::count(repeat.begin() + occurrence.pos + 1, repeat.begin() + end, 0)) return false;
        }
    }
    if (std::count(walked.begin(), walked.end(), 0)) return false;

    // ------ Template ------
    std::array<uint32_t, 2> template_haps{UINT32_MAX, UINT32_MAX};
    std::array<uint32_t, 2> template_branches{0, 0};
    for (const std::array<uint32_t, 2>& haps : repeat_haps_) {
        uint32_t count[2] = {0, 0};
        for (const Slice& slice : slices) {
            for (int h = 0; h < 2; ++h) {
                if (path_haps_[slice.path] != haps[h]) continue;
                ++count[h];
                template_branches[h] = slice.branch;
            }
        }
        if (count[0] == 1 && count[1] == 1) {
            template_haps = haps;
            break;
        }
    }
    if (template_haps[0] == UINT32_MAX) return false;

    // ------ New branches ------
    if (template_branches[0] == template_branches[1]) {
        for (Slice& slice : slices) {
            if (path_haps_[slice.path] != UINT32_MAX) slice.new_branch = template_branches[0];
        }
    } else {
        std::unordered_map<uint32_t, std::vector<uint32_t>> hap_slices;
        std::vector<uint8_t> phases(slices.size(), 0);
        for (uint32_t i = 0; i < slices.size(); ++i) {
            const uint32_t hap = path_haps_[slices[i].path];
            if (hap == UINT32_MAX || hap == template_haps[0] || hap == template_haps[1]) continue;
            hap_slices[hap].push_back(i);
            phases[i] = find_phase_(slices[i].path, slices[i].begin, slices[i].end, template_haps);
        }
        const auto support = [&](uint32_t i, int h) {
            return (slices[i].branch == template_branches[h]) + (phases[i] == h + 1);
        };

        for (const auto& [hap, ids] : hap_slices) {
            const uint32_t mate = mate_haps_[hap];
            const auto mate_slices = mate == UINT32_MAX ? hap_slices.end() : hap_slices.find(mate);
            if (ids.size() == 1 && mate_slices != hap_slices.end() && mate_slices->second.size() == 1) {
                if (hap > mate) continue;
                const uint32_t i = ids[0], j = mate_slices->second[0];
                const int straight = support(i, 0) + support(j, 1), swapped = support(i, 1) + support(j, 0);
                if (straight == swapped) continue;
                slices[i].new_branch = template_branches[swapped > straight];
                slices[j].new_branch = template_branches[straight > swapped];
                continue;
            }
            for (uint32_t i : ids) {
                const int s1 = support(i, 0), s2 = support(i, 1);
                if (s1 != s2) slices[i].new_branch = template_branches[s2 > s1];
            }
        }
    }

    std::vector<uint8_t> kept(branches.size(), 0);
    for (const Slice& slice : slices) {
        if (path_haps_[slice.path] != UINT32_MAX) kept[slice.new_branch] = 1;
    }
    for (Slice& slice : slices) {
        if (path_haps_[slice.path] == UINT32_MAX && !kept[slice.branch]) slice.new_branch = template_branches[0];
    }

    // ------ Edits ------
    std::unordered_set<NodeId> kept_nodes{source.node(), sink.node()};
    for (uint32_t b = 0; b < branches.size(); ++b) {
        if (!kept[b]) continue;
        for (size_t i = 1; i + 1 < branches[b].size(); ++i) kept_nodes.insert(branches[b][i].node());
    }
    std::unordered_set<NodeId> removed_nodes;
    for (uint32_t b = 0; b < branches.size(); ++b) {
        if (kept[b]) continue;
        for (size_t i = 1; i + 1 < branches[b].size(); ++i) {
            if (!kept_nodes.contains(branches[b][i].node())) removed_nodes.insert(branches[b][i].node());
        }
        for (size_t i = 1; i < branches[b].size(); ++i) {
            candidate.alternative_edges.push_back(link_key(branches[b][i - 1], branches[b][i]));
        }
    }

    std::unordered_map<NodeId, uint32_t> covered_occurrences;
    for (const Slice& slice : slices) {
        if (slice.new_branch == slice.branch) continue;
        std::vector<Vertex> replacement(branches[slice.new_branch].begin() + 1, branches[slice.new_branch].end() - 1);
        if (slice.reverse) reverse_walk(replacement);
        candidate.edits.push_back({slice.path, slice.begin + 1, slice.end, std::move(replacement)});
        const std::vector<Vertex>& vertices = graph_.paths_[slice.path].vertices;
        for (uint32_t pos = slice.begin + 1; pos < slice.end; ++pos) ++covered_occurrences[vertices[pos].node()];
    }
    if (candidate.edits.empty()) return false;

    for (NodeId sid : removed_nodes) {
        if (covered_occurrences[sid] != path_occurrences_[sid]) return false;
    }

    candidate.removed_nodes.assign(removed_nodes.begin(), removed_nodes.end());
    candidate.kept_nodes.assign(kept_nodes.begin(), kept_nodes.end());
    std::sort(candidate.alternative_edges.begin(), candidate.alternative_edges.end());
    candidate.alternative_edges.erase(
        std::unique(candidate.alternative_edges.begin(), candidate.alternative_edges.end()),
        candidate.alternative_edges.end()
    );
    std::sort(candidate.removed_nodes.begin(), candidate.removed_nodes.end());
    std::sort(candidate.kept_nodes.begin(), candidate.kept_nodes.end());
    return true;
}

void CtgRepeatNormalizer::apply_candidates_(std::vector<Candidate> candidates) {
    stage_stream() << "Replacing the contig stretches in the selected bubbles ...\n";
    std::vector<std::map<uint32_t, uint32_t>> used_intervals(graph_.paths_.size());
    std::unordered_set<NodeId> removed_nodes;
    std::unordered_set<NodeId> kept_nodes;
    std::vector<Candidate> accepted;
    accepted.reserve(candidates.size());
    size_t replaced = 0;

    for (Candidate& candidate : candidates) {
        bool conflict = false;
        for (const Edit& edit : candidate.edits) {
            if (!interval_free(used_intervals[edit.path], edit.begin, edit.end)) {
                conflict = true;
                break;
            }
        }
        if (!conflict) {
            for (NodeId sid : candidate.removed_nodes) {
                if (removed_nodes.contains(sid) || kept_nodes.contains(sid)) {
                    conflict = true;
                    break;
                }
            }
        }
        if (!conflict) {
            for (NodeId sid : candidate.kept_nodes) {
                if (removed_nodes.contains(sid)) {
                    conflict = true;
                    break;
                }
            }
        }
        if (conflict) continue;

        for (const Edit& edit : candidate.edits) {
            used_intervals[edit.path].emplace(edit.begin, edit.end);
            replaced += path_haps_[edit.path] != UINT32_MAX;
        }
        removed_nodes.insert(candidate.removed_nodes.begin(), candidate.removed_nodes.end());
        kept_nodes.insert(candidate.kept_nodes.begin(), candidate.kept_nodes.end());
        accepted.push_back(std::move(candidate));
    }
    log_stream() << "  - Contig stretches replaced: " << replaced << " in " << accepted.size() << " bubbles\n";
    if (accepted.empty()) return;

    std::vector<std::vector<Edit>> path_edits(graph_.paths_.size());
    std::unordered_set<uint64_t> alternative_edges;
    for (Candidate& candidate : accepted) {
        alternative_edges.insert(candidate.alternative_edges.begin(), candidate.alternative_edges.end());
        for (Edit& edit : candidate.edits) path_edits[edit.path].push_back(std::move(edit));
    }

    std::vector<uint8_t> touched(graph_.nodes_.size(), 0);
    for (size_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        std::vector<Edit>& edits = path_edits[path_id];
        if (edits.empty()) continue;
        std::sort(edits.begin(), edits.end(), [](const Edit& a, const Edit& b) { return a.begin < b.begin; });

        GfaPath& path = graph_.paths_[path_id];
        const uint32_t hap = path_haps_[path_id];
        size_t final_size = path.vertices.size();
        for (const Edit& edit : edits) {
            final_size -= edit.end - edit.begin;
            final_size += edit.replacement.size();
        }

        std::vector<Vertex> rewritten;
        rewritten.reserve(final_size);
        std::vector<PathEdit> bp_edits;  // the edits in bp, for the P line's contig edits
        const auto bp_of = [&](auto first, auto last) {
            uint64_t bp = 0;
            for (auto it = first; it != last; ++it) bp += graph_.nodes_[it->node()].length;
            return bp;
        };
        uint32_t cursor = 0;
        uint64_t walked_bp = 0;
        for (const Edit& edit : edits) {
            walked_bp += bp_of(path.vertices.begin() + cursor, path.vertices.begin() + edit.begin);
            for (const PathEdit& bp_edit : find_path_edits(std::span(path.vertices).subspan(edit.begin, edit.end - edit.begin), edit.replacement, walked_bp, graph_.nodes_)) bp_edits.push_back(bp_edit);
            walked_bp += bp_of(path.vertices.begin() + edit.begin, path.vertices.begin() + edit.end);
            if (hap != UINT32_MAX) {
                for (uint32_t pos = edit.begin; pos < edit.end; ++pos) {
                    std::vector<uint32_t>& ids = graph_.nodes_[path.vertices[pos].node()].sample_ids;
                    const auto it = std::lower_bound(ids.begin(), ids.end(), hap);
                    if (it != ids.end() && *it == hap) ids.erase(it);
                    touched[path.vertices[pos].node()] = 1;
                }
                for (Vertex vertex : edit.replacement) touched[vertex.node()] = 1;
            }
            rewritten.insert(rewritten.end(), path.vertices.begin() + cursor, path.vertices.begin() + edit.begin);
            rewritten.insert(rewritten.end(), edit.replacement.begin(), edit.replacement.end());
            cursor = edit.end;
        }
        rewritten.insert(rewritten.end(), path.vertices.begin() + cursor, path.vertices.end());
        path.vertices.swap(rewritten);
        if (hap != UINT32_MAX) record_path_edits(path, bp_edits);
    }

    for (size_t path_id = 0; path_id < graph_.paths_.size(); ++path_id) {
        const std::vector<Vertex>& vertices = graph_.paths_[path_id].vertices;
        const uint32_t hap = path_haps_[path_id];
        for (size_t i = 0; i < vertices.size(); ++i) {
            if (i > 0) alternative_edges.erase(link_key(vertices[i - 1], vertices[i]));
            if (hap != UINT32_MAX && touched[vertices[i].node()]) graph_.merge_sample_ids_into(graph_.nodes_[vertices[i].node()].sample_ids, {hap});
        }
    }

    for (GfaArc& arc : graph_.arcs_) {
        if (!arc.deleted && alternative_edges.contains(link_key(arc.source, arc.target))) arc.deleted = true;
    }
    for (NodeId sid : removed_nodes) graph_.delete_node_(sid);

    graph_.rebuild_after_edits_();
    graph_.merge_linear_chains();
    graph_.rebuild_component_paths();
}

void CtgRepeatNormalizer::run() {
    rank_repeat_samples_();
    graph_.build_component_index(false);
    graph_.build_topo_index(false);
    bubble_options_.keep_nested = false;
    bubble_options_.skip_complement = false;
    bubble_options_.threads = std::max<uint32_t>(1, bubble_options_.threads);

    GfaBubble::GfaBubbleFinder finder(graph_, bubble_options_);
    finder.find_bubbles();
    const std::vector<GfaBubble::Bubble>& bubbles = finder.get_bubbles();

    annotate_paths_();
    index_bubble_starts_(bubbles);

    stage_stream() << "Selecting bubbles fully covered by tandem repeats ...\n";
    const std::vector<uint8_t> shared = find_repeat_sharing_bubbles_(bubbles);
    std::vector<Candidate> candidates;
    ProgressTracker progress(bubbles.size());
    for (size_t i = 0; i < bubbles.size(); ++i) {
        Candidate candidate;
        if (!shared[i] && build_candidate_(bubbles[i], candidate)) candidates.push_back(std::move(candidate));
        progress.hit();
    }
    progress.finish();
    apply_candidates_(std::move(candidates));
}

void GfaCtgCollapser::normalize_repeat_paths(
    const CollapseOpts& options,
    BubbleOpts bubble_options
) {
    stage_stream() << "Giving the contigs in bubbles inside tandem repeats the alleles of a repeat sample (--repeat_sample) ...\n";
    CtgRepeatNormalizer(*this, options, std::move(bubble_options)).run();
}
