#include "gfa_gapfill.hpp"
#include "gfa_bubble.hpp"
#include "gfa_gapfill_logger.hpp"
#include "gfa_walker.hpp"

#include "../include/ThreadPool.hpp"
#include "OptionParser_helper.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"
#include "save.hpp"
#include "sexchr_kmers.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

extern "C" {
#include "minimap.h"
}

namespace {

// Detect cycles while selecting globally compatible gap-fill connections.
class DisjointSet {
public:
    explicit DisjointSet(size_t n) : parent_(n), rank_(n, 0) {
        std::iota(parent_.begin(), parent_.end(), 0);
    }

    uint32_t find(uint32_t x) {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }

    bool join(uint32_t a, uint32_t b) {
        a = find(a);
        b = find(b);
        if (a == b) return false;
        if (rank_[a] < rank_[b]) std::swap(a, b);
        parent_[b] = a;
        if (rank_[a] == rank_[b]) ++rank_[a];
        return true;
    }

private:
    std::vector<uint32_t> parent_;
    std::vector<uint8_t> rank_;
};

// Format paired left/right metrics in the final TSV report.
std::string metric_pair(double left, double right) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(2);
    if (left < 0.0) out << '.';
    else out << left;
    out << '/';
    if (right < 0.0) out << '.';
    else out << right;
    return out.str();
}

// Normalize sample and contig names used in output files and GFA segments.
std::string safe_name(std::string name) {
    for (char& c : name) {
        const bool valid = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '.' || c == '_' || c == '-';
        if (!valid) c = '_';
    }
    return name.empty() ? "sample" : name;
}

std::string output_contig_name(const std::string& name, const std::string& sample) {
    const std::string prefix = sample + '.';
    return name.compare(0, prefix.size(), prefix) == 0 ? name.substr(prefix.size()) : name;
}

// Shared nodes of a contig pair
struct PlotRelation {
    uint32_t a{0}, b{0};   // contig indexes
    uint64_t shared_bp{0}; // total shared base pairs
    std::vector<std::pair<uint64_t, uint64_t>> anchors;  // shared graph-node offsets on contig a and b
};

int64_t layout_median(std::vector<int64_t>& values) {
    if (values.empty()) return 0;
    const size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + mid, values.end());
    return values[mid];
}

uint64_t layout_deviation(const std::vector<int64_t>& values, int64_t center) {
    uint64_t sum = 0;
    for (int64_t value : values) sum += static_cast<uint64_t>(std::llabs(value - center));
    return sum;
}

struct SequenceHit {
    int32_t target{0};
    uint32_t beg{0}, end{0};
    int32_t matches{0}, block{0};
    uint8_t mapq{0};
    bool primary{false};
};

// The hits of a sequence on an index
std::vector<SequenceHit> map_sequence(const mm_idx_t* index, const mm_mapopt_t& map_options, const std::string& sequence, const char* name) {
    std::vector<SequenceHit> result;
    mm_tbuf_t* buffer = mm_tbuf_init();
    int count = 0;
    mm_reg1_t* hits = mm_map(index, static_cast<int>(sequence.size()), sequence.c_str(), &count, buffer, &map_options, name);
    for (int i = 0; i < count; ++i) {
        const mm_reg1_t& hit = hits[i];
        result.push_back({hit.rid, static_cast<uint32_t>(hit.qs), static_cast<uint32_t>(hit.qe), hit.mlen, hit.blen, static_cast<uint8_t>(hit.mapq), hit.parent == hit.id});
        std::free(hit.p);
    }
    std::free(hits);
    mm_tbuf_destroy(buffer);
    return result;
}

// The bases a set of intervals covers
uint64_t interval_union_length(std::vector<std::pair<uint32_t, uint32_t>> spans) {
    std::sort(spans.begin(), spans.end());
    uint64_t total = 0;
    uint32_t end = 0;
    for (const auto& [beg, stop] : spans) {
        if (stop > end) total += stop - std::max(beg, end);
        end = std::max(end, stop);
    }
    return total;
}

}  // namespace

std::string numbered_contig_name(uint8_t hap, const char* kind, size_t number) {
    std::ostringstream name;
    name << 'h' << static_cast<uint32_t>(hap) << kind << std::setw(6) << std::setfill('0') << number << 'l';
    return name.str();
}

std::string format_decimal(double value, int digits) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(digits) << value;
    return out.str();
}


// Configure and run the complete gap-fill pipeline.
GfaGapfill::GfaGapfill(GapfillOpts options) : params_(std::move(options)) {
    // Gapfill uses node boundaries from a deoverlapped graph.
    set_forbid_overlap(true);
    full_phase_.insert(params_.full_phase.begin(), params_.full_phase.end());
    part_phase_.insert(params_.part_phase.begin(), params_.part_phase.end());
    mm2_.k = params_.alignment_options.chain.k;
    mm2_.w = params_.alignment_options.chain.w;
    mm2_.best_n = params_.alignment_options.anchor.max_kept;
    mm2_.zdrop = params_.alignment_options.extend.dyn_zdrop;
    mm2_.min_freq = params_.alignment_options.chain.mid_occ_frac;
    mm2_.max_occ = params_.alignment_options.chain.max_mid_occ;
    mm2_.preset = params_.mm2_preset;
    mm2_.min_match = params_.min_match;
    mm2_.min_ali_ratio = params_.min_ali_ratio;
    mm2_.min_mapq = params_.min_mapq;
    params_.threads = std::max<uint32_t>(1, params_.threads);
}


// ================================================= Clear state =================================================
void GfaGapfill::clear_state_() {
    fragments_.clear();
    backbone_bp_.clear();
    source_ids_.clear();
    source_scope_.clear();
    source_transitions_.clear();
    sample_chains_.clear();
    scaffold_joins_.clear();
    records_.clear();
    relocations_.clear();
    relocations_.reserve(misassemblies_.size());
    for (const MisassemblyContig& ms : misassemblies_) {
        RelocationRecord record;
        record.sample = ms.sample;
        record.hap = ms.hap;
        record.source = ms.source;
        record.side = ms.side;
        record.source_component = ms.source_component;
        record.status = relocated_misassemblies_.count(ms.name) ? "relocated" : "unmapped";
        record.relocated_contig = ms.name;
        relocations_.push_back(std::move(record));
    }
}

size_t GfaGapfill::gapfill(const std::vector<GfaBubble::Bubble>& bubbles) {
    log_stream() << "Filling the gaps between sample contigs ...\n\n";
    clear_state_();
    index_bubble_nodes_(bubbles);
    build_fragments_();
    find_male_samples_();
    build_graph_order_();
    index_source_transitions_();
    assign_trio_parents_();
    std::vector<Candidate> candidates = build_candidates_();

    std::vector<Candidate> selected = select_and_walk_(candidates);

    move_part_phase_contigs_(selected);
    mark_used_relocations_(selected);
    build_sample_chains_(selected);
    mark_redundant_fragments_(selected);

    write_html_(candidates);

    return selected.size();
}

std::vector<GfaGapfill::MisassemblyContig> GfaGapfill::prepare_misassemblies() {
    clear_state_();
    bubble_nodes_.assign(node_count(), 0);
    build_fragments_();
    find_male_samples_();
    if (params_.haploid_overlap > 0.0 || params_.misplaced_overlap > 0.0 || !male_samples_.empty()) {  // misplaced contigs move first, so the ends cut off them are named after their new haplotype
        build_graph_order_();
        move_misplaced_contigs_();
        clear_state_();
        build_fragments_();
    }

    // ------------------------------------------------ Validate sample names ------------------------------------------------
    if (!params_.trio.empty() || !part_phase_.empty() || params_.vcf_sample != "primary") {
        std::set<std::string> samples;
        for (const Fragment& fragment : fragments_) {
            if (!is_coassembly_sample(fragment.sample)) samples.insert(fragment.sample);
        }
        std::vector<std::string> vcf_samples;
        if (params_.vcf_sample != "primary") vcf_samples.push_back(params_.vcf_sample);
        for (const auto& [option, listed] : {std::pair{"--trio", &params_.trio}, std::pair{"--full_phase", &params_.full_phase}, std::pair{"--vcf_sample", &vcf_samples}}) {
            for (const std::string& sample : *listed) {
                if (samples.count(sample)) continue;
                std::string names;
                for (const std::string& name : samples) names += " " + name;
                error_stream() << option << " sample " << sample << " has no contigs in the graph (samples:" << names << "): check the name, or run on the whole collapse graph instead of a split component\n";
                std::exit(1);
            }
        }
        const bool all_part_phase = params_.part_phase == std::vector<std::string>{"all"};
        if (all_part_phase && samples.count("all")) {
            error_stream() << "--part_phase all: the graph has a sample named all; list the --part_phase samples instead\n";
            std::exit(1);
        }
        for (const std::string& sample : params_.part_phase) {
            if (!all_part_phase && !samples.count(sample)) warning_stream() << "  ! --part_phase sample " << sample << " has no contigs in the graph\n";
        }
    }
    if (!params_.trio.empty()) return {};
    log_stream() << "Finding misassemblies at contig ends before gap filling ...\n\n";
    return GfaGapfillMisassembly(*this).run();
}

void GfaGapfill::set_misassemblies(
    const std::vector<MisassemblyContig>& records,
    const std::unordered_set<std::string>& relocated
) {
    misassemblies_ = records;
    relocated_misassemblies_ = relocated;
    misassembly_index_.clear();
    misassembly_index_.reserve(records.size());
    for (uint32_t i = 0; i < records.size(); ++i) {
        misassembly_index_.emplace(records[i].name, i);
    }
}


// ================================================= Contig preparation and graph layout =================================================
void GfaGapfill::index_bubble_nodes_(const std::vector<GfaBubble::Bubble>& bubbles) {
    log_stream() << "Finding the bubble nodes used for phasing (--phase_len) ...\n";
    bubble_nodes_.assign(node_count(), 0);

    std::vector<uint8_t> boundary(node_count(), 0);
    for (const GfaBubble::Bubble& bubble : bubbles) {
        const NodeId source = bubble.get_source().node();
        const NodeId sink = bubble.get_sink().node();
        if (source < boundary.size()) boundary[source] = 1;
        if (sink < boundary.size()) boundary[sink] = 1;
    }

    std::vector<uint32_t> path_count(node_count(), 0);
    std::vector<uint32_t> last_path(node_count(), 0);
    std::vector<NodeId> touched;
    uint32_t path_id = 1;

    for (const GfaBubble::Bubble& bubble : bubbles) {
        const auto& paths = bubble.get_paths();
        if (paths.size() < 2) continue;
        const NodeId source = bubble.get_source().node();
        const NodeId sink = bubble.get_sink().node();
        bool eligible = true;
        touched.clear();
        for (const std::vector<Vertex>& path : paths) {
            uint64_t path_bp = 0;
            for (Vertex vertex : path) {
                const NodeId segment = vertex.node();
                if (segment >= bubble_nodes_.size() || segment == source || segment == sink || last_path[segment] == path_id) continue;
                last_path[segment] = path_id;
                path_bp += nodes_[segment].length;
                if (!boundary[segment] && path_count[segment]++ == 0) {
                    touched.push_back(segment);
                }
            }
            if (path_bp > params_.phase_len) eligible = false;
            ++path_id;
        }
        for (NodeId segment : touched) {
            if (eligible && path_count[segment] < paths.size()) {
                bubble_nodes_[segment] = 1;
            }
            path_count[segment] = 0;
        }
    }

    uint64_t bubble_bp = 0;
    size_t bubble_node_count = 0;
    for (uint32_t segment = 0; segment < bubble_nodes_.size(); ++segment) {
        if (!bubble_nodes_[segment]) continue;
        ++bubble_node_count;
        bubble_bp += nodes_[segment].length;
    }
    log_stream() << "  - Bubble nodes used for phasing: " << bubble_node_count << " (" << bubble_bp << " bp)\n\n";
}

void GfaGapfill::build_fragments_() {
    log_stream() << "Indexing sample contigs (P lines) ...\n";
    fragments_.reserve(paths_.size());

    // ------------------------------------------------ Index haplotype SN labels ------------------------------------------------
    {
        const std::vector<std::string>& source_names = sample_names();
        for (uint32_t id = 0; id < source_names.size(); ++id) {
            const std::string& name = source_names[id];
            source_ids_.emplace(name, id);
            if ((name.find(".hap1") != std::string::npos || name.find(".hap2") != std::string::npos) && !is_coassembly_name(name)) {
                source_scope_.insert(id);  // a co-assembly is a source only of the walks it bridges
            }
        }
    }

    // ------------------------------------------------ Read path names ------------------------------------------------
    for (size_t path_id = 0; path_id < paths_.size(); ++path_id) {
        GfaPath& path = paths_[path_id];
        Fragment fragment;
        if (!parse_path_name_(path.name, fragment.sample, fragment.hap)) {
            GfaGapfillDebugger::path(path.name, "drop:unrecognized-sample");
            continue;
        }

        // P names are authoritative local haplotype labels. Register them even
        // when the input S lines do not carry matching SN tags.
        const std::string source_name = fragment.sample + ".hap" + std::to_string(fragment.hap);
        if (!source_ids_.count(source_name)) {
            const uint32_t source_id = static_cast<uint32_t>(sample_id_to_name_.size());
            source_ids_.emplace(source_name, source_id);
            if (!is_coassembly_sample(fragment.sample)) source_scope_.insert(source_id);
            sample_name_to_id_.emplace(source_name, source_id);
            sample_id_to_name_.push_back(source_name);
        }
        // ------------------------------------------------ Check paths ------------------------------------------------
        if (path.vertices.empty()) {
            GfaGapfillDebugger::path(path.name, "drop:empty");
            continue;
        }

        // ------------------------------------------------ Validate path nodes ------------------------------------------------
        fragment.path_id = path_id;
        std::unordered_set<NodeId> seen;
        fragment.vertices.reserve(path.vertices.size());
        bool valid = true;
        for (Vertex vertex : path.vertices) {
            const NodeId sid = vertex.node();
            if (sid >= nodes_.size() || nodes_[sid].deleted) {
                GfaGapfillDebugger::path(path.name, "drop:invalid-segment");
                valid = false;
                break;
            }
            if (!seen.insert(sid).second) {
                GfaGapfillDebugger::path(path.name, "drop:repeated-segment node=" + nodes_[sid].name);
                valid = false;
                break;
            }

            const uint32_t component = node_components()[sid];
            if (fragment.component == UINT32_MAX) fragment.component = component;
            else if (fragment.component != component) {
                GfaGapfillDebugger::path(path.name, "drop:multiple-components");
                valid = false;
                break;
            }
            fragment.vertices.push_back(vertex);
            fragment.length += nodes_[sid].length;
        }
        if (!valid) continue;

        // ------------------------------------------------ Choose path orientation ------------------------------------------------
        uint32_t forward_drops = 0;
        for (size_t i = 1; i < fragment.vertices.size(); ++i) {
            if (vertex_topo_rank(fragment.vertices[i - 1]) > vertex_topo_rank(fragment.vertices[i])) ++forward_drops;
        }
        std::vector<Vertex> reverse = fragment.vertices;
        reverse_walk(reverse);
        uint32_t reverse_drops = 0;
        for (size_t i = 1; i < reverse.size(); ++i) {
            if (vertex_topo_rank(reverse[i - 1]) > vertex_topo_rank(reverse[i])) ++reverse_drops;
        }

        const uint32_t forward_start = vertex_topo_rank(fragment.vertices.front());
        const uint32_t reverse_start = vertex_topo_rank(reverse.front());
        if (reverse_drops < forward_drops || (reverse_drops == forward_drops && reverse_start < forward_start)) {
            fragment.vertices = std::move(reverse);
            fragment.reverse = !fragment.reverse;
        }

        // ------------------------------------------------ Build fragment indexes ------------------------------------------------
        rebuild_fragment_index_(fragment);
        fragment.eligible = fragment.length >= params_.min_contig;

        // ------------------------------------------------ Attach relocation records ------------------------------------------------
        const auto relocation = misassembly_index_.find(path.name);
        if (relocation != misassembly_index_.end()) {
            fragment.eligible = true;
            fragment.relocation = static_cast<int32_t>(relocation->second);
            RelocationRecord& record = relocations_[relocation->second];
            if (record.status == "relocated") {
                record.target_component = fragment.component;
                record.target_component_path = "component" + std::to_string(fragment.component);
            }
        }

        // ------------------------------------------------ Save fragment ------------------------------------------------
        GfaGapfillDebugger::path(
            path.name, fragment.eligible ? "keep" : "exclude:short",
            fragment.sample, fragment.hap, fragment.component,
            fragment.vertices.size(), fragment.length,
            nodes_[fragment.vertices.front().node()].name,
            fragment.vertices.front().is_reverse(),
            nodes_[fragment.vertices.back().node()].name,
            fragment.vertices.back().is_reverse()
        );
        fragments_.push_back(std::move(fragment));
    }

    if (params_.part_phase == std::vector<std::string>{"all"}) {  // --part_phase all: every sample but the co-assemblies
        part_phase_.clear();
        for (const Fragment& fragment : fragments_) {
            if (!is_coassembly_sample(fragment.sample)) part_phase_.insert(fragment.sample);
        }
    }
    log_stream() << "  - Contigs indexed: " << fragments_.size() << "\n\n";
}

void GfaGapfill::build_graph_order_() {
    log_stream() << "Ordering sample contigs along each component ...\n";

    // ------------------------------------------------ Collect layout contigs ------------------------------------------------
    std::vector<LayoutContig> layout;
    layout.reserve(fragments_.size());
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (!fragment.eligible) continue;
        LayoutContig contig;
        contig.id = i;
        contig.component = fragment.component;
        contig.bp = fragment.length;
        // ------------------------------------------------ Build shared-node anchors ------------------------------------------------
        contig.anchors.reserve(fragment.vertices.size());
        for (uint32_t j = 0; j < fragment.vertices.size(); ++j) {
            const NodeId segment = fragment.vertices[j].node();
            contig.anchors.push_back({
                segment, nodes_[segment].length,
                fragment.path_bp[j] + nodes_[segment].length / 2
            });
        }
        layout.push_back(std::move(contig));
    }

    // ------------------------------------------------ Lay contigs on graph coordinates ------------------------------------------------
    const size_t laid_on_backbone = lay_contigs_on_backbones_(layout);
    if (laid_on_backbone < layout.size()) lay_contigs_by_shared_nodes_(layout);

    // ------------------------------------------------ Apply layout and orientation ------------------------------------------------
    for (const LayoutContig& contig : layout) {
        Fragment& fragment = fragments_[contig.id];
        fragment.layout_start = contig.start;
        if (!contig.reverse) continue;
        reverse_walk(fragment.vertices);
        fragment.reverse = !fragment.reverse;
        rebuild_fragment_index_(fragment);
    }

    // ------------------------------------------------ Sort and report fragments ------------------------------------------------
    std::sort(fragments_.begin(), fragments_.end(), [](const Fragment& a, const Fragment& b) {
        if (a.sample != b.sample) return a.sample < b.sample;
        if (a.component != b.component) return a.component < b.component;
        if (a.layout_start != b.layout_start) return a.layout_start < b.layout_start;
        return a.path_id < b.path_id;
    });
    if (DEBUG_ENABLED) {
        std::map<std::pair<std::string, uint32_t>, size_t> groups;
        for (const Fragment& fragment : fragments_) ++groups[{fragment.sample, fragment.component}];
        for (const auto& group : groups) {
            GfaGapfillDebugger::component(group.first.first, group.first.second, group.second);
        }
    }
    log_stream() << "  - Contigs ordered: " << layout.size() << "\n\n";
}

// Labels the contigs chrX or chrY with the built-in k-mers; the first call counts them on the nodes and finds the samples with --haploid_xy bp of chrY
void GfaGapfill::find_male_samples_() {
    if (params_.haploid_xy == 0 || !params_.trio.empty()) return;
    const bool first_call = node_sexchr_bp_.size() != node_count();  // false in gapfill() after prepare_misassemblies() on the same graph: labels only, the male samples kept
    if (first_call) {
        log_stream() << "Finding male samples by their chrY contigs (built-in " << sexchr_kmers_library() << " k-mers, --haploid_xy " << format_size_arg_(params_.haploid_xy) << ") ...\n";
        node_sexchr_bp_.assign(node_count(), {0, 0});
        ThreadPool pool(params_.threads);
        constexpr size_t BLOCK = 10000;
        ProgressTracker progress(node_count());
        pool.parallel_for((node_count() + BLOCK - 1) / BLOCK, [&](size_t block) {
            const size_t end = std::min(node_count(), (block + 1) * BLOCK);
            for (size_t node = block * BLOCK; node < end; ++node) node_sexchr_bp_[node] = count_sexchr_bp(nodes_[node].sequence);
            progress.add(end - block * BLOCK);
        });
        progress.finish();
    }
    for (Fragment& fragment : fragments_) fragment.sexchr = label_sexchr_(fragment.vertices, fragment.length);
    if (!first_call) return;

    // ------------------------------------------------ chrY bp of each sample ------------------------------------------------
    std::map<std::string, uint64_t> y_bp;
    for (const Fragment& fragment : fragments_) {
        if (!is_coassembly_sample(fragment.sample)) y_bp[fragment.sample] += fragment.sexchr == 2 ? fragment.length : 0;
    }
    male_samples_.clear();
    std::string males, others;
    for (const auto& [sample, bp] : y_bp) {
        if (bp >= params_.haploid_xy) male_samples_.insert(sample);
        std::string& list = bp >= params_.haploid_xy ? males : others;
        list += (list.empty() ? " " : ", ") + sample + ' ' + format_decimal(bp / 1e6, 1);
    }
    log_stream() << (males.empty() ? "  - Male samples: none" : "  - Male samples, chrY in Mb:" + males) << '\n';
    if (!others.empty()) log_stream() << "  - Other samples, chrY in Mb:" << others << '\n';
    log_stream() << '\n';
}

// 0 none (also under --min_contig), 1 chrX, 2 chrY
uint8_t GfaGapfill::label_sexchr_(const std::vector<Vertex>& vertices, uint64_t length) const {
    if (node_sexchr_bp_.empty() || length < params_.min_contig) return 0;
    uint64_t bp[2] = {0, 0};
    for (Vertex vertex : vertices) {
        bp[0] += node_sexchr_bp_[vertex.node()][0];
        bp[1] += node_sexchr_bp_[vertex.node()][1];
    }
    if (bp[0] >= bp[1] + SEXCHR_SHARE * length) return 1;
    if (bp[1] >= bp[0] + SEXCHR_SHARE * length) return 2;
    return 0;
}

// Moves the contigs on the wrong haplotype: split haploid chromosomes into the longer haplotype, then single contigs into a gap of the other one
void GfaGapfill::move_misplaced_contigs_() {
    if (params_.haploid_overlap <= 0.0 && params_.misplaced_overlap <= 0.0 && male_samples_.empty()) return;
    log_stream() << "Moving the contigs placed on the wrong haplotype (--haploid_overlap " << format_double_(params_.haploid_overlap)
                 << (!male_samples_.empty() ? ", --haploid_xy " + format_size_arg_(params_.haploid_xy) : "")
                 << ((params_.haploid_overlap > 0.0 || !male_samples_.empty()) && params_.haploid_dup > 0.0 ? ", --haploid_dup " + format_double_(params_.haploid_dup) : "")
                 << ", --misplaced_overlap " << format_double_(params_.misplaced_overlap) << ") ...\n";

    // ------------------------------------------------ Contigs of each sample in each component ------------------------------------------------
    std::vector<std::pair<size_t, size_t>> groups;  // [first, last) of fragments_, which run by sample, component and layout start
    for (size_t first = 0, last = 0; first < fragments_.size(); first = last) {
        while (last < fragments_.size() && fragments_[last].sample == fragments_[first].sample && fragments_[last].component == fragments_[first].component) ++last;
        if (!is_coassembly_sample(fragments_[first].sample)) groups.emplace_back(first, last);
    }
    std::sort(groups.begin(), groups.end(), [&](const auto& a, const auto& b) {  // listed by component
        return std::tie(fragments_[a.first].component, fragments_[a.first].sample) < std::tie(fragments_[b.first].component, fragments_[b.first].sample);
    });

    size_t chromosomes = 0, moved = 0, removed = 0, trimmed = 0;
    for (const auto& [first, last] : groups) {
        // ------------------------------------------------ Layout bp each haplotype covers ------------------------------------------------
        // [0] is what either haplotype covers, [1] and [2] what hap1 and hap2 do: two copies lie over each other, a split one tiles
        int64_t reach[3] = {INT64_MIN, INT64_MIN, INT64_MIN};
        uint64_t covered[3] = {0, 0, 0};
        uint8_t labels = 0;  // sexchr labels of the eligible contigs, as bits
        for (size_t i = first; i < last; ++i) {
            const Fragment& fragment = fragments_[i];
            if (!fragment.eligible) continue;
            labels |= static_cast<uint8_t>(1u << fragment.sexchr);
            const int64_t begin = fragment.layout_start, end = fragment.layout_end();
            for (const uint8_t hap : {uint8_t{0}, fragment.hap}) {
                covered[hap] += static_cast<uint64_t>(std::max<int64_t>(0, end - std::max(begin, reach[hap])));
                reach[hap] = std::max(reach[hap], end);
            }
        }
        const uint64_t overlap = covered[1] + covered[2] - covered[0], shorter = std::min(covered[1], covered[2]);
        const uint8_t sexchr = male_samples_.count(fragments_[first].sample) && (labels == 2 || labels == 4) ? labels / 2 : 0;  // a male's chrX or chrY: any overlap is a second copy
        if (shorter == 0 || (!sexchr && static_cast<double>(overlap) >= params_.haploid_overlap * static_cast<double>(shorter))) continue;  // one haplotype, or two copies

        // ------------------------------------------------ Move the shorter haplotype into the longer one ------------------------------------------------
        const std::string& sample = fragments_[first].sample;
        const uint32_t component = fragments_[first].component;
        const uint8_t to = covered[1] >= covered[2] ? 1 : 2, from = static_cast<uint8_t>(3 - to);
        const std::string from_hap = "hap" + std::to_string(from), to_hap = "hap" + std::to_string(to);
        const uint32_t from_id = SN_id_or_add_(sample + '.' + from_hap), to_id = SN_id_or_add_(sample + '.' + to_hap);
        log_stream() << "  - " << sample << ", component " << component << ": " << from_hap << " into " << to_hap << " (" << (sexchr == 1 ? "chrX, moved at any overlap: " : sexchr == 2 ? "chrY, moved at any overlap: " : "overlap: ") << overlap * 100 / shorter << "% of " << from_hap << ")\n";
        haploid_components_.insert(component);
        for (size_t i = first; i < last; ++i) {
            Fragment& fragment = fragments_[i];
            if (fragment.hap != from) continue;
            const std::string old_name = paths_[fragment.path_id].name;
            const std::string where = fragment.eligible ? " at " + format_decimal(fragment.layout_start / 1e6, 2) + '-' + format_decimal(fragment.layout_end() / 1e6, 2) + " Mb of the component" : ", shorter than --min_contig";
            move_contig_(fragment, to);
            log_stream() << "    - " << old_name << " (" << format_decimal(fragment.length / 1e6, 2) << " Mb" << where << ") -> " << paths_[fragment.path_id].name << '\n';
            for (Vertex vertex : fragment.vertices) {
                std::vector<uint32_t>& ids = nodes_[vertex.node()].sample_ids;
                std::erase(ids, from_id);
                const auto pos = std::lower_bound(ids.begin(), ids.end(), to_id);
                if (pos == ids.end() || *pos != to_id) ids.insert(pos, to_id);
            }
            ++moved;
        }
        ++chromosomes;
        if (params_.haploid_dup <= 0.0) continue;
        const auto [group_removed, group_trimmed] = remove_duplicate_copies_(first, last, to_id, sexchr != 0);
        removed += group_removed;
        trimmed += group_trimmed;
    }

    // ------------------------------------------------ Move single contigs into a gap of the other haplotype ------------------------------------------------
    size_t misplaced = 0;
    std::unordered_map<uint32_t, uint8_t> shared_haps;
    for (const auto& [first, last] : groups) {
        uint8_t haps = 0;
        for (size_t i = first; i < last; ++i) haps |= fragments_[i].eligible ? fragments_[i].hap : 0;
        if (haps) shared_haps.try_emplace(fragments_[first].component, 3).first->second &= haps;
    }
    for (const auto& [first, last] : groups) {
        if (params_.misplaced_overlap <= 0.0 || shared_haps[fragments_[first].component] != 3) continue;

        // ------------------------------------------------ Contigs over and around each contig ------------------------------------------------
        const auto overlap_bp = [&](size_t x, uint8_t hap) {
            const int64_t end = fragments_[x].layout_end();
            int64_t reach = fragments_[x].layout_start;
            uint64_t bp = 0;
            for (size_t i = first; i < last; ++i) {
                const Fragment& other = fragments_[i];
                if (i == x || !other.eligible || other.hap != hap) continue;
                const int64_t lo = std::max(other.layout_start, reach), hi = std::min(other.layout_end(), end);
                if (hi <= lo) continue;
                bp += static_cast<uint64_t>(hi - lo);
                reach = hi;
            }
            return bp;
        };
        const auto misplaced_share = [&](size_t x) {
            const Fragment& contig = fragments_[x];
            const uint8_t other_hap = static_cast<uint8_t>(3 - contig.hap);
            bool before = false, after = false;
            for (size_t i = first; i < last; ++i) {
                const Fragment& other = fragments_[i];
                if (!other.eligible || other.hap != other_hap) continue;
                before = before || other.layout_start < contig.layout_start;
                after = after || other.layout_end() > contig.layout_end();
            }
            const double own = static_cast<double>(overlap_bp(x, contig.hap)) / contig.length, free = 1.0 - static_cast<double>(overlap_bp(x, other_hap)) / contig.length;
            return before && after && own >= params_.misplaced_overlap && free >= params_.misplaced_overlap ? own : 0.0;
        };

        // ------------------------------------------------ Move them one at a time ------------------------------------------------
        std::vector<std::pair<double, size_t>> suspects;
        for (size_t i = first; i < last; ++i) {
            const double share = fragments_[i].eligible ? misplaced_share(i) : 0.0;
            if (share > 0.0) suspects.emplace_back(share, i);
        }
        std::sort(suspects.begin(), suspects.end(), [&](const auto& a, const auto& b) {
            return std::make_tuple(-a.first, fragments_[a.second].length, a.second) < std::make_tuple(-b.first, fragments_[b.second].length, b.second);
        });
        std::vector<size_t> moved_here;
        for (const auto& [share, i] : suspects) {
            if (misplaced_share(i) == 0.0) continue;
            Fragment& fragment = fragments_[i];
            const uint8_t from = fragment.hap, to = static_cast<uint8_t>(3 - from);
            const uint64_t own_bp = overlap_bp(i, from), other_bp = overlap_bp(i, to);
            const std::string old_name = paths_[fragment.path_id].name;
            move_contig_(fragment, to);
            log_stream() << "  - " << fragment.sample << ", component " << fragment.component << ": " << old_name << " (" << format_decimal(fragment.length / 1e6, 2) << " Mb at "
                         << format_decimal(fragment.layout_start / 1e6, 2) << '-' << format_decimal(fragment.layout_end() / 1e6, 2) << " Mb of the component; " << own_bp * 100 / fragment.length
                         << "% covered by other hap" << static_cast<uint32_t>(from) << " contigs, " << other_bp * 100 / fragment.length << "% by hap" << static_cast<uint32_t>(to) << " contigs) -> " << paths_[fragment.path_id].name << '\n';
            moved_here.push_back(i);
        }

        retag_moved_contigs_(first, last, moved_here);
        misplaced += moved_here.size();
    }

    // ------------------------------------------------ Drop the contigs removed whole ------------------------------------------------
    if (removed > 0) {
        std::vector<uint8_t> gone(paths_.size(), 0);
        for (const Fragment& fragment : fragments_) gone[fragment.path_id] = fragment.vertices.empty();
        std::erase_if(fragments_, [](const Fragment& fragment) { return fragment.vertices.empty(); });
        std::vector<size_t> new_id(paths_.size());
        std::vector<GfaPath> remaining;
        remaining.reserve(paths_.size());
        for (size_t i = 0; i < paths_.size(); ++i) {
            new_id[i] = remaining.size();
            if (!gone[i]) remaining.push_back(std::move(paths_[i]));
        }
        paths_ = std::move(remaining);
        for (Fragment& fragment : fragments_) fragment.path_id = new_id[fragment.path_id];
    }
    log_stream() << "  - Haplotypes moved: " << chromosomes << " (" << moved << " contigs in " << haploid_components_.size() << " components)\n";
    log_stream() << "  - Duplicate copies removed: " << removed << '\n';
    log_stream() << "  - Duplicate copies trimmed: " << trimmed << '\n';
    log_stream() << "  - Contigs moved onto the other haplotype: " << misplaced << "\n\n";
}

// Puts a contig on the other haplotype: a misassembled end keeps its name but the haplotype, a contig moved back takes its original name again, any other becomes h<hap>mv
void GfaGapfill::move_contig_(Fragment& fragment, uint8_t to) {
    GfaPath& path = paths_[fragment.path_id];
    std::string name, sample;
    uint8_t original_hap = 0;
    if (fragment.relocation >= 0) {  // h<hap>ms numbers are unique over both haplotypes
        name = path.name;
        name[fragment.sample.size() + 2] = static_cast<char>('0' + to);
        misassembly_index_.emplace(name, fragment.relocation);
        relocations_[fragment.relocation].relocated_contig = name;
    } else if (parse_path_name_(path.contig, sample, original_hap) && original_hap == to) {
        name = path.contig;
    } else {
        name = fragment.sample + ".h" + std::to_string(to) + "mv" + path.name.substr(fragment.sample.size() + 5);
    }
    moved_names_.emplace(path.name, name);
    if (name == path.contig) path.contig.clear();
    else if (path.contig.empty()) path.contig = path.name;
    path.name = name;
    path.sample = fragment.sample + ".hap" + std::to_string(to);
    fragment.hap = to;
}

// Retags the contigs moved within fragments_ [first, last): SN of their new haplotype added, of the old one dropped where no contig left on it walks the node
void GfaGapfill::retag_moved_contigs_(size_t first, size_t last, const std::vector<size_t>& moved) {
    const auto walks = [](const Fragment& fragment, NodeId node) {
        const auto it = std::lower_bound(fragment.vertex_index.begin(), fragment.vertex_index.end(), std::make_pair(node.forward(), 0u));
        return it != fragment.vertex_index.end() && it->first.node() == node;
    };
    for (const size_t i : moved) {
        const Fragment& fragment = fragments_[i];
        const uint8_t from = static_cast<uint8_t>(3 - fragment.hap);
        const uint32_t from_id = SN_id_or_add_(fragment.sample + ".hap" + std::to_string(from)), to_id = SN_id_or_add_(fragment.sample + ".hap" + std::to_string(fragment.hap));
        for (Vertex vertex : fragment.vertices) {
            std::vector<uint32_t>& ids = nodes_[vertex.node()].sample_ids;
            if (std::none_of(fragments_.begin() + first, fragments_.begin() + last, [&](const Fragment& other) { return other.hap == from && walks(other, vertex.node()); })) std::erase(ids, from_id);
            const auto pos = std::lower_bound(ids.begin(), ids.end(), to_id);
            if (pos == ids.end() || *pos != to_id) ids.insert(pos, to_id);
        }
    }
}

// Removes the shorter of two moved-haplotype contigs when it lies inside the longer one, or trims it where they overlap end to end (on a male's chrX or chrY, also where the longer one runs on past the overlap, by less than the shorter one does)
std::pair<size_t, size_t> GfaGapfill::remove_duplicate_copies_(size_t first, size_t last, uint32_t to_id, bool sexchr_group) {
    size_t removed = 0, trimmed = 0;
    const size_t first_walk = duplicate_walks_.size();
    for (size_t i = first; i < last; ++i) {
        for (size_t j = i + 1; j < last; ++j) {
            // ------------------------------------------------ Nodes the pair shares ------------------------------------------------
            const bool i_shorter = fragments_[i].length <= fragments_[j].length;
            Fragment& copy = fragments_[i_shorter ? i : j];  // the shorter one gives up its copy
            const Fragment& kept = fragments_[i_shorter ? j : i];
            if (!copy.eligible || !kept.eligible || copy.vertices.empty() || kept.vertices.empty()) continue;
            PathOverlap overlap;  // a is the copy, b the contig kept
            for (uint32_t p = 0; p < copy.vertices.size(); ++p) {
                const NodeId segment = copy.vertices[p].node();
                const auto it = std::lower_bound(kept.vertex_index.begin(), kept.vertex_index.end(), std::make_pair(segment.forward(), 0u));
                if (it == kept.vertex_index.end() || it->first.node() != segment) continue;  // on either strand
                overlap.bp += nodes_[segment].length;
                ++overlap.nodes;
                overlap.a_begin = std::min(overlap.a_begin, p);
                overlap.a_end = std::max(overlap.a_end, p);
                overlap.b_begin = std::min(overlap.b_begin, it->second);
                overlap.b_end = std::max(overlap.b_end, it->second);
            }
            const OverlapSupport support = overlap_support_(copy, kept, overlap);
            if (support.similarity < params_.haploid_dup) continue;

            // ------------------------------------------------ The shorter one gives up the shared stretch ------------------------------------------------
            const bool copy_shared = sexchr_group && overlap.bp >= params_.haploid_dup * (copy.path_bp[overlap.a_end + 1] - copy.path_bp[overlap.a_begin]);  // a male's chrX or chrY with the copy's stretch shared: the longer one may run on past it, by less than the copy does
            const uint64_t copy_before = copy.path_bp[overlap.a_begin], copy_after = copy.length - copy.path_bp[overlap.a_end + 1];
            const uint64_t kept_before = kept.path_bp[overlap.b_begin], kept_after = kept.length - kept.path_bp[overlap.b_end + 1];
            const bool inside = overlap.a_begin == 0 && overlap.a_end + 1 == copy.vertices.size();  // removed whole
            const bool tail = overlap.a_end + 1 == copy.vertices.size() && (overlap.b_begin == 0 || (copy_shared && kept_before < copy_before));  // its tail is the head of the longer one
            const bool head = overlap.a_begin == 0 && (overlap.b_end + 1 == kept.vertices.size() || (copy_shared && kept_after < copy_after));  // its head is the tail of the longer one
            if (!inside && !tail && !head) continue;  // a stretch inside both is no duplicate end
            const size_t rest_begin = head && !inside ? overlap.a_end + 1 : 0, rest_end = inside ? 0 : tail ? overlap.a_begin : copy.vertices.size();  // what the copy keeps
            const uint64_t duplicate_bp = copy.path_bp[rest_begin] + copy.length - copy.path_bp[rest_end];
            const uint64_t start_bp = copy.reverse ? copy.length - copy.path_bp[rest_end] : copy.path_bp[rest_begin];  // of it off the start of the P line
            const uint64_t end_bp = duplicate_bp - start_bp;
            const std::string similarity = format_decimal(support.similarity, 4);
            if (inside) log_stream() << "    - " << paths_[copy.path_id].name << " (" << format_decimal(copy.length / 1e6, 2) << " Mb) removed: inside " << paths_[kept.path_id].name << " (similarity " << similarity << ")\n";
            else log_stream() << "    - " << paths_[copy.path_id].name << " trimmed by " << duplicate_bp << " bp at its " << (start_bp > 0 ? "start" : "end") << ": overlaps " << paths_[kept.path_id].name << " (similarity " << similarity << ")\n";

            std::vector<Vertex>& duplicate = duplicate_walks_.emplace_back(copy.vertices.begin(), copy.vertices.begin() + rest_begin);
            duplicate.insert(duplicate.end(), copy.vertices.begin() + rest_end, copy.vertices.end());
            std::vector<Vertex> rest(copy.vertices.begin() + rest_begin, copy.vertices.begin() + rest_end);
            paths_[copy.path_id].vertices = rest;
            if (copy.reverse) reverse_walk(paths_[copy.path_id].vertices);  // in its own direction, which may run against the layout
            record_path_cut(paths_[copy.path_id], start_bp, end_bp, copy.length);
            copy.layout_start += static_cast<int64_t>(copy.path_bp[rest_begin]);
            copy.vertices = std::move(rest);
            if (inside) {
                ++removed;
                continue;
            }
            rebuild_fragment_index_(copy);
            copy.eligible = copy.length >= params_.min_contig;  // as build_fragments_ judges it when it reads the P line again
            ++trimmed;
        }
    }
    if (removed + trimmed == 0) return {0, 0};

    // ------------------------------------------------ SN tags of the duplicates ------------------------------------------------
    std::unordered_set<NodeId> walked;
    for (size_t i = first; i < last; ++i) {
        for (Vertex vertex : fragments_[i].vertices) walked.insert(vertex.node());
    }
    for (size_t w = first_walk; w < duplicate_walks_.size(); ++w) {
        for (Vertex vertex : duplicate_walks_[w]) {
            if (!walked.count(vertex.node())) std::erase(nodes_[vertex.node()].sample_ids, to_id);
        }
    }

    // ------------------------------------------------ Contigs in layout order ------------------------------------------------
    std::sort(fragments_.begin() + first, fragments_.begin() + last, [](const Fragment& a, const Fragment& b) { return std::tie(a.layout_start, a.path_id) < std::tie(b.layout_start, b.path_id); });
    return {removed, trimmed};
}

void GfaGapfill::index_source_transitions_() {
    log_stream() << "Recording which haplotypes walk each link ...\n";

    // ------------------------------------------------ Collect oriented P-path transitions ------------------------------------------------
    uint64_t path_transitions = 0;
    for (const Fragment& fragment : fragments_) {
        if (fragment.hap < 1 || fragment.hap > 2 || fragment.vertices.size() < 2) continue;
        const auto source = source_ids_.find(fragment.sample + ".hap" + std::to_string(fragment.hap));
        if (source == source_ids_.end()) continue;

        path_transitions += fragment.vertices.size() - 1;
        for (size_t i = 1; i < fragment.vertices.size(); ++i) {
            const Vertex from = fragment.vertices[i - 1];
            const Vertex to = fragment.vertices[i];
            source_transitions_[arc_key(from, to)].push_back(source->second);
            source_transitions_[arc_key(to.flip(), from.flip())].push_back(source->second);
        }
    }

    // ------------------------------------------------ Deduplicate source support ------------------------------------------------
    for (auto& transition : source_transitions_) {
        std::vector<uint32_t>& sources = transition.second;
        std::sort(sources.begin(), sources.end());
        sources.erase(std::unique(sources.begin(), sources.end()), sources.end());
    }

    log_stream() << "  - Link steps walked by contigs: " << path_transitions << '\n';
    log_stream() << "  - Different links walked (both strands counted): " << source_transitions_.size() << "\n\n";
}

// The trio parent of each haplotype: a parent's own; a --full_phase child's from the one-parent nodes its two haplotypes carry
void GfaGapfill::assign_trio_parents_() {
    if (params_.trio.empty()) return;
    log_stream() << "Assigning the haplotypes of the --full_phase children to the --trio parents ...\n";

    // ------------------------------------------------ One-parent nodes of each child haplotype ------------------------------------------------
    const std::vector<std::string>& names = sample_names();
    source_parents_.assign(names.size(), 0);
    std::vector<std::pair<uint32_t, uint8_t>> child_haps(names.size(), {UINT32_MAX, 0});
    std::vector<std::string> children;
    for (uint32_t id = 0; id < names.size(); ++id) {
        const std::string sample = names[id].substr(0, names[id].rfind(".hap"));
        if (sample == params_.trio[0] || sample == params_.trio[1]) {
            source_parents_[id] = sample == params_.trio[0] ? 1 : 2;
        } else if (full_phase_.count(sample)) {
            const auto found = std::find(children.begin(), children.end(), sample);
            child_haps[id] = {static_cast<uint32_t>(found - children.begin()), names[id].back() == '1' ? 1 : 2};
            if (found == children.end()) children.push_back(sample);
        }
    }
    std::vector<std::array<std::array<uint64_t, 2>, 2>> carried(children.size());
    std::vector<uint8_t> haps(children.size(), 0);
    for (const GfaNode& node : nodes_) {
        if (node.deleted) continue;
        uint8_t parents = 0;
        for (uint32_t id : node.sample_ids) parents |= source_parents_[id];
        if (parents != 1 && parents != 2) continue;
        for (uint32_t id : node.sample_ids) {
            if (child_haps[id].first != UINT32_MAX) haps[child_haps[id].first] |= child_haps[id].second;
        }
        for (uint32_t child = 0; child < children.size(); ++child) {
            if (haps[child] == 1 || haps[child] == 2) ++carried[child][haps[child] - 1][parents - 1];
            haps[child] = 0;
        }
    }

    // ------------------------------------------------ Parent of each child haplotype ------------------------------------------------
    std::vector<bool> hap1_father(children.size());
    for (uint32_t child = 0; child < children.size(); ++child) {
        const auto& counts = carried[child];
        hap1_father[child] = counts[0][0] + counts[1][1] >= counts[0][1] + counts[1][0];
        for (uint8_t hap = 0; hap < 2; ++hap) {
            const uint8_t parent = (hap == 0) == hap1_father[child] ? 0 : 1;
            const uint64_t all = counts[hap][0] + counts[hap][1];
            log_stream() << "  - " << children[child] << ".hap" << hap + 1 << " from " << params_.trio[parent] << (parent == 0 ? " (father)" : " (mother)") << ": " << all << " nodes in one parent only and not in hap" << 2 - hap
                         << ", " << format_decimal(all ? 100.0 * counts[hap][parent] / all : 0.0, 2) << "% of them " << params_.trio[parent] << "'s\n";
        }
    }
    for (uint32_t id = 0; id < names.size(); ++id) {
        if (child_haps[id].first != UINT32_MAX) source_parents_[id] = (child_haps[id].second == 1) == hap1_father[child_haps[id].first] ? 1 : 2;
    }

    // ------------------------------------------------ Parent of each contig ------------------------------------------------
    for (Fragment& fragment : fragments_) {
        fragment.trio_parent = source_parents_[source_ids_.at(fragment.sample + ".hap" + std::to_string(fragment.hap))];
    }
    log_stream() << "  - Haplotypes assigned: " << 2 * children.size() << "\n\n";
}

// hifiasm contigs (tg), relocated misassemblies (ms), filled gaps (gf) and contigs moved onto the other haplotype (mv) name the haplotype after the sample.
bool GfaGapfill::parse_path_name_(const std::string& name, std::string& sample, uint8_t& hap) {
    static const std::pair<const char*, uint8_t> markers[] = {
        {".h1tg", 1}, {".h2tg", 2}, {".h1ms", 1}, {".h2ms", 2}, {".h1gf", 1}, {".h2gf", 2}, {".h1mv", 1}, {".h2mv", 2}
    };
    for (const auto& [marker, marker_hap] : markers) {
        const size_t pos = name.find(marker);
        if (pos == std::string::npos) continue;
        if (pos == 0) return false;
        sample = name.substr(0, pos);
        hap = marker_hap;
        return true;
    }
    return false;
}

void GfaGapfill::rebuild_fragment_index_(Fragment& fragment) const {
    fragment.vertex_index.clear();
    fragment.vertex_index.reserve(fragment.vertices.size());
    fragment.bubble_positions.clear();
    fragment.path_bp.assign(fragment.vertices.size() + 1, 0);
    fragment.bubble_bp.assign(fragment.vertices.size() + 1, 0);
    for (uint32_t i = 0; i < fragment.vertices.size(); ++i) {
        const Vertex vertex = fragment.vertices[i];
        const NodeId segment = vertex.node();
        fragment.vertex_index.emplace_back(vertex, i);
        fragment.path_bp[i + 1] = fragment.path_bp[i] + nodes_[segment].length;
        fragment.bubble_bp[i + 1] = fragment.bubble_bp[i] + (segment < bubble_nodes_.size() && bubble_nodes_[segment] ? nodes_[segment].length : 0);
        if (segment < bubble_nodes_.size() && bubble_nodes_[segment]) {
            fragment.bubble_positions.push_back(i);
        }
    }
    std::sort(fragment.vertex_index.begin(), fragment.vertex_index.end());
    fragment.length = fragment.path_bp.back();
}

// Lays every contig with a unique backbone node at the median start those nodes give, and turns those laid against the other contigs; returns how many it lays
size_t GfaGapfill::lay_contigs_on_backbones_(std::vector<LayoutContig>& contigs) {
    struct BackbonePath {
        size_t path_id{0};
        uint64_t bp{0};
    };
    struct BackboneNode {
        uint64_t offset{0};
        uint32_t component{UINT32_MAX};
        bool unique{false};
    };

    // ------------------------------------------------ Select one backbone per graph component ------------------------------------------------
    std::unordered_map<uint32_t, BackbonePath> backbones;
    for (size_t path_id = 0; path_id < paths_.size(); ++path_id) {
        const GfaPath& path = paths_[path_id];
        if (!is_global_component_path(path.name) || path.vertices.empty()) continue;

        uint32_t component = UINT32_MAX;
        uint64_t bp = 0;
        bool valid = true;
        for (Vertex vertex : path.vertices) {
            const NodeId sid = vertex.node();
            if (sid >= nodes_.size() || nodes_[sid].deleted) {
                valid = false;
                break;
            }
            const uint32_t node_component = node_components()[sid];
            if (component == UINT32_MAX) component = node_component;
            else if (component != node_component) {
                valid = false;
                break;
            }
            bp += nodes_[sid].length;
        }
        if (!valid) continue;

        auto found = backbones.find(component);
        if (found == backbones.end() || bp > found->second.bp) {
            backbones[component] = {path_id, bp};
        }
    }
    if (backbones.empty()) return 0;

    // ------------------------------------------------ Index unambiguous backbone node coordinates ------------------------------------------------
    std::vector<BackboneNode> backbone_nodes(nodes_.size());
    for (const auto& item : backbones) {
        const uint32_t component = item.first;
        const BackbonePath& backbone = item.second;
        const GfaPath& path = paths_[backbone.path_id];
        uint64_t offset = 0;
        for (Vertex vertex : path.vertices) {
            const NodeId sid = vertex.node();
            BackboneNode& node = backbone_nodes[sid];
            if (node.component == UINT32_MAX) {
                node.offset = offset + nodes_[sid].length / 2;
                node.component = component;
                node.unique = true;
            } else {
                node.unique = false;
            }
            offset += nodes_[sid].length;
        }
        backbone_bp_[component] = backbone.bp;
    }

    // ------------------------------------------------ Project each contig directly onto its backbone ------------------------------------------------
    size_t laid = 0;
    std::vector<int64_t> other_start(contigs.size(), 0);  // contig -> its backbone start the other way round
    for (size_t i = 0; i < contigs.size(); ++i) {
        LayoutContig& contig = contigs[i];
        if (!backbones.count(contig.component)) continue;

        std::vector<int64_t> forward, reverse;
        forward.reserve(contig.anchors.size());
        reverse.reserve(contig.anchors.size());
        for (const LayoutAnchor& anchor : contig.anchors) {
            const BackboneNode& node = backbone_nodes[anchor.segment];
            if (!node.unique || node.component != contig.component) continue;
            const int64_t backbone_offset = static_cast<int64_t>(node.offset);
            forward.push_back(backbone_offset - static_cast<int64_t>(anchor.offset));
            reverse.push_back(backbone_offset - static_cast<int64_t>(contig.bp - anchor.offset));
        }
        if (forward.empty()) continue;

        const int64_t forward_start = layout_median(forward);
        const int64_t reverse_start = layout_median(reverse);
        contig.reverse = layout_deviation(reverse, reverse_start) <
            layout_deviation(forward, forward_start);
        contig.start = contig.reverse ? reverse_start : forward_start;
        other_start[i] = contig.reverse ? forward_start : reverse_start;
        contig.laid = true;
        ++laid;
    }

    // ------------------------------------------------ Turn contigs laid against the others ------------------------------------------------
    std::vector<int32_t> net_walks(nodes_.size(), 0);  // node -> laid contigs walking it forward along the layout, minus those walking it reverse
    const auto way = [](const LayoutContig& contig, Vertex vertex) { return vertex.is_reverse() == contig.reverse ? 1 : -1; };  // along the layout
    for (const LayoutContig& contig : contigs) {
        if (!contig.laid) continue;
        for (const Vertex vertex : fragments_[contig.id].vertices) net_walks[vertex.node()] += way(contig, vertex);
    }
    std::vector<size_t> turned;  // the contigs to turn, ascending
    for (size_t i = 0; i < contigs.size(); ++i) {
        const LayoutContig& contig = contigs[i];
        if (!contig.laid) continue;
        int64_t along_bp = 0;  // bp of its nodes the other contigs walk its way, minus those they walk the other way
        for (const Vertex vertex : fragments_[contig.id].vertices) {
            const NodeId node = vertex.node();
            const int32_t others = (net_walks[node] - way(contig, vertex)) * way(contig, vertex);  // > 0: most others walk it its way
            if (others != 0) along_bp += others > 0 ? nodes_[node].length : -static_cast<int64_t>(nodes_[node].length);
        }
        if (along_bp < 0) turned.push_back(i);
    }

    // ------------------------------------------------ Start turned contigs where the others lay their nodes ------------------------------------------------
    std::unordered_map<NodeId, std::vector<std::pair<int64_t, int>>> laid_by_others;  // node of a turned contig -> (layout bp of its centre, way) on each other laid contig
    for (const size_t i : turned) {
        for (const LayoutAnchor& anchor : contigs[i].anchors) laid_by_others.try_emplace(anchor.segment);
    }
    for (size_t i = 0; i < contigs.size() && !laid_by_others.empty(); ++i) {
        const LayoutContig& contig = contigs[i];
        if (!contig.laid || std::binary_search(turned.begin(), turned.end(), i)) continue;
        for (size_t k = 0; k < contig.anchors.size(); ++k) {  // anchor k is vertex k
            const auto found = laid_by_others.find(contig.anchors[k].segment);
            if (found == laid_by_others.end()) continue;
            const uint64_t offset = contig.anchors[k].offset;
            found->second.emplace_back(contig.start + static_cast<int64_t>(contig.reverse ? contig.bp - offset : offset), way(contig, fragments_[contig.id].vertices[k]));
        }
    }
    for (const size_t i : turned) {
        LayoutContig& contig = contigs[i];
        contig.reverse = !contig.reverse;
        std::vector<int64_t> starts;  // that the nodes it shares with contigs running its way give
        for (size_t k = 0; k < contig.anchors.size(); ++k) {
            const uint64_t offset = contig.anchors[k].offset;
            for (const auto& [layout_bp, other_way] : laid_by_others.at(contig.anchors[k].segment)) {
                if (other_way == way(contig, fragments_[contig.id].vertices[k])) starts.push_back(layout_bp - static_cast<int64_t>(contig.reverse ? contig.bp - offset : offset));
            }
        }
        contig.start = starts.empty() ? other_start[i] : layout_median(starts);
    }

    log_stream() << "  - Component paths: " << backbones.size() << '\n';
    log_stream() << "  - Contigs laid on a component path: " << laid << '\n';
    log_stream() << "  - Contigs reversed to run the same way as the others: " << turned.size() << '\n';
    log_stream() << "  - Contigs without a component path node, laid by other contigs: " << contigs.size() - laid << '\n';
    return laid;
}

void GfaGapfill::lay_contigs_by_shared_nodes_(std::vector<LayoutContig>& contigs) {
    // ------------------------------------------------ Index shared nodes ------------------------------------------------
    struct Occurrence {
        uint32_t contig;  // contig index
        uint64_t offset;  // node offset on contig
        uint32_t length;  // node length
    };

    // Only nodes touched by a contig not laid yet can contribute to fallback.
    std::unordered_set<uint64_t> fallback_nodes;
    for (const LayoutContig& contig : contigs) {
        if (contig.laid) continue;
        for (const LayoutAnchor& anchor : contig.anchors) {
            fallback_nodes.insert((static_cast<uint64_t>(contig.component) << 32) | anchor.segment);
        }
    }

    //  Input: contig -> node
    // Output:   node -> contig
    std::unordered_map<uint64_t, std::vector<Occurrence>> occurrences;
    occurrences.reserve(fallback_nodes.size());
    for (uint32_t i = 0; i < contigs.size(); ++i) {
        for (const auto& anchor : contigs[i].anchors) {
            const uint64_t key = (static_cast<uint64_t>(contigs[i].component) << 32) | anchor.segment;
            if (!fallback_nodes.count(key)) continue;
            occurrences[key].push_back({i, anchor.offset, anchor.length});
        }
    }

    // ------------------------------------------------ Build contig relations ------------------------------------------------
    std::unordered_map<uint64_t, PlotRelation> relation_map;
    for (const auto& item : occurrences) {
        const auto& found = item.second;
        for (size_t i = 0; i < found.size(); ++i) {
            for (size_t j = i + 1; j < found.size(); ++j) {
                if (found[i].contig == found[j].contig) continue;
                uint32_t a = found[i].contig, b = found[j].contig;
                if (contigs[a].laid && contigs[b].laid) continue;
                uint64_t ao = found[i].offset, bo = found[j].offset;
                if (a > b) { std::swap(a, b); std::swap(ao, bo); }
                const uint64_t key = (static_cast<uint64_t>(a) << 32) | b;  // key = (contig_a << 32) | contig_b
                PlotRelation& relation = relation_map[key];
                relation.a = a;
                relation.b = b;
                relation.shared_bp += std::min(found[i].length, found[j].length);
                relation.anchors.emplace_back(ao, bo);
            }
        }
    }

    // ------------------------------------------------ Build adjacency list ------------------------------------------------
    std::vector<PlotRelation> relations;
    relations.reserve(relation_map.size());
    for (auto& item : relation_map) relations.push_back(std::move(item.second));
    std::vector<std::vector<uint32_t>> adjacency(contigs.size());
    for (uint32_t i = 0; i < relations.size(); ++i) {
        adjacency[relations[i].a].push_back(i);
        adjacency[relations[i].b].push_back(i);
    }

    // ------------------------------------------------ Lay each graph component ------------------------------------------------
    std::map<uint32_t, std::vector<uint32_t>> components;
    for (uint32_t i = 0; i < contigs.size(); ++i) components[contigs[i].component].push_back(i);
    std::vector<uint8_t> laid(contigs.size(), 0);
    for (uint32_t i = 0; i < contigs.size(); ++i) laid[i] = contigs[i].laid;

    using QueueItem = std::tuple<uint64_t, uint32_t, uint32_t, uint32_t>;  // (shared_bp, relation_id, from, to)

    for (const auto& component : components) {
        int64_t cursor = 0;
        size_t remaining = 0;
        bool backbone_seeded = false;
        for (uint32_t index : component.second) {
            if (laid[index]) {
                backbone_seeded = true;
                cursor = std::max(cursor, contigs[index].start + static_cast<int64_t>(contigs[index].bp));
            } else {
                ++remaining;
            }
        }

        // ------------------------------------------------ Expand from all contigs laid on backbones ------------------------------------------------
        std::priority_queue<QueueItem> queue;
        auto queue_from = [&](uint32_t from) {
            for (uint32_t relation : adjacency[from]) {
                const PlotRelation& edge = relations[relation];
                const uint32_t to = edge.a == from ? edge.b : edge.a;
                if (!laid[to]) queue.emplace(edge.shared_bp, relation, from, to);
            }
        };
        auto expand = [&]() {
            while (!queue.empty()) {
                const auto [weight, relation_id, from, to] = queue.top();
                queue.pop();
                (void)weight;
                if (!laid[from] || laid[to]) continue;
                const PlotRelation& relation = relations[relation_id];
                std::vector<int64_t> forward, reverse;
                forward.reserve(relation.anchors.size());
                reverse.reserve(relation.anchors.size());
                for (const auto& anchor : relation.anchors) {
                    const uint64_t from_offset = relation.a == from ? anchor.first : anchor.second;
                    const uint64_t to_offset = relation.a == to ? anchor.first : anchor.second;
                    const LayoutContig& source = contigs[from];
                    const int64_t global = source.start + static_cast<int64_t>(
                        source.reverse ? source.bp - from_offset : from_offset
                    );
                    forward.push_back(global - static_cast<int64_t>(to_offset));
                    reverse.push_back(global - static_cast<int64_t>(contigs[to].bp - to_offset));
                }
                const int64_t forward_start = layout_median(forward);
                const int64_t reverse_start = layout_median(reverse);
                contigs[to].reverse = layout_deviation(reverse, reverse_start) <
                    layout_deviation(forward, forward_start);
                contigs[to].start = contigs[to].reverse ? reverse_start : forward_start;
                contigs[to].laid = true;
                laid[to] = 1;
                --remaining;
                queue_from(to);
            }
        };

        if (backbone_seeded) {
            for (uint32_t index : component.second) {
                if (laid[index]) queue_from(index);
            }
            expand();
        } else {
            cursor = 0;
        }

        bool have_layout = backbone_seeded;
        while (remaining > 0) {
            if (have_layout) {
                int64_t end = cursor;
                for (uint32_t index : component.second) {
                    if (laid[index]) end = std::max(
                        end, contigs[index].start + static_cast<int64_t>(contigs[index].bp)
                    );
                }
                cursor = end + std::max<int64_t>(1'000'000, end / 100);
            }

            // ------------------------------------------------ Start a new layout chain ------------------------------------------------
            uint32_t root = UINT32_MAX;
            for (uint32_t index : component.second) {
                if (!laid[index] && (root == UINT32_MAX || contigs[index].bp > contigs[root].bp)) root = index;
            }
            contigs[root].start = cursor;
            contigs[root].reverse = false;
            contigs[root].laid = true;
            laid[root] = 1;
            --remaining;
            queue_from(root);
            expand();
            have_layout = true;
        }

        // Preserve absolute backbone coordinates; normalize reference-free layouts.
        if (!backbone_seeded) {
            int64_t begin = contigs[component.second.front()].start;
            for (uint32_t index : component.second) begin = std::min(begin, contigs[index].start);
            for (uint32_t index : component.second) contigs[index].start -= begin;
        }
    }
}


// ================================================= Shared-node candidate evidence =================================================
std::vector<GfaGapfill::Candidate> GfaGapfill::build_candidates_() const {
    // ------------------------------------------------ Group contigs by sample ------------------------------------------------
    std::map<std::string, std::vector<uint32_t>> fragments_by_sample;  // the targets: a co-assembly only bridges
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (!fragment.eligible || fragment.redundant || is_coassembly_sample(fragment.sample)) continue;
        fragments_by_sample[fragment.sample].push_back(i);
    }

    // ------------------------------------------------ Collect node positions ------------------------------------------------
    std::vector<std::tuple<NodeId, uint32_t, uint32_t>> node_paths;  // (node, contig_id, position_in_fragment)
    size_t path_nodes = 0;
    for (const Fragment& fragment : fragments_) {
        if (!fragment.eligible) continue;
        path_nodes += fragment.vertices.size();
    }
    node_paths.reserve(path_nodes);
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        if (!fragments_[i].eligible) continue;
        for (uint32_t pos = 0; pos < fragments_[i].vertices.size(); ++pos) {
            node_paths.emplace_back(
                fragments_[i].vertices[pos].node(), i, pos
            );
        }
    }
    std::sort(node_paths.begin(), node_paths.end());

    // ------------------------------------------------ Build overlap index ------------------------------------------------
    OverlapIndex overlaps(fragments_.size());
    for (size_t begin = 0; begin < node_paths.size();) {
        size_t end = begin + 1;
        while (end < node_paths.size() && std::get<0>(node_paths[end]) == std::get<0>(node_paths[begin])) {
            ++end;
        }
        const NodeId sid = std::get<0>(node_paths[begin]);
        for (size_t i = begin; i < end; ++i) {
            for (size_t j = i + 1; j < end; ++j) {
                const uint32_t a = std::get<1>(node_paths[i]);
                const uint32_t b = std::get<1>(node_paths[j]);
                const uint32_t a_pos = std::get<2>(node_paths[i]);
                const uint32_t b_pos = std::get<2>(node_paths[j]);
                PathOverlap& ab = overlaps[a][b];
                PathOverlap& ba = overlaps[b][a];
                ab.bp += nodes_[sid].length;
                ba.bp += nodes_[sid].length;
                ++ab.nodes;
                ++ba.nodes;
                ab.a_begin = std::min(ab.a_begin, a_pos);
                ab.a_end = std::max(ab.a_end, a_pos);
                ab.b_begin = std::min(ab.b_begin, b_pos);
                ab.b_end = std::max(ab.b_end, b_pos);
                ba.a_begin = std::min(ba.a_begin, b_pos);
                ba.a_end = std::max(ba.a_end, b_pos);
                ba.b_begin = std::min(ba.b_begin, a_pos);
                ba.b_end = std::max(ba.b_end, a_pos);
            }
        }
        begin = end;
    }
    std::vector<std::tuple<NodeId, uint32_t, uint32_t>>().swap(node_paths);

    // ------------------------------------------------ Dump overlap details ------------------------------------------------
    if (DEBUG_ENABLED) {
        const GfaGapfillBoundary boundary(*this);
        for (uint32_t a = 0; a < overlaps.size(); ++a) {
            for (const auto& item : overlaps[a]) {
                const uint32_t b = item.first;
                if (a >= b) continue;
                const OverlapSupport support = overlap_support_(fragments_[a], fragments_[b], item.second);
                const PathOverlap& overlap = item.second;
                const Boundary left_boundary = boundary.inspect(
                    a, overlap.a_begin, b, overlap.b_begin,
                    false
                );
                const Boundary right_boundary = boundary.inspect(
                    a, overlap.a_end, b, overlap.b_end,
                    true
                );
                const GfaGapfillDebugger::BoundarySupport left_support_debug{
                    left_boundary.phase.similarity,
                    left_boundary.phase.target_bp,
                    left_boundary.phase.bridge_bp
                };
                const GfaGapfillDebugger::BoundarySupport right_support_debug{
                    right_boundary.phase.similarity,
                    right_boundary.phase.target_bp,
                    right_boundary.phase.bridge_bp
                };
                GfaGapfillDebugger::overlap(
                    paths_[fragments_[a].path_id].name,
                    paths_[fragments_[b].path_id].name,
                    support.shared_bp, support.overlap_bp,
                    support.similarity,
                    fragments_[a].length == 0 ? 0.0 : static_cast<double>(support.shared_bp) / fragments_[a].length,
                    fragments_[b].length == 0 ? 0.0 : static_cast<double>(support.shared_bp) / fragments_[b].length,
                    left_support_debug, right_support_debug
                );
            }
        }
    }

    // ------------------------------------------------ Build sample groups ------------------------------------------------
    std::vector<std::vector<uint32_t>> sample_groups;
    sample_groups.reserve(fragments_by_sample.size());
    for (auto& item : fragments_by_sample) sample_groups.push_back(std::move(item.second));

    // ------------------------------------------------ Search samples in parallel ------------------------------------------------
    log_stream() << "Finding contigs that span each gap, sample by sample ...\n";
    ThreadPool pool(params_.threads);
    std::vector<std::future<CandidateBatch>> futures;
    futures.reserve(sample_groups.size());
    ProgressTracker progress(sample_groups.size());

    for (size_t sample_id = 0; sample_id < sample_groups.size(); ++sample_id) {
        futures.emplace_back(pool.submit([&, sample_id] {
            CandidateBatch batch = build_sample_candidates_(
                sample_groups[sample_id], overlaps
            );
            progress.hit();
            return batch;
        }));
    }

    // ------------------------------------------------ Merge sample results ------------------------------------------------
    std::vector<Candidate> candidates;
    std::vector<CandidateBatch> results(futures.size());
    for (size_t i = 0; i < futures.size(); ++i) {
        results[i] = futures[i].get();
    }
    progress.finish();
    pool.stop();

    for (size_t i = 0; i < results.size(); ++i) {
        CandidateBatch& batch = results[i];
        const std::string& sample = fragments_[sample_groups[i].front()].sample;
        GfaGapfillDebugger::search(
            sample, sample_groups[i].size(), batch.tested, batch.low_support,
            batch.wrong_group, batch.anchor_failed,
            batch.candidates.size()
        );
        candidates.insert(
            candidates.end(),
            std::make_move_iterator(batch.candidates.begin()),
            std::make_move_iterator(batch.candidates.end())
        );
    }

    log_stream() << "  - Possible gap fills: " << std::count_if(candidates.begin(), candidates.end(), [](const Candidate& candidate) { return !candidate.scaffold && candidate.status != Candidate::LOW_PHASE; }) << "\n\n";
    return candidates;
}

GfaGapfill::CandidateBatch GfaGapfill::build_sample_candidates_(
    const std::vector<uint32_t>& sample_fragments,
    const OverlapIndex& overlaps
) const {
    // ------------------------------------------------ Prepare sample search ------------------------------------------------
    CandidateBatch batch;
    const GfaGapfillBoundary boundary(*this);

    // ------------------------------------------------ Try each left contig ------------------------------------------------
    for (uint32_t left_id : sample_fragments) {
        const Fragment& left = fragments_[left_id];
        if (left.length < params_.min_contig) continue;
        const bool target_part_phase = part_phase_.count(left.sample);
        const size_t first_candidate = batch.candidates.size();

        // ------------------------------------------------ Find bridge and right contigs ------------------------------------------------
        // Keep all bridge paths for each right contig.
        /*
         S.left -> T.bridge1 -> S.right
         S.left -> T.bridge2 -> S.right
         S.left -> U.bridge3 -> S.right
        */
        std::map<uint32_t, std::vector<Candidate>> evidence_by_right;
        // Enumerate bridge paths that connect this left contig to a later contig.
        for (const auto& bridge_item : overlaps[left_id]) {
            const uint32_t bridge_id = bridge_item.first;
            const Fragment& bridge = fragments_[bridge_id];
            if (bridge.sample == left.sample) continue;
            const bool coassembled = is_coassembly_sample(bridge.sample);  // a co-assembled contig may bridge a gap of any size

            if (target_part_phase && !part_phase_.count(bridge.sample)) continue;  // a --part_phase gap takes only another --part_phase sample's contig, phased along its length
            if (left.trio_parent && bridge.trio_parent != left.trio_parent) continue;

            // The left side must share enough nodes with the bridge.
            const OverlapSupport left_support = overlap_support_(
                left, bridge, bridge_item.second
            );
            if (left_support.shared_bp < params_.min_shared) {
                ++batch.low_support;
                continue;
            }

            // Find the right contig through this bridge.
            for (const auto& right_item : overlaps[bridge_id]) {
                const uint32_t right_id = right_item.first;
                const Fragment& right = fragments_[right_id];
                ++batch.tested;

                // Left and right must belong to the same target path group.
                if (right_id == left_id || right.sample != left.sample || right.component != left.component ||
                    !ordered_pair_(left, right, coassembled)) {
                    ++batch.wrong_group;
                    continue;
                }
                if (!target_part_phase && right.hap != left.hap) {
                    ++batch.wrong_group;
                    continue;
                }
                if (skips_backbone_(left_id, right_id, {})) {
                    ++batch.wrong_group;
                    continue;
                }

                // The bridge must cover the left-to-right layout range.
                if (bridge.layout_start > left.layout_end() || bridge.layout_end() < right.layout_start) {
                    ++batch.wrong_group;
                    continue;
                }

                // The right side must also have enough shared nodes.
                const OverlapSupport right_support = overlap_support_(
                    bridge, right, right_item.second
                );
                if (right_support.shared_bp < params_.min_shared) {
                    ++batch.low_support;
                    continue;
                }

                // ------------------------------------------------ Build one candidate ------------------------------------------------
                // Save this possible left -> bridge -> right connection.
                Candidate candidate;
                candidate.left = left_id;
                candidate.right = right_id;
                candidate.bridge = bridge_id;
                candidate.coassembled = coassembled;
                const int64_t target_gap = right.layout_start - left.layout_end();
                candidate.target_overlaps = target_gap < 0;
                candidate.target_distance = static_cast<uint64_t>(target_gap < 0 ? -target_gap : target_gap);
                candidate.left_shared = left_support.shared_bp;
                candidate.right_shared = right_support.shared_bp;
                // Boundary fixes the trusted shared nodes used by the later graph walk.
                if (!boundary.prepare(left_id, right_id, bridge_id, candidate.left_boundary, candidate.right_boundary)) {
                    ++batch.anchor_failed;
                    continue;
                }
                // 2025-09-21 (v0.1.3-r34)
                const uint64_t fill_bp = candidate.right_boundary.bridge_cut_bp - candidate.left_boundary.bridge_cut_bp;
                const bool over_gap = !coassembled && fill_bp > params_.max_gap;
                candidate.over_limits = left.length - candidate.left_boundary.target_cut_bp > params_.max_discard || candidate.right_boundary.target_cut_bp > params_.max_discard || over_gap;
                candidate.scaffold = params_.scaffold_n > 0 && !target_part_phase && candidate.over_limits && !over_gap;  // a scaffold join where its pair allows one
                batch.wrong_group += candidate.over_limits;
                evidence_by_right[right_id].push_back(candidate);
            }
        }

        // ------------------------------------------------ Compare bridge haplotypes ------------------------------------------------
        for (auto& item : evidence_by_right) {
            std::sort(item.second.begin(), item.second.end(), [&](const Candidate& a, const Candidate& b) {
                const Fragment& ab = fragments_[a.bridge];
                const Fragment& bb = fragments_[b.bridge];
                return std::tie(ab.sample, ab.hap, a.bridge) < std::tie(bb.sample, bb.hap, b.bridge);
            });

            // check if the left and right contigs are spanned by a homologous contig in this sample
            const bool homolog_span = homolog_spans_(left_id, item.first, overlaps);

            // Keep the strongest spanning contig for each bridge haplotype.
            std::map<std::string, std::array<size_t, 2>> best_phase;
            for (size_t i = 0; i < item.second.size(); ++i) {
                const Candidate& candidate = item.second[i];
                const Fragment& bridge = fragments_[candidate.bridge];
                if (bridge.hap == 0 || bridge.hap > 2) continue;
                auto inserted = best_phase.emplace(
                    bridge.sample, std::array<size_t, 2>{{SIZE_MAX, SIZE_MAX}}
                );
                size_t& best = inserted.first->second[bridge.hap - 1];
                if (best == SIZE_MAX || raw_phase_score_(candidate) > raw_phase_score_(item.second[best])) {
                    best = i;
                }
            }

            for (Candidate& candidate : item.second) {
                const Fragment& bridge = fragments_[candidate.bridge];
                candidate.phase_score = 0.5;
                if (bridge.hap > 0 && bridge.hap <= 2) {
                    const size_t alternative_id = best_phase.at(bridge.sample)[2 - bridge.hap];
                    if (alternative_id != SIZE_MAX) {
                        const Candidate& alternative = item.second[alternative_id];
                        const double phase[2] = {
                            candidate.left_boundary.phase.similarity,
                            candidate.right_boundary.phase.similarity
                        };
                        const double other[2] = {
                            alternative.left_boundary.phase.similarity,
                            alternative.right_boundary.phase.similarity
                        };
                        double relative = 1.0;
                        uint32_t compared = 0;
                        for (uint32_t side = 0; side < 2; ++side) {
                            if (phase[side] < 0.0 || other[side] < 0.0) continue;
                            const double total = phase[side] + other[side];
                            relative *= total > 0.0 ? phase[side] / total : 0.5;
                            ++compared;
                        }
                        if (compared > 0) {
                            candidate.phase_score = std::pow(relative, 1.0 / compared);
                        }
                    }
                }
            }

            // ------------------------------------------------ Keep the required spanning evidence and the scaffold joins ------------------------------------------------
            const bool pair_scaffold = !overlaps[left_id].count(item.first) && std::none_of(item.second.begin(), item.second.end(), [&](const Candidate& candidate) {  // no bridge fills the gap, none shows the two contigs overlap
                return !candidate.over_limits || candidate.target_overlaps ||
                    candidate.right_boundary.bridge_cut_bp - candidate.left_boundary.bridge_cut_bp < left.length - candidate.left_boundary.target_cut_bp + candidate.right_boundary.target_cut_bp;
            });
            for (Candidate& candidate : item.second) {
                candidate.homolog_span = homolog_span;
                candidate.scaffold = candidate.scaffold && pair_scaffold;
                if (!candidate.scaffold) continue;
                candidate.left_boundary.target_pos = static_cast<uint32_t>(left.vertices.size() - 1);  // both contigs stay whole
                candidate.left_boundary.target_cut_bp = left.length;
                candidate.right_boundary.target_pos = 0;
                candidate.right_boundary.target_cut_bp = 0;
            }
            // ------------------------------------------------ --part_phase: the phase-site share of each bridge at its weaker end, also over the limits ------------------------------------------------
            const bool haploid = male_samples_.count(left.sample) && left.sexchr != 0 && left.sexchr == fragments_[item.first].sexchr;  // a male's chrX or chrY: one haplotype, phase_prob 1
            const bool phase_checked = target_part_phase && !haploid;
            const size_t guides = phase_checked ? count_phase_guides_(left_id, item.first, item.second, overlaps, boundary) : 0;
            std::erase_if(item.second, [](const Candidate& candidate) { return candidate.over_limits && !candidate.scaffold; });

            // The best bridge, and the best co-assembled one in case the walk of a sample bridge fails; --part_phase: one passing --phase_prob first
            const auto better = [&](const Candidate& a, const Candidate& b) {  // phase_prob is 1 where not counted
                const bool a_passes = a.phase_prob >= params_.phase_prob, b_passes = b.phase_prob >= params_.phase_prob;
                return a_passes != b_passes ? a_passes : candidate_better_(a, b);
            };
            std::array<size_t, 2> best{SIZE_MAX, SIZE_MAX};
            for (size_t i = 0; i < item.second.size(); ++i) {
                size_t& kept = best[item.second[i].coassembled];
                if (kept == SIZE_MAX || better(item.second[i], item.second[kept])) kept = i;
            }
            for (const size_t i : best) {
                if (i == SIZE_MAX) continue;
                Candidate& candidate = item.second[i];
                if (phase_checked && (candidate.phase_prob < params_.phase_prob || guides < params_.phase_guides)) candidate.status = Candidate::LOW_PHASE;
                batch.candidates.push_back(std::move(candidate));
            }
        }

        // ------------------------------------------------ --part_phase: no join past a contig the left one may join ------------------------------------------------
        if (target_part_phase) {
            std::vector<uint32_t> joinable;  // the right contigs not LOW_PHASE, ascending as evidence_by_right
            for (size_t i = first_candidate; i < batch.candidates.size(); ++i) {
                if (batch.candidates[i].status != Candidate::LOW_PHASE) joinable.push_back(batch.candidates[i].right);
            }
            batch.candidates.erase(std::remove_if(batch.candidates.begin() + first_candidate, batch.candidates.end(), [&](const Candidate& candidate) {
                return skips_backbone_(left_id, candidate.right, joinable);
            }), batch.candidates.end());
        }
    }
    return batch;
}

// --part_phase: the phase sites and the phase_prob of each bridge of a contig pair; returns how many samples have a bridge that passes --phase_prob
size_t GfaGapfill::count_phase_guides_(
    uint32_t left_id,
    uint32_t right_id,
    std::vector<Candidate>& candidates,
    const OverlapIndex& overlaps,
    const GfaGapfillBoundary& boundary
) const {
    const Fragment& left = fragments_[left_id];
    const auto others = [&](uint32_t contig, const std::string& sample, uint32_t except) {  // the other contigs of a sample over a contig, of at least --min_contig
        std::vector<uint32_t> ids;
        for (const auto& [id, overlap] : overlaps[contig]) {
            if (id != except && fragments_[id].sample == sample && fragments_[id].length >= params_.min_contig) ids.push_back(id);
        }
        return ids;
    };
    const std::vector<uint32_t> left_others = others(left_id, left.sample, right_id), right_others = others(right_id, left.sample, left_id);
    std::set<std::string> guides;  // samples with a bridge that passes --phase_prob
    for (Candidate& candidate : candidates) {
        const std::string& bridge_sample = fragments_[candidate.bridge].sample;
        GfaGapfillBoundary::PhaseSupport& left_phase = candidate.left_boundary.phase;
        GfaGapfillBoundary::PhaseSupport& right_phase = candidate.right_boundary.phase;
        boundary.count_phase_sites(left_id, candidate.left_boundary.target_pos, candidate.bridge, overlaps[left_id].at(candidate.bridge).a_begin, left_others, others(left_id, bridge_sample, candidate.bridge), true, left_phase);
        boundary.count_phase_sites(right_id, candidate.right_boundary.target_pos, candidate.bridge, overlaps[right_id].at(candidate.bridge).a_end, right_others, others(right_id, bridge_sample, candidate.bridge), false, right_phase);
        candidate.phase_prob = std::min(left_phase.share(), right_phase.share());
        if (candidate.phase_prob >= params_.phase_prob) guides.insert(bridge_sample);
        GfaGapfillDebugger::phase_sites(paths_[left.path_id].name, paths_[fragments_[right_id].path_id].name, paths_[fragments_[candidate.bridge].path_id].name, left_phase.same_sites, left_phase.opposite_sites, left_phase.sites_bp, right_phase.same_sites, right_phase.opposite_sites, right_phase.sites_bp, candidate.phase_prob);
    }
    return guides.size();
}

// --part_phase: the phase_prob of a join as the tsv shows it, cut, not rounded, to 2 decimals; "." where no phase site was counted (other samples, a male's chrX or chrY)
std::string GfaGapfill::format_phase_prob_(const Candidate& candidate) {
    const GfaGapfillBoundary::PhaseSupport& left = candidate.left_boundary.phase;
    const GfaGapfillBoundary::PhaseSupport& right = candidate.right_boundary.phase;
    if (left.sites() == 0 && right.sites() == 0) return ".";
    const auto hundredths = [](const GfaGapfillBoundary::PhaseSupport& phase) { return phase.sites() == 0 ? uint64_t{0} : uint64_t{phase.same_sites} * 100 / phase.sites(); };
    const uint64_t weaker = std::min(hundredths(left), hundredths(right));
    std::ostringstream out;
    out << weaker / 100 << '.' << std::setw(2) << std::setfill('0') << weaker % 100;
    return out.str();
}

bool GfaGapfill::ordered_pair_(
    const Fragment& left,
    const Fragment& right,
    bool any_gap
) const {
    if (left.sample != right.sample || left.component != right.component || left.length < params_.min_contig || right.length < params_.min_contig) return false;
    if (left.layout_start > right.layout_start) return false;
    const int64_t left_end = left.layout_end();
    if (right.layout_start >= left_end) {
        return any_gap || static_cast<uint64_t>(right.layout_start - left_end) <= params_.max_gap;
    }
    const uint64_t overlap = static_cast<uint64_t>(std::min(left_end, right.layout_end()) - right.layout_start);
    const double fraction = static_cast<double>(overlap) / std::min(left.length, right.length);
    return fraction <= params_.max_overlap;
}

// Whether a contig of the sample in the open gap must be joined first: one of the haplotype both contigs have, or one in joinable (ascending: the --part_phase contigs the left one may join)
bool GfaGapfill::skips_backbone_(uint32_t left_id, uint32_t right_id, const std::vector<uint32_t>& joinable) const {
    const Fragment& left = fragments_[left_id];
    const Fragment& right = fragments_[right_id];
    if (left.hap < 1 || left.hap > 2) return false;

    const int64_t gap_begin = left.layout_end();
    const int64_t gap_end = right.layout_start;
    if (gap_begin >= gap_end) return false;

    // fragments_ is already sorted by sample, component and layout. A long
    // contig that occupies the open gap must be connected first. Contigs
    // nested inside either endpoint do not block this connection.
    const uint32_t begin = std::min(left_id, right_id) + 1;
    const uint32_t end = std::max(left_id, right_id);
    for (uint32_t id = begin; id < end; ++id) {
        const Fragment& middle = fragments_[id];
        if (middle.sample != left.sample || middle.component != left.component ||
            middle.length < params_.min_contig || !middle.eligible || middle.redundant) continue;
        if ((middle.hap != left.hap || right.hap != left.hap) && !std::binary_search(joinable.begin(), joinable.end(), id)) continue;
        if (std::max(gap_begin, middle.layout_start) < std::min(gap_end, middle.layout_end())) return true;
    }
    return false;
}

GfaGapfill::OverlapSupport GfaGapfill::overlap_support_(
    const Fragment& a,
    const Fragment& b,
    const PathOverlap& overlap
) const {
    OverlapSupport support;
    if (overlap.nodes == 0) return support;

    const auto path_region = [](const Fragment& fragment, uint32_t beg, uint32_t end) {
        if (beg > end || end >= fragment.vertices.size()) return std::pair<uint32_t, uint64_t>{0, 0};
        return std::pair<uint32_t, uint64_t>{
            end - beg + 1,
            fragment.path_bp[end + 1] - fragment.path_bp[beg]
        };
    };

    const auto a_region = path_region(a, overlap.a_begin, overlap.a_end);
    const auto b_region = path_region(b, overlap.b_begin, overlap.b_end);
    const uint32_t total_nodes = a_region.first + b_region.first;
    if (total_nodes < overlap.nodes) return support;

    support.shared_bp = overlap.bp;
    support.overlap_bp = std::min(a_region.second, b_region.second);
    support.similarity = support.overlap_bp == 0 ? 0.0 : std::min(1.0, static_cast<double>(support.shared_bp) / support.overlap_bp);
    return support;
}

bool GfaGapfill::homolog_spans_(
    uint32_t left_id,
    uint32_t right_id,
    const OverlapIndex& overlaps
) const {
    const Fragment& left = fragments_[left_id];
    const Fragment& right = fragments_[right_id];
    const GfaGapfillBoundary boundary(*this);
    for (const auto& item : overlaps[left_id]) {
        const uint32_t bridge_id = item.first;
        const Fragment& bridge = fragments_[bridge_id];
        if (bridge.sample != left.sample || (part_phase_.count(left.sample) ? bridge_id == right_id : bridge.hap == left.hap) || bridge.component != left.component) continue;  // --part_phase: any other contig of the sample

        const auto right_it = overlaps[bridge_id].find(right_id);
        if (right_it == overlaps[bridge_id].end()) continue;
        const OverlapSupport left_support = overlap_support_(left, bridge, item.second);
        const OverlapSupport right_support = overlap_support_(bridge, right, right_it->second);
        if (left_support.shared_bp < params_.min_shared || right_support.shared_bp < params_.min_shared || left_support.similarity < params_.span_sim || right_support.similarity < params_.span_sim) continue;

        if (bridge.layout_start > left.layout_end() || bridge.layout_end() < right.layout_start) continue;
        if (!boundary.spans(left_id, right_id, bridge_id)) continue;
        return true;
    }
    return false;
}

double GfaGapfill::raw_phase_score_(const Candidate& candidate) {
    const double left = candidate.left_boundary.phase.similarity;
    const double right = candidate.right_boundary.phase.similarity;
    if (left >= 0.0 && right >= 0.0) return std::sqrt(left * right);
    return -1.0;
}


// ================================================= Candidate selection =================================================
// The chosen gap fills with their walks, chosen again without those that found none; the chosen scaffold joins go to scaffold_joins_
std::vector<GfaGapfill::Candidate> GfaGapfill::select_and_walk_(
    std::vector<Candidate>& candidates
) {
    // Candidate indexes stay stable throughout selection and graph walking.
    std::vector<size_t> fill_ids, scaffold_ids;
    size_t failed = 0;
    do {
        fill_ids.clear();
        scaffold_ids.clear();
        for (size_t id : select_candidates_(candidates)) (candidates[id].scaffold ? scaffold_ids : fill_ids).push_back(id);
        failed = resolve_fill_paths_(candidates, fill_ids);
        if (failed) {
            log_stream() << "Choosing the gap fills again without the " << failed << " that found no walk ...\n\n";
        }
    } while (failed);

    for (size_t id : scaffold_ids) scaffold_joins_.emplace(candidates[id].left, candidates[id]);
    std::vector<Candidate> selected;
    selected.reserve(fill_ids.size());
    for (size_t id : fill_ids) selected.push_back(candidates[id]);
    return selected;
}

std::vector<size_t> GfaGapfill::select_candidates_(
    std::vector<Candidate>& candidates
) {
    log_stream() << "Choosing the best fill for each gap ...\n";

    std::vector<size_t> pending;
    for (size_t id = 0; id < candidates.size(); ++id) {
        Candidate& candidate = candidates[id];
        candidate.fill.reset();
        if (candidate.status != Candidate::NO_PATH && candidate.status != Candidate::LOW_PHASE) {
            candidate.status = Candidate::PENDING;
        }
        if (candidate.status == Candidate::PENDING) pending.push_back(id);
    }

    // ------------------------------------------------ Sort connections ------------------------------------------------
    std::sort(pending.begin(), pending.end(), [&](size_t a, size_t b) {
        const Candidate& ac = candidates[a];
        const Candidate& bc = candidates[b];
        const Fragment& af = fragments_[ac.left];
        const Fragment& bf = fragments_[bc.left];
        if (af.sample != bf.sample) return af.sample < bf.sample;
        if (af.component != bf.component) return af.component < bf.component;
        if (ac.scaffold != bc.scaffold) return bc.scaffold;  // fills take the contig ends first
        return connection_better_(ac, bc);
    });

    // ------------------------------------------------ Prepare selection state ------------------------------------------------
    std::vector<size_t> selected;
    // Track used contig ends and connected components.
    std::vector<size_t> incoming(fragments_.size(), SIZE_MAX), outgoing(fragments_.size(), SIZE_MAX);
    DisjointSet sets(fragments_.size());

    // ------------------------------------------------ Check each connection ------------------------------------------------
    for (const size_t id : pending) {
        Candidate& edge = candidates[id];
        const Fragment& left = fragments_[edge.left];
        const Fragment& right = fragments_[edge.right];
        Candidate::Status rejected = Candidate::PENDING;
        const char* decision = "keep";
        if (edge.target_overlaps && static_cast<double>(edge.target_distance) /
                std::min(left.length, right.length) > params_.max_overlap) {
            rejected = Candidate::COORDINATE_CONFLICT;
            decision = "drop:long-overlap";
        } else if (outgoing[edge.left] != SIZE_MAX || incoming[edge.right] != SIZE_MAX) {
            rejected = Candidate::USED_END;
            decision = "drop:used-end";
        } else {
            const uint32_t left_entry = incoming[edge.left] == SIZE_MAX ? 0 :
                candidates[incoming[edge.left]].right_boundary.target_pos;
            const uint32_t right_exit = outgoing[edge.right] == SIZE_MAX ?
                static_cast<uint32_t>(right.vertices.size() - 1) :
                candidates[outgoing[edge.right]].left_boundary.target_pos;
            if (left_entry > edge.left_boundary.target_pos ||
                edge.right_boundary.target_pos > right_exit) {
                rejected = Candidate::COORDINATE_CONFLICT;
                decision = "drop:coordinate-conflict";
            }
        }

        // Adding the edge must not close a cycle.
        if (rejected == Candidate::PENDING && sets.find(edge.left) == sets.find(edge.right)) {
            rejected = Candidate::CYCLE;
            decision = "drop:cycle";
        }

        if (rejected != Candidate::PENDING) {
            edge.status = rejected;
        } else {
            edge.status = Candidate::KEPT;
            selected.push_back(id);
            outgoing[edge.left] = id;
            incoming[edge.right] = id;
            sets.join(edge.left, edge.right);
        }
        GfaGapfillDebugger::selection(
            paths_[left.path_id].name,
            paths_[right.path_id].name,
            paths_[fragments_[edge.bridge].path_id].name,
            decision
        );
    }

    const size_t fills = std::count_if(selected.begin(), selected.end(), [&](size_t id) { return !candidates[id].scaffold; });
    log_stream() << "  - Gap fills chosen: " << fills << "\n";
    if (params_.scaffold_n > 0) log_stream() << "  - Scaffold joins chosen: " << selected.size() - fills << "\n";
    std::cerr << '\n';
    return selected;
}

bool GfaGapfill::candidate_better_(const Candidate& a, const Candidate& b) {
    if (a.coassembled != b.coassembled) return b.coassembled;  // a sample bridge first: a co-assembly only helps out
    if (a.phase_score != b.phase_score) return a.phase_score > b.phase_score;
    const uint32_t a_phase_boundaries = (a.left_boundary.phase.similarity >= 0.0) + (a.right_boundary.phase.similarity >= 0.0);
    const uint32_t b_phase_boundaries = (b.left_boundary.phase.similarity >= 0.0) + (b.right_boundary.phase.similarity >= 0.0);
    if (a_phase_boundaries != b_phase_boundaries) return a_phase_boundaries > b_phase_boundaries;
    const double a_raw_phase = raw_phase_score_(a);
    const double b_raw_phase = raw_phase_score_(b);
    if (a_raw_phase != b_raw_phase) return a_raw_phase > b_raw_phase;
    const uint64_t as = a.left_shared + a.right_shared;
    const uint64_t bs = b.left_shared + b.right_shared;
    if (as != bs) return as > bs;
    const uint32_t alen = a.right_boundary.bridge_pos - a.left_boundary.bridge_pos;
    const uint32_t blen = b.right_boundary.bridge_pos - b.left_boundary.bridge_pos;
    if (alen != blen) return alen < blen;
    return std::tie(a.left, a.right, a.bridge,
                    a.left_boundary.target_pos, a.right_boundary.target_pos) <
        std::tie(b.left, b.right, b.bridge,
                 b.left_boundary.target_pos, b.right_boundary.target_pos);
}

bool GfaGapfill::connection_better_(const Candidate& a, const Candidate& b) {
    // A complete contig on the other haplotype fixes the target pairing before
    // local gap evidence is used to resolve the remaining ambiguous ends.
    if (a.homolog_span != b.homolog_span) return a.homolog_span;
    if (a.target_overlaps != b.target_overlaps) return !a.target_overlaps;
    if (a.target_distance != b.target_distance) return a.target_distance < b.target_distance;
    return candidate_better_(a, b);
}


// ================================================= Node-level gap filling =================================================
size_t GfaGapfill::resolve_fill_paths_(
    std::vector<Candidate>& candidates,
    std::vector<size_t>& selected
) const {
    log_stream() << "Finding the graph walk through each chosen gap ...\n";

    // ------------------------------------------------ Stable sample order ------------------------------------------------
    std::sort(selected.begin(), selected.end(), [&](size_t a_id, size_t b_id) {
        const Candidate& a = candidates[a_id];
        const Candidate& b = candidates[b_id];
        const Fragment& al = fragments_[a.left];
        const Fragment& bl = fragments_[b.left];
        if (al.sample != bl.sample) return al.sample < bl.sample;
        const uint8_t ah = al.hap == 1 ? 0 : (al.hap == 2 ? 1 : 2);
        const uint8_t bh = bl.hap == 1 ? 0 : (bl.hap == 2 ? 1 : 2);
        if (ah != bh) return ah < bh;
        if (al.component != bl.component) return al.component < bl.component;
        return std::tie(al.layout_start, a.left, a.right, a_id) <
            std::tie(bl.layout_start, b.left, b.right, b_id);
    });

    // ------------------------------------------------ Group work and original haplotype nodes by sample ------------------------------------------------
    struct SampleWork {
        size_t begin{0}, end{0};
        std::vector<uint32_t> fragments;
    };
    std::vector<SampleWork> work;
    std::unordered_map<std::string, size_t> work_by_sample;
    for (size_t begin = 0; begin < selected.size();) {
        const std::string& sample = fragments_[candidates[selected[begin]].left].sample;
        size_t end = begin + 1;
        while (end < selected.size() && fragments_[candidates[selected[end]].left].sample == sample) ++end;
        work_by_sample.emplace(sample, work.size());
        work.push_back({begin, end, {}});
        begin = end;
    }
    for (uint32_t fragment_id = 0; fragment_id < fragments_.size(); ++fragment_id) {
        const Fragment& fragment = fragments_[fragment_id];
        if (fragment.length < params_.min_contig || fragment.hap < 1 || fragment.hap > 2 || part_phase_.count(fragment.sample)) continue;  // a --part_phase sample's fills copy their bridges: none of its contigs blocks a walk
        const auto found = work_by_sample.find(fragment.sample);
        if (found != work_by_sample.end()) work[found->second].fragments.push_back(fragment_id);
    }

    // ------------------------------------------------ Resolve samples in parallel ------------------------------------------------
    size_t resolved = 0;
    if (!work.empty()) {
        ThreadPool pool(std::min<size_t>(params_.threads, work.size()));
        ProgressTracker progress(work.size());
        std::vector<std::future<size_t>> futures;
        futures.reserve(work.size());
        for (size_t work_id = 0; work_id < work.size(); ++work_id) {
            futures.emplace_back(pool.submit([&, work_id] {
                SampleWork& item = work[work_id];
                const size_t count = resolve_sample_fill_paths_(
                    candidates, selected, item.begin, item.end, item.fragments
                );
                progress.hit();
                return count;
            }));
        }
        for (std::future<size_t>& future : futures) resolved += future.get();
        progress.finish();
        pool.stop();
    }

    // ------------------------------------------------ Report resolved walks serially ------------------------------------------------
    for (size_t id : selected) {
        const Candidate& candidate = candidates[id];
        if (!candidate.fill) continue;
        const Fragment& left = fragments_[candidate.left];
        GfaGapfillDebugger::candidate(
            paths_[left.path_id].name,
            paths_[fragments_[candidate.right].path_id].name,
            paths_[fragments_[candidate.bridge].path_id].name,
            left.component,
            candidate.left_boundary.phase.similarity,
            candidate.right_boundary.phase.similarity,
            candidate.left_boundary.phase.target_bp,
            candidate.left_boundary.phase.bridge_bp,
            candidate.right_boundary.phase.target_bp,
            candidate.right_boundary.phase.bridge_bp,
            candidate.homolog_span,
            candidate.phase_score
        );
        std::vector<std::string> walk_vertices;
        if (DEBUG_ENABLED) {
            walk_vertices.reserve(candidate.fill->vertices.size());
            for (Vertex vertex : candidate.fill->vertices) walk_vertices.push_back(vertex_name(vertex));
        }
        GfaGapfillDebugger::node_walk(
            paths_[left.path_id].name,
            paths_[fragments_[candidate.right].path_id].name,
            paths_[fragments_[candidate.bridge].path_id].name,
            candidate.fill->length,
            candidate.fill->left_cut,
            candidate.fill->right_cut,
            walk_vertices
        );
    }

    const size_t failed = selected.size() - resolved;
    log_stream() << "  - Walks found: " << resolved << '\n';
    log_stream() << "  - Gap fills without a usable walk: " << failed << "\n\n";
    return failed;
}

size_t GfaGapfill::resolve_sample_fill_paths_(
    std::vector<Candidate>& candidates,
    const std::vector<size_t>& selected,
    size_t begin,
    size_t end,
    const std::vector<uint32_t>& sample_fragments
) const {
    // ------------------------------------------------ Haplotype nodes ------------------------------------------------
    std::vector<uint32_t> kept_from(fragments_.size(), 0), kept_to(fragments_.size(), UINT32_MAX);
    for (size_t i = begin; i < end; ++i) {
        const Candidate& candidate = candidates[selected[i]];
        kept_to[candidate.left] = candidate.left_boundary.target_pos;
        kept_from[candidate.right] = candidate.right_boundary.target_pos;
    }
    std::vector<uint8_t> used(nodes_.size(), 0); // bit 0: hap1, bit 1: hap2
    for (uint32_t fragment_id : sample_fragments) {
        for (Vertex vertex : fragments_[fragment_id].vertices) used[vertex.node()] |= static_cast<uint8_t>(1u << (fragments_[fragment_id].hap - 1));
    }
    std::set<std::pair<uint32_t, uint8_t>> walking;
    const auto start_walks = [&](uint32_t component, uint8_t hap) {
        if (!walking.emplace(component, hap).second) return;
        const uint8_t bit = static_cast<uint8_t>(1u << (hap - 1));
        for (uint32_t fragment_id : sample_fragments) {
            if (fragments_[fragment_id].hap != hap || fragments_[fragment_id].component != component) continue;
            for (Vertex vertex : fragments_[fragment_id].vertices) used[vertex.node()] &= static_cast<uint8_t>(~bit);
        }
        for (uint32_t fragment_id : sample_fragments) {
            const Fragment& fragment = fragments_[fragment_id];
            if (fragment.hap != hap || fragment.component != component) continue;
            const uint32_t last = std::min<uint32_t>(kept_to[fragment_id], static_cast<uint32_t>(fragment.vertices.size()) - 1);
            for (uint32_t pos = kept_from[fragment_id]; pos <= last; ++pos) used[fragment.vertices[pos].node()] |= bit;
        }
    };

    const auto add_internal = [](const FillPath& fill, std::vector<uint8_t>& used, uint8_t bit) {
        for (size_t i = 1; i + 1 < fill.vertices.size(); ++i) {
            used[fill.vertices[i].node()] |= bit;
        }
    };
    size_t resolved = 0;

    // ------------------------------------------------ Resolve each connection ------------------------------------------------
    for (size_t i = begin; i < end; ++i) {
        Candidate& candidate = candidates[selected[i]];
        const uint8_t hap = fragments_[candidate.left].hap;
        start_walks(fragments_[candidate.left].component, hap);
        if (!resolve_fill_path_(candidate, used, static_cast<uint8_t>(1u << (2 - hap)))) {
            candidate.status = Candidate::NO_PATH;
            continue;
        }
        add_internal(*candidate.fill, used, static_cast<uint8_t>(1u << (hap - 1)));
        ++resolved;
    }
    return resolved;
}

bool GfaGapfill::resolve_fill_path_(
    Candidate& candidate,
    const std::vector<uint8_t>& soft_blocked,
    uint8_t soft_block_flags
) const {
    const Fragment& left = fragments_[candidate.left];
    const Fragment& right = fragments_[candidate.right];
    const Fragment& bridge = fragments_[candidate.bridge];
    const Vertex source = left.vertices[candidate.left_boundary.target_pos];
    const Vertex sink = right.vertices[candidate.right_boundary.target_pos];
    const bool coassembled = is_coassembly_sample(bridge.sample);  // a co-assembled bridge may cross a gap of any size, and is a source of its walk

    // ------------------------------------------------ Copy a phased bridge: of a trio haplotype, or of another --part_phase sample ------------------------------------------------
    auto fill = std::make_shared<FillPath>();
    fill->copied = (left.trio_parent && full_phase_.count(bridge.sample)) || part_phase_.count(left.sample);
    if (fill->copied) {
        fill->vertices.assign(bridge.vertices.begin() + candidate.left_boundary.bridge_pos, bridge.vertices.begin() + candidate.right_boundary.bridge_pos + 1);
    } else {
        // ------------------------------------------------ Or walk, source-aware ------------------------------------------------
        GfaSourceWalker::Options options;
        const std::string bridge_source = bridge.sample + ".hap" + std::to_string(bridge.hap);
        const auto named_source = source_ids_.find(bridge_source);
        if (named_source != source_ids_.end()) options.preferred_source = named_source->second;
        std::unordered_set<uint32_t> widened;
        if (coassembled && named_source != source_ids_.end()) {
            widened = source_scope_;
            widened.insert(named_source->second);
        }
        const std::unordered_set<uint32_t>& scope = widened.empty() ? source_scope_ : widened;

        // Use the dominant local SN carried by the real spanning bridge. This is
        // robust when P-path sample names and node provenance names are different.
        std::vector<double> bridge_source_weight(sample_names().size(), 0.0);
        for (uint32_t pos = candidate.left_boundary.bridge_pos + 1; pos < candidate.right_boundary.bridge_pos; ++pos) {
            const NodeId segment = bridge.vertices[pos].node();
            std::vector<uint32_t> sources;
            for (uint32_t source_id : node_sample_ids(segment)) {
                if (scope.empty() || scope.count(source_id)) sources.push_back(source_id);
            }
            if (sources.empty()) continue;
            const double share = static_cast<double>(
                bridge.path_bp[pos + 1] - bridge.path_bp[pos]
            ) / sources.size();
            for (uint32_t source_id : sources) bridge_source_weight[source_id] += share;
        }
        for (uint32_t source_id = 0; source_id < bridge_source_weight.size(); ++source_id) {
            if (bridge_source_weight[source_id] > 0.0 && (options.preferred_source == UINT32_MAX || bridge_source_weight[source_id] > bridge_source_weight[options.preferred_source])) {
                options.preferred_source = source_id;
            }
        }
        options.source_scope = scope.empty() ? nullptr : &scope;
        options.transition_sources = &source_transitions_;
        options.soft_blocked = soft_blocked.empty() || left.trio_parent ? nullptr : &soft_blocked;
        options.soft_block_flags = soft_block_flags;
        options.allowed_sources = left.trio_parent ? &source_parents_ : nullptr;
        options.allowed_flags = left.trio_parent;
        options.max_depth = params_.max_depth;
        options.max_bp = coassembled ? UINT64_MAX : params_.max_gap;
        options.max_states = params_.max_states;
        GfaSourceWalker::Result result = GfaSourceWalker(*this).walk(source, sink, options);
        if (!result || result.truncated) return false;
        fill->vertices = std::move(result.vertices);
    }

    // ------------------------------------------------ Build node walk sequence ------------------------------------------------
    for (Vertex vertex : fill->vertices) {
        fill->length += nodes_[vertex.node()].length;
    }
    fill->sequence = get_path_sequence(fill->vertices);
    if (fill->sequence == "*") fill->sequence.clear();

    // Source belongs to the left target; sink belongs to the right target.
    if (source == sink) {
        fill->left_cut = fill->right_cut = fill->length;
    } else {
        fill->left_cut = nodes_[source.node()].length;
        fill->right_cut = fill->length - nodes_[sink.node()].length;
    }
    if (fill->left_cut > fill->right_cut || (!coassembled && fill->right_cut - fill->left_cut > params_.max_gap) || fill->right_cut > fill->length) return false;

    candidate.fill = std::move(fill);
    return true;
}


// ================================================= Misassembly detection and relocation =================================================
void GfaGapfill::mark_used_relocations_(const std::vector<Candidate>& selected) {
    for (const Candidate& candidate : selected) {
        const uint32_t ids[2] = {candidate.left, candidate.right};
        for (uint32_t id : ids) {
            const int32_t relocation = fragments_[id].relocation;
            if (relocation >= 0) relocations_[relocation].used_for_gap = true;
        }
        if (!candidate.fill) continue;
        std::unordered_set<NodeId> fill_segments;
        for (size_t i = 1; i + 1 < candidate.fill->vertices.size(); ++i) {
            fill_segments.insert(candidate.fill->vertices[i].node());
        }
        for (const Fragment& fragment : fragments_) {
            if (fragment.relocation < 0) continue;
            for (Vertex vertex : fragment.vertices) {
                if (fill_segments.count(vertex.node())) {
                    relocations_[fragment.relocation].used_for_gap = true;
                    break;
                }
            }
        }
    }
}


// ================================================= Assign haplotypes =================================================
// Moves the --part_phase contigs the joins put on the other haplotype: a chain with both haplotypes onto the one with more bp, then each chain a moved contig lies over (--max_overlap) onto the other haplotype, and so on
void GfaGapfill::move_part_phase_contigs_(const std::vector<Candidate>& selected) {
    if (part_phase_.empty()) return;
    log_stream() << "Moving the joined --part_phase contigs onto one haplotype ...\n";
    std::vector<uint32_t> next(fragments_.size(), UINT32_MAX);
    std::vector<uint8_t> joined(fragments_.size(), 0);  // the right contig of a join
    for (const Candidate& candidate : selected) {
        next[candidate.left] = candidate.right;
        joined[candidate.right] = 1;
    }
    const auto lies_over = [&](uint32_t a, uint32_t b) {
        const Fragment& x = fragments_[a];
        const Fragment& y = fragments_[b];
        return static_cast<double>(std::min(x.layout_end(), y.layout_end()) - std::max(x.layout_start, y.layout_start)) > params_.max_overlap * std::min(x.length, y.length);
    };

    size_t moved_contigs = 0;
    for (size_t first = 0, last = 0; first < fragments_.size(); first = last) {  // fragments_ runs by sample, component and layout start
        while (last < fragments_.size() && fragments_[last].sample == fragments_[first].sample && fragments_[last].component == fragments_[first].component) ++last;
        if (!part_phase_.count(fragments_[first].sample)) continue;

        // ------------------------------------------------ Chains of the joins, those with both haplotypes by their layout span ------------------------------------------------
        std::vector<std::vector<uint32_t>> chains;
        std::vector<uint32_t> chain_of(last - first, UINT32_MAX);  // fragment - first -> its chain
        std::vector<std::pair<int64_t, uint32_t>> crossing;  // (-span, chain)
        for (uint32_t i = first; i < last; ++i) {
            if (joined[i] || fragments_[i].length < params_.min_contig) continue;  // shorter contigs keep their haplotype
            std::vector<uint32_t>& chain = chains.emplace_back();
            uint8_t haps = 0;
            int64_t end = INT64_MIN;
            for (uint32_t id = i; id != UINT32_MAX; id = next[id]) {
                chain_of[id - first] = static_cast<uint32_t>(chains.size() - 1);
                chain.push_back(id);
                haps |= fragments_[id].hap;
                end = std::max(end, fragments_[id].layout_end());
            }
            if (haps == 3) crossing.emplace_back(fragments_[i].layout_start - end, static_cast<uint32_t>(chains.size() - 1));
        }
        std::sort(crossing.begin(), crossing.end());

        // ------------------------------------------------ Place each crossing chain, then the chains its moved contigs lie over ------------------------------------------------
        std::vector<uint8_t> chain_hap(chains.size(), 0);  // 0: stays as it is
        std::queue<uint32_t> pushed;  // moved contigs, whose overlaps are left to check
        const auto place = [&](uint32_t chain, uint8_t hap) {
            chain_hap[chain] = hap;
            for (uint32_t id : chains[chain]) {
                if (fragments_[id].hap != hap) pushed.push(id);
            }
        };
        int64_t max_length = 0;  // the longest contig in chains: a contig over another starts less than this before it
        for (const std::vector<uint32_t>& chain : chains) {
            for (uint32_t id : chain) max_length = std::max(max_length, static_cast<int64_t>(fragments_[id].length));
        }
        for (const auto& [span, chain] : crossing) {
            if (chain_hap[chain]) continue;
            uint64_t bp[3] = {0, 0, 0};
            for (uint32_t id : chains[chain]) bp[fragments_[id].hap] += fragments_[id].length;
            place(chain, bp[2] > bp[1] ? 2 : 1);
            while (!pushed.empty()) {
                const uint32_t contig = pushed.front();
                pushed.pop();
                const Fragment& moved_contig = fragments_[contig];
                const uint8_t hap = chain_hap[chain_of[contig - first]];
                std::vector<uint32_t> over;  // the chains left to place with a contig of hap over it, found along the layout and placed in chain order
                const auto first_over = std::partition_point(fragments_.begin() + first, fragments_.begin() + last, [&](const Fragment& fragment) { return fragment.layout_start + max_length <= moved_contig.layout_start; });
                for (uint32_t id = static_cast<uint32_t>(first_over - fragments_.begin()); id < last && fragments_[id].layout_start < moved_contig.layout_end(); ++id) {
                    const uint32_t other = chain_of[id - first];
                    if (other != UINT32_MAX && !chain_hap[other] && fragments_[id].hap == hap && lies_over(id, contig)) over.push_back(other);
                }
                std::sort(over.begin(), over.end());
                over.erase(std::unique(over.begin(), over.end()), over.end());
                for (uint32_t other : over) place(other, static_cast<uint8_t>(3 - hap));
            }
        }

        // ------------------------------------------------ Move them ------------------------------------------------
        std::vector<size_t> moved;
        for (uint32_t chain = 0; chain < chains.size(); ++chain) {
            for (uint32_t id : chains[chain]) {
                if (!chain_hap[chain] || fragments_[id].hap == chain_hap[chain]) continue;
                move_contig_(fragments_[id], chain_hap[chain]);
                moved.push_back(id);
            }
        }
        retag_moved_contigs_(first, last, moved);
        moved_contigs += moved.size();
    }
    log_stream() << "  - Contigs moved onto the other haplotype: " << moved_contigs << "\n\n";
}

void GfaGapfill::build_sample_chains_(const std::vector<Candidate>& selected) {
    log_stream() << "Joining the contigs through the filled gaps ...\n\n";

    // ------------------------------------------------ Index selected connections ------------------------------------------------
    std::vector<int32_t> incoming(fragments_.size(), -1), outgoing(fragments_.size(), -1);
    for (size_t i = 0; i < selected.size(); ++i) {
        incoming[selected[i].right] = static_cast<int32_t>(i);
        outgoing[selected[i].left] = static_cast<int32_t>(i);
    }

    // ------------------------------------------------ Build each chain from its first contig ------------------------------------------------
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (incoming[i] >= 0 || !fragment.eligible || fragment.redundant ||
            fragment.hap == 0 || fragment.hap > 2 || is_coassembly_sample(fragment.sample)) continue;
        Chain chain = build_chain_(i, incoming, outgoing, selected);
        if (!chain.vertices.empty()) {
            sample_chains_[chain.sample][chain.hap - 1].push_back(std::move(chain));
        }
    }

    // ------------------------------------------------ Keep short single fragments ------------------------------------------------
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (fragment.eligible || fragment.relocation >= 0 || fragment.redundant ||
            fragment.vertices.empty() || fragment.hap == 0 || fragment.hap > 2 || is_coassembly_sample(fragment.sample)) continue;
        Chain chain;
        chain.sample = fragment.sample;
        chain.hap = fragment.hap;
        chain.component = fragment.component;
        chain.source_fragments.push_back(i);
        chain.vertices = fragment.vertices;
        chain.parts.push_back({i, UINT32_MAX, 0, fragment.length, false});
        sample_chains_[fragment.sample][fragment.hap - 1].push_back(std::move(chain));
    }
}

GfaGapfill::Chain GfaGapfill::build_chain_(
    uint32_t start,
    const std::vector<int32_t>& incoming,
    const std::vector<int32_t>& outgoing,
    const std::vector<Candidate>& selected
) const {
    Chain chain;
    chain.sample = fragments_[start].sample;
    chain.hap = fragments_[start].hap;
    chain.component = fragments_[start].component;

    uint32_t current = start;

    while (current != UINT32_MAX) {
        const Fragment& fragment = fragments_[current];
        chain.source_fragments.push_back(current);
        const uint32_t begin = incoming[current] < 0 ? 0 : selected[incoming[current]].right_boundary.target_pos;
        const uint32_t end = outgoing[current] < 0 ? static_cast<uint32_t>(fragment.vertices.size() - 1) : selected[outgoing[current]].left_boundary.target_pos;
        const uint64_t begin_bp = incoming[current] < 0 ? 0 : selected[incoming[current]].right_boundary.target_cut_bp;
        const uint64_t end_bp = outgoing[current] < 0 ? fragment.length : selected[outgoing[current]].left_boundary.target_cut_bp;
        if (begin_bp < end_bp) {
            chain.parts.push_back({current, UINT32_MAX, begin_bp, end_bp, false});
        }
        for (uint32_t i = begin; i <= end; ++i) {
            if (!chain.vertices.empty() && chain.vertices.back() == fragment.vertices[i]) continue;
            chain.vertices.push_back(fragment.vertices[i]);
        }
        if (outgoing[current] < 0) break;

        const Candidate& edge = selected[outgoing[current]];
        if (!edge.fill) break;
        const uint32_t gap = static_cast<uint32_t>(chain.gaps.size());
        chain.gaps.push_back(edge);
        chain.parts.push_back({
            UINT32_MAX, gap, edge.fill->left_cut, edge.fill->right_cut, true
        });
        for (size_t i = 1; i + 1 < edge.fill->vertices.size(); ++i) {
            if (!chain.vertices.empty() && chain.vertices.back() == edge.fill->vertices[i]) continue;
            chain.vertices.push_back(edge.fill->vertices[i]);
        }
        current = edge.right;
    }
    return chain;
}


// ================================================= Deduplication =================================================
void GfaGapfill::mark_redundant_fragments_(const std::vector<Candidate>& selected) {
    log_stream() << "Checking contigs covered by filled gaps ...\n";

    // ------------------------------------------------ Group selected gaps ------------------------------------------------
    std::vector<uint8_t> used(fragments_.size(), false);
    using Group = std::tuple<std::string, uint32_t, uint8_t>;  // sample, component, hap
    std::map<Group, std::vector<size_t>> gaps_by_group;
    for (size_t candidate_id = 0; candidate_id < selected.size(); ++candidate_id) {
        const Candidate& candidate = selected[candidate_id];
        used[candidate.left] = true;
        used[candidate.right] = true;
        const Fragment& left = fragments_[candidate.left];
        gaps_by_group[{left.sample, left.component, left.hap}].push_back(candidate_id);
    }

    // ------------------------------------------------ Check unused fragments ------------------------------------------------
    std::vector<std::string> gap_sequences(selected.size());
    size_t redundant = 0;
    uint64_t redundant_bp = 0;
    for (uint32_t fragment_id = 0; fragment_id < fragments_.size(); ++fragment_id) {
        Fragment& fragment = fragments_[fragment_id];
        if (!fragment.eligible || used[fragment_id]) continue;
        const auto group = gaps_by_group.find({fragment.sample, fragment.component, fragment.hap});
        if (group == gaps_by_group.end()) continue;

        // ------------------------------------------------ Check layout coverage ------------------------------------------------
        std::string sequence;
        bool sequence_loaded = false;
        for (size_t candidate_id : group->second) {
            const Candidate& candidate = selected[candidate_id];
            if (!candidate.fill || candidate.fill->left_cut >= candidate.fill->right_cut) continue;
            if (candidate.fill->sequence.empty()) continue;

            const int64_t gap_begin = fragments_[candidate.left].layout_start +
                static_cast<int64_t>(candidate.left_boundary.target_cut_bp);
            const int64_t gap_end = fragments_[candidate.right].layout_start +
                static_cast<int64_t>(candidate.right_boundary.target_cut_bp);
            const int64_t overlap_begin = std::max(fragment.layout_start, gap_begin);
            const int64_t overlap_end = std::min(fragment.layout_end(), gap_end);
            if (overlap_end <= overlap_begin || static_cast<uint64_t>(overlap_end - overlap_begin) * 10 < fragment.length * 8) continue;

            // ------------------------------------------------ Compare covered sequences ------------------------------------------------
            std::string& gap_sequence = gap_sequences[candidate_id];
            if (gap_sequence.empty()) {
                gap_sequence = candidate.fill->sequence.substr(
                    candidate.fill->left_cut,
                    candidate.fill->right_cut - candidate.fill->left_cut
                );
            }
            if (!sequence_loaded) {
                sequence = fragment_sequence_(fragment, 0, static_cast<uint32_t>(fragment.vertices.size()));
                sequence_loaded = true;
            }
            const double similarity = mm2_similarity_(gap_sequence, sequence);
            if (similarity < params_.dedup_sim) continue;

            // ------------------------------------------------ Mark redundant fragment ------------------------------------------------
            fragment.redundant = true;
            ++redundant;
            redundant_bp += fragment.length;
            log_stream() << "  - Covered contig: " << paths_[fragment.path_id].name
                         << " (gap filled from " << paths_[fragments_[candidate.bridge].path_id].name
                         << ", similarity " << std::fixed << std::setprecision(4)
                         << similarity << ")\n";
            break;
        }
    }

    // ------------------------------------------------ Remove redundant chains ------------------------------------------------
    for (auto& sample : sample_chains_) {
        for (auto& haplotype : sample.second) {
            haplotype.erase(
                std::remove_if(haplotype.begin(), haplotype.end(), [&](const Chain& chain) {
                    return chain.source_fragments.size() == 1 &&
                        fragments_[chain.source_fragments.front()].redundant;
                }),
                haplotype.end()
            );
        }
    }
    log_stream() << "  - Redundant contigs removed: " << redundant << " (" << redundant_bp << " bp)\n\n";
}

double GfaGapfill::mm2_similarity_(
    const std::string& reference,
    const std::string& query
) const {
    if (reference.empty() || query.empty()) return -1.0;

    mm_idxopt_t index_options;
    mm_mapopt_t map_options;
    mm_set_opt(nullptr, &index_options, &map_options);
    if (mm_set_opt(mm2_.preset.c_str(), &index_options, &map_options) < 0) return -1.0;
    index_options.k = static_cast<short>(mm2_.k);
    index_options.w = static_cast<short>(mm2_.w);
    map_options.flag |= MM_F_CIGAR | MM_F_EQX;
    map_options.best_n = static_cast<short>(mm2_.best_n);
    map_options.zdrop = mm2_.zdrop;
    map_options.mid_occ_frac = mm2_.min_freq;
    map_options.min_mid_occ = std::min(map_options.min_mid_occ, mm2_.max_occ - 1);
    map_options.max_mid_occ = mm2_.max_occ;
    map_options.mid_occ = 0;

    const char* reference_sequences[1] = {reference.c_str()};
    const char* reference_names[1] = {"gap"};
    const int hpc = (index_options.flag & MM_I_HPC) ? 1 : 0;
    mm_idx_t* index = mm_idx_str(
        index_options.w, index_options.k, hpc, index_options.bucket_bits,
        1, reference_sequences, reference_names
    );
    if (!index) return -1.0;
    mm_mapopt_update(&map_options, index);

    mm_tbuf_t* buffer = mm_tbuf_init();
    if (!buffer) {
        mm_idx_destroy(index);
        return -1.0;
    }
    int count = 0;
    mm_reg1_t* hits = mm_map(
        index, static_cast<int>(query.size()), query.c_str(),
        &count, buffer, &map_options, "unplaced"
    );

    uint32_t best_matches = 0;
    for (int i = 0; i < count; ++i) {
        const mm_reg1_t& hit = hits[i];
        if (!hit.p || hit.rev || hit.parent != hit.id || hit.mapq < mm2_.min_mapq || hit.blen <= 0) continue;
        const double match_ratio = static_cast<double>(hit.mlen) / hit.blen;
        const uint64_t aligned_span = std::max<int64_t>(hit.re - hit.rs, hit.qe - hit.qs);
        const size_t shorter = std::min(reference.size(), query.size());
        const double alignment_ratio = shorter == 0 ? 0.0 : static_cast<double>(aligned_span) / shorter;
        if (match_ratio < mm2_.min_match || alignment_ratio < mm2_.min_ali_ratio) continue;
        best_matches = std::max(best_matches, static_cast<uint32_t>(hit.mlen));
    }
    if (hits) {
        for (int i = 0; i < count; ++i) std::free(hits[i].p);
        std::free(hits);
    }
    mm_tbuf_destroy(buffer);
    mm_idx_destroy(index);

    return std::min(1.0, static_cast<double>(best_matches) / query.size());
}


// ================================================= Select the primary chains =================================================
GfaGapfill::PrimarySelection GfaGapfill::select_primary_chains_() const {
    log_stream() << "Choosing one sample per component for the primary haplotypes ...\n";

    // ------------------------------------------------ Group chains by component and sample ------------------------------------------------
    std::map<uint32_t, std::map<std::string, ChainRefs>> components;  // component -> sample -> haplotype -> chains
    std::unordered_map<const Chain*, uint64_t> chain_lengths;  // Chain pointer -> chain length
    ChainRefs unmapped_misassemblies;
    for (const auto& sample : sample_chains_) {
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain& chain : sample.second[hap]) {
                chain_lengths.emplace(&chain, chain_length_(chain));
                bool unmapped = false;
                for (uint32_t id : chain.source_fragments) {
                    const int32_t relocation = fragments_[id].relocation;
                    if (relocation >= 0 && !relocations_[relocation].used_for_gap && relocations_[relocation].status == "unmapped") {
                        unmapped = true;
                        break;
                    }
                }
                if (unmapped) unmapped_misassemblies[hap].push_back(&chain);
                else components[chain.component][sample.first][hap].push_back(&chain);
            }
        }
    }

    // ------------------------------------------------ Estimate component sizes ------------------------------------------------
    std::map<uint32_t, uint64_t> component_sizes;  // keey = component, value = total base pairs
    for (const auto& component : components) {
        uint64_t component_bp = 0;
        for (const auto& sample : component.second) {
            for (uint8_t hap = 0; hap < 2; ++hap) {
                uint64_t total = 0;
                for (const Chain* chain : sample.second[hap]) {
                    total += chain_lengths.at(chain);
                }
                component_bp = std::max(component_bp, total);
            }
        }
        component_sizes.emplace(component.first, component_bp);
    }

    // ------------------------------------------------ Select the best sample per component ------------------------------------------------
    std::map<uint32_t, ChainRefs> primary_components;  // key = component, value = haplotype -> chains
    for (const auto& component : components) {
        const uint64_t component_bp = component_sizes.at(component.first);

        const ChainRefs* best = nullptr;
        std::string best_sample;
        std::tuple<bool, uint64_t, uint64_t, uint64_t, uint64_t> best_score;  // complete_pair, sum_n50, min_n50, total_bp, contigs
        uint64_t best_n50[2] = {0, 0};
        size_t best_contigs = 0;

        for (const auto& sample : component.second) {
            std::vector<uint64_t> lengths[2];
            uint64_t total = 0;
            size_t contigs = 0;
            for (uint8_t hap = 0; hap < 2; ++hap) {
                lengths[hap].reserve(sample.second[hap].size());
                for (const Chain* chain : sample.second[hap]) {
                    const uint64_t length = chain_lengths.at(chain);
                    lengths[hap].push_back(length);
                    total += length;
                    ++contigs;
                }
            }
            const uint64_t hap_n50[2] = {
                ng50_(std::move(lengths[0]), component_bp),
                ng50_(std::move(lengths[1]), component_bp)
            };
            const bool complete_pair = hap_n50[0] > 0 && hap_n50[1] > 0;
            const auto score = std::make_tuple(
                complete_pair,
                hap_n50[0] + hap_n50[1],
                std::min(hap_n50[0], hap_n50[1]),
                total,
                UINT64_MAX - static_cast<uint64_t>(contigs)
            );
            GfaGapfillDebugger::primary_candidate(component.first, sample.first, component_bp, hap_n50[0], hap_n50[1]);
            const bool better = best == nullptr || score > best_score || (score == best_score && sample.first < best_sample);
            if (!better) continue;
            best = &sample.second;
            best_sample = sample.first;
            best_score = score;
            best_n50[0] = hap_n50[0];
            best_n50[1] = hap_n50[1];
            best_contigs = contigs;
        }
        if (best == nullptr) continue;
        primary_components[component.first] = *best;
        log_stream() << "  - Component " << component.first << ": " << best_sample
                     << " (size " << format_decimal(component_bp / 1e6, 2) << " Mb"
                     << ", " << best_contigs << " contigs"
                     << ", NG50 hap1 " << format_decimal(best_n50[0] / 1e6, 2) << " Mb"
                     << ", hap2 " << format_decimal(best_n50[1] / 1e6, 2) << " Mb"
                     << ", mean " << format_decimal((best_n50[0] + best_n50[1]) / 2 / 1e6, 2) << " Mb)\n";
    }
    std::cerr << '\n';

    // ------------------------------------------------ Order the large components by haplotype balance ------------------------------------------------
    std::vector<std::pair<uint64_t, uint32_t>> component_order;
    component_order.reserve(primary_components.size());
    for (const auto& component : primary_components) {
        uint64_t bp[2]{0, 0};
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain* chain : component.second[hap]) bp[hap] += chain_lengths.at(chain);
        }
        if (std::max(bp[0], bp[1]) <= params_.dedup_len) continue;
        const uint64_t difference = bp[0] > bp[1] ? bp[0] - bp[1] : bp[1] - bp[0];
        component_order.emplace_back(UINT64_MAX - difference, component.first);
    }
    std::sort(component_order.begin(), component_order.end());

    // ------------------------------------------------ Align haplotype labels across the large components ------------------------------------------------
    uint64_t primary_bp[2]{0, 0};
    for (const auto& ordered_component : component_order) {
        const uint32_t component_id = ordered_component.second;
        ChainRefs& pair = primary_components[component_id];
        uint64_t bp[2]{0, 0};
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain* chain : pair[hap]) bp[hap] += chain_lengths.at(chain);
        }
        const uint64_t normal_a = primary_bp[0] + bp[0];
        const uint64_t normal_b = primary_bp[1] + bp[1];
        const uint64_t swapped_a = primary_bp[0] + bp[1];
        const uint64_t swapped_b = primary_bp[1] + bp[0];
        const uint64_t normal_diff = normal_a > normal_b ? normal_a - normal_b : normal_b - normal_a;
        const uint64_t swapped_diff = swapped_a > swapped_b ? swapped_a - swapped_b : swapped_b - swapped_a;
        if (swapped_diff < normal_diff) {
            std::swap(pair[0], pair[1]);
            std::swap(bp[0], bp[1]);
        }
        primary_bp[0] += bp[0];
        primary_bp[1] += bp[1];
    }

    PrimarySelection selection;

    // ------------------------------------------------ Join the primary's phase blocks through other samples' unitigs ------------------------------------------------
    if (params_.utg_votes > 0) join_primary_phase_blocks_(primary_components, chain_lengths, selection.rebuilt_chains);

    // ------------------------------------------------ Place small components, move short and unmapped chains out ------------------------------------------------
    selection.low_quality = place_small_primary_chains_(primary_components, chain_lengths);
    for (uint8_t hap = 0; hap < 2; ++hap) {
        selection.low_quality[hap].insert(
            selection.low_quality[hap].end(),
            unmapped_misassemblies[hap].begin(), unmapped_misassemblies[hap].end()
        );
    }

    // ------------------------------------------------ Put a male's chrX on hap1 and chrY on hap2 ------------------------------------------------
    for (auto& component : primary_components) {
        const auto [sexchr, hap] = label_component_sexchr_(component.second, chain_lengths);
        if (sexchr && hap != sexchr - 1) std::swap(component.second[0], component.second[1]);
    }

    // ------------------------------------------------ Collect final primary chains ------------------------------------------------
    for (const auto& component : primary_components) {
        selection.primary[0].insert(selection.primary[0].end(), component.second[0].begin(), component.second[0].end());
        selection.primary[1].insert(selection.primary[1].end(), component.second[1].begin(), component.second[1].end());
    }
    return selection;
}

// chrX (1) or chrY (2) of a male's component by its longest chain, and that chain's haplotype; {0, 0} when another chain has the other label or that label on the other haplotype
std::pair<uint8_t, uint8_t> GfaGapfill::label_component_sexchr_(const ChainRefs& pair, const std::unordered_map<const Chain*, uint64_t>& chain_lengths) const {
    const Chain* longest = nullptr;
    uint8_t hap = 0;
    for (uint8_t h = 0; h < 2; ++h) {
        for (const Chain* chain : pair[h]) {
            if (longest == nullptr || chain_lengths.at(chain) > chain_lengths.at(longest)) {
                longest = chain;
                hap = h;
            }
        }
    }
    if (longest == nullptr || !male_samples_.count(longest->sample)) return {0, 0};
    const uint8_t sexchr = label_sexchr_(longest->vertices, chain_lengths.at(longest));
    if (sexchr == 0) return {0, 0};
    for (uint8_t h = 0; h < 2; ++h) {
        for (const Chain* chain : pair[h]) {
            const uint8_t label = label_sexchr_(chain->vertices, chain_lengths.at(chain));
            if (label == 3 - sexchr || (label == sexchr && h != hap)) return {0, 0};
        }
    }
    return {sexchr, hap};
}

// Put small components on the haplotype that does not hold their chains; held, short, repeated or one_hap_copy chains go to lowQ, contained ones are dropped (a male's chrX or chrY piece: contained on either haplotype instead of held or one_hap_copy, lowQ instead of dropped)
GfaGapfill::ChainRefs GfaGapfill::place_small_primary_chains_(
    std::map<uint32_t, ChainRefs>& components,
    const std::unordered_map<const Chain*, uint64_t>& chain_lengths
) const {
    // ------------------------------------------------ Split the chains to place from the larger ones ------------------------------------------------
    struct Query {
        const Chain* chain;
        uint8_t label;
        bool placeable;
        std::string sequence;
        uint8_t hap{0};
        bool held[2]{false, false};
        bool contained[2]{false, false};
        bool one_hap_copy[2]{false, false};  // contained in a large chain of a component with large chains on one haplotype only
        uint8_t sexchr{0};  // chrX (1) or chrY (2) of a male, labelled as its component
        std::vector<SequenceHit> peer_hits;
        bool placed{false};
    };
    std::vector<Query> queries;
    ChainRefs large;
    std::unordered_map<uint32_t, uint8_t> large_haps;  // component -> haplotypes with a large chain, as bits
    for (const auto& component : components) {
        const uint8_t sexchr = label_component_sexchr_(component.second, chain_lengths).first;
        uint64_t hap_bp[2]{0, 0};
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain* chain : component.second[hap]) hap_bp[hap] += chain_lengths.at(chain);
        }
        const bool small_component = std::max(hap_bp[0], hap_bp[1]) <= params_.dedup_len;
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain* chain : component.second[hap]) {
                const bool short_chain = chain_lengths.at(chain) < params_.min_contig;
                if (!small_component && !short_chain) {
                    large[hap].push_back(chain);
                    large_haps[component.first] |= static_cast<uint8_t>(1u << hap);
                } else {
                    queries.push_back({chain, hap, small_component && !short_chain, get_path_sequence(chain->vertices), hap});
                    queries.back().sexchr = sexchr && label_sexchr_(chain->vertices, chain_lengths.at(chain)) == sexchr ? sexchr : 0;
                }
            }
        }
    }
    if (queries.empty()) return {};
    log_stream() << "Placing small primary components (--dedup_len) and contigs under --min_contig ...\n";

    // ------------------------------------------------ Prepare mm2 options ------------------------------------------------
    mm_idxopt_t index_options;
    mm_mapopt_t map_options;
    mm_set_opt(nullptr, &index_options, &map_options);
    mm_set_opt(mm2_.preset.c_str(), &index_options, &map_options);
    index_options.k = static_cast<short>(mm2_.k);
    index_options.w = static_cast<short>(mm2_.w);
    map_options.mid_occ_frac = mm2_.min_freq;
    map_options.min_mid_occ = std::min(map_options.min_mid_occ, mm2_.max_occ - 1);
    map_options.max_mid_occ = mm2_.max_occ;
    map_options.mid_occ = 0;
    map_options.flag |= MM_F_CIGAR | MM_F_EQX;
    map_options.best_n = static_cast<short>(mm2_.best_n);
    map_options.zdrop = mm2_.zdrop;
    const int hpc = (index_options.flag & MM_I_HPC) ? 1 : 0;
    ThreadPool pool(params_.threads);

    // ------------------------------------------------ Map each chain on the larger chains of hap1 and hap2 ------------------------------------------------
    for (uint8_t hap = 0; hap < 2; ++hap) {
        if (large[hap].empty()) continue;
        std::vector<std::string> sequences;
        std::vector<const char*> pointers;
        for (const Chain* chain : large[hap]) sequences.push_back(get_path_sequence(chain->vertices));
        for (const std::string& sequence : sequences) pointers.push_back(sequence.c_str());
        mm_idx_t* index = mm_idx_str(
            index_options.w, index_options.k, hpc, index_options.bucket_bits,
            static_cast<int>(pointers.size()), pointers.data(), nullptr
        );
        mm_mapopt_t options = map_options;
        mm_mapopt_update(&options, index);
        std::vector<uint8_t> large_sexchr(large[hap].size());
        for (size_t c = 0; c < large[hap].size(); ++c) large_sexchr[c] = label_sexchr_(large[hap][c]->vertices, chain_lengths.at(large[hap][c]));
        pool.parallel_for(queries.size(), [&](size_t i) {
            Query& query = queries[i];
            std::vector<std::pair<uint32_t, uint32_t>> spans;
            for (const SequenceHit& hit : map_sequence(index, options, query.sequence, nullptr)) {
                if (!hit.primary || hit.mapq < mm2_.min_mapq) continue;
                if (2 * hit.matches >= hit.block) spans.emplace_back(hit.beg, hit.end);
                if (hit.matches >= mm2_.min_match * hit.block && hit.matches >= params_.dedup_sim * query.sequence.size() && query.sexchr + large_sexchr[hit.target] != 3) {  // not chrX inside chrY
                    query.contained[hap] = true;
                    query.one_hap_copy[hap] |= large_haps.at(large[hap][hit.target]->component) != 3;
                }
            }
            query.held[hap] = 2 * interval_union_length(std::move(spans)) >= query.sequence.size();
        });
        mm_idx_destroy(index);
    }

    // ------------------------------------------------ Swap a small component to the other haplotype when that one holds less of it ------------------------------------------------
    std::map<uint32_t, std::array<uint64_t, 2>> held_bp;
    for (const Query& query : queries) {
        if (!query.placeable) continue;
        std::array<uint64_t, 2>& bp = held_bp[query.chain->component];
        if (query.held[query.label]) bp[0] += query.sequence.size();
        if (query.held[1 - query.label]) bp[1] += query.sequence.size();
    }
    std::unordered_set<uint32_t> swapped;
    for (const auto& [component, bp] : held_bp) {
        if (bp[1] < bp[0]) swapped.insert(component);
    }
    for (Query& query : queries) {
        if (swapped.contains(query.chain->component)) query.hap = 1 - query.label;
    }

    // ------------------------------------------------ Map the chains to place on each other, one haplotype at a time ------------------------------------------------
    std::vector<size_t> to_place;
    for (size_t i = 0; i < queries.size(); ++i) {
        const Query& query = queries[i];
        const bool copy = query.sexchr ? query.contained[0] || query.contained[1] : query.held[query.hap] || query.one_hap_copy[1 - query.hap];  // a male's chrX or chrY piece is a copy only when a large chain has it whole
        if (query.placeable && !copy) to_place.push_back(i);
    }
    std::vector<std::string> names(queries.size());
    for (size_t i : to_place) names[i] = "q" + std::to_string(i);
    for (uint8_t hap = 0; hap < 2; ++hap) {
        std::vector<size_t> targets;
        std::vector<const char*> pointers, target_names;
        for (size_t i : to_place) {
            if (queries[i].hap != hap) continue;
            targets.push_back(i);
            pointers.push_back(queries[i].sequence.c_str());
            target_names.push_back(names[i].c_str());
        }
        if (targets.empty()) continue;
        mm_idx_t* index = mm_idx_str(
            index_options.w, index_options.k, hpc, index_options.bucket_bits,
            static_cast<int>(targets.size()), pointers.data(), target_names.data()
        );
        mm_mapopt_t options = map_options;
        options.flag |= MM_F_NO_DIAG;
        mm_mapopt_update(&options, index);
        pool.parallel_for(targets.size(), [&](size_t k) {
            Query& query = queries[targets[k]];
            for (SequenceHit hit : map_sequence(index, options, query.sequence, names[targets[k]].c_str())) {
                hit.target = static_cast<int32_t>(targets[hit.target]);
                query.peer_hits.push_back(hit);
            }
        });
        mm_idx_destroy(index);
    }

    // ------------------------------------------------ Place the chains longest first ------------------------------------------------
    std::stable_sort(to_place.begin(), to_place.end(), [&](size_t a, size_t b) {
        return queries[a].sequence.size() > queries[b].sequence.size();
    });
    for (size_t i : to_place) {
        std::vector<std::pair<uint32_t, uint32_t>> spans;
        for (const SequenceHit& hit : queries[i].peer_hits) {
            const Query& other = queries[hit.target];
            if (other.placed && other.chain->component != queries[i].chain->component && 2 * hit.matches >= hit.block) spans.emplace_back(hit.beg, hit.end);
        }
        queries[i].placed = 2 * interval_union_length(std::move(spans)) < queries[i].sequence.size();
    }

    // ------------------------------------------------ Drop, place or move to lowQ ------------------------------------------------
    ChainRefs low_quality;
    size_t checked[2]{}, dropped[2]{}, placed[2]{};
    for (const Query& query : queries) {
        ++checked[query.hap];
        if (query.placed) {
            ++placed[query.hap];
            continue;
        }
        std::erase(components.at(query.chain->component)[query.label], query.chain);
        if (query.contained[query.hap] && !query.sexchr) ++dropped[query.hap];  // a male's chrX or chrY piece goes to lowQ
        else low_quality[query.hap].push_back(query.chain);
    }
    for (uint32_t component : swapped) std::swap(components.at(component)[0], components.at(component)[1]);
    for (uint8_t hap = 0; hap < 2; ++hap) {
        log_stream() << "  - hap" << static_cast<uint32_t>(hap + 1) << ": " << checked[hap] << " contigs checked, " << dropped[hap]
                     << " inside larger ones (dropped), " << placed[hap] << " placed in the primary, " << low_quality[hap].size() << " low-quality (lowQ)\n";
    }
    std::cerr << '\n';
    return low_quality;
}


// ================================================= Sequence, chain, and output helpers =================================================
// The run in numbers and its output files; printed after the last output is written
void GfaGapfill::print_summary(size_t selected) const {
    size_t path_count = 0;
    for (const auto& item : sample_chains_) {
        path_count += item.second[0].size() + item.second[1].size();
    }
    const size_t scaffolded = std::count_if(records_.begin(), records_.end(), [](const GapRecord& record) { return record.scaffold; });
    log_stream() << "gapfill summary:\n";
    log_stream() << "  - Samples: " << sample_chains_.size() << "\n";
    log_stream() << "  - Input contigs: " << fragments_.size() << "\n";
    log_stream() << "  - Gaps filled: " << selected << "\n";
    if (params_.scaffold_n > 0) log_stream() << "  - Gaps scaffolded: " << scaffolded << "\n";
    log_stream() << "  - Contigs after gap filling: " << path_count - scaffolded << "\n";
    log_stream() << "  - Outputs: " << params_.prefix << ".<sample>.hap{1,2}.*, "
                 << (params_.trio.empty() ? params_.prefix + ".primary.hap{1,2}.gapfill.*, " + params_.prefix + ".primary.hap{1,2}.lowQ.gapfill.*, " : "")
                 << params_.prefix << ".gapfill.{tsv,relocations.tsv,html}\n\n";
}

// Select representative haplotypes, assemble sequence and write final GFA and reports; return the contigs of each VCF.
std::vector<GfaGapfill::VcfOutput> GfaGapfill::save_samples(
    const std::string& prefix,
    const std::string& command_line
) {
    // ------------------------------------------------ VCF sample ------------------------------------------------
    std::vector<std::string> children;
    for (const std::string& sample : params_.full_phase) {
        if (!std::count(params_.trio.begin(), params_.trio.end(), sample)) children.push_back(sample);
    }
    std::string vcf_sample = params_.vcf_sample;
    if (vcf_sample == "primary" && children.size() == 1) vcf_sample = children[0];
    const bool original = params_.vcf_coord == "original";
    std::vector<VcfOutput> vcf_outputs;
    std::unordered_map<std::string, std::string> child_parents;
    for (uint32_t id = 0; id < source_parents_.size(); ++id) {
        const std::string& name = sample_names()[id];
        if (!std::count(children.begin(), children.end(), name.substr(0, name.rfind(".hap")))) continue;
        child_parents.emplace(name, params_.trio[source_parents_[id] - 1]);
    }

    // Write both haplotypes of a sample or of the primary, the chains that scaffold joins link merged first; those of the VCF sample also give the VCF contigs
    const auto save_haplotype_pair = [&](const std::string& label, const ChainRefs& chains, const std::string& base, OutputRole role) {
        const bool is_vcf_sample = label == vcf_sample;
        for (uint8_t hap = 1; hap <= 2; ++hap) {
            const std::string hap_prefix = base + ".hap" + std::to_string(hap);
            if (is_vcf_sample) vcf_outputs.push_back({hap_prefix + (original ? "" : ".gapfill"), {}, child_parents});
            std::deque<Chain> scaffolds;
            const std::vector<const Chain*> merged = join_scaffold_chains_(chains[hap - 1], scaffolds);
            save_haplotype_(hap, merged, hap_prefix, command_line, role, is_vcf_sample && !original ? &vcf_outputs.back().reference_paths : nullptr);
        }
        if (!is_vcf_sample || !original) return;
        size_t cut_ends = 0;
        for (uint8_t hap = 1; hap <= 2; ++hap) {
            std::vector<GfaBubble::ReferencePath>& reference_paths = vcf_outputs[hap - 1].reference_paths;
            reference_paths = GfaBubble::collect_reference_paths(*this, label, hap);
            cut_ends += std::erase_if(reference_paths, [&](const GfaBubble::ReferencePath& path) {
                return misassembly_index_.count(label + "." + path.name);
            });
        }
        if (cut_ends > 0) log_stream() << "  - Contigs and contig ends cut off as misassemblies, left out of the VCF: " << cut_ends << "\n";
    };

    log_stream() << "Writing gap-filled sample graphs ...\n";
    std::unordered_set<std::string> filenames{"primary"};
    for (const auto& item : sample_chains_) {
        std::string name = safe_name(item.first);
        const std::string base = name;
        size_t suffix = 1;
        while (!filenames.insert(name).second) name = base + "_" + std::to_string(suffix++);
        ChainRefs chains;
        for (uint8_t hap = 0; hap < 2; ++hap) {
            chains[hap].reserve(item.second[hap].size());
            for (const Chain& chain : item.second[hap]) chains[hap].push_back(&chain);
        }
        save_haplotype_pair(item.first, chains, prefix + "." + name, OutputRole::SAMPLE);
    }
    log_stream() << "  - Samples written: " << sample_chains_.size() << "\n";
    if (vcf_sample == "primary" && children.size() > 1) {
        std::string names;
        for (const std::string& child : children) names += (names.empty() ? "" : ", ") + child;
        log_stream() << "  - No VCF: --full_phase has " << children.size() << " children (" << names << "); give --vcf_sample a sample name to choose the VCF reference\n";
    }
    std::cerr << '\n';

    if (params_.trio.empty()) {
        const PrimarySelection primary = select_primary_chains_();
        log_stream() << "Writing primary haplotype graphs ...\n";
        save_haplotype_pair("primary", primary.primary, prefix + ".primary", OutputRole::PRIMARY);
        std::cerr << '\n';

        log_stream() << "Writing low-quality primary graphs ...\n";
        for (uint8_t hap = 1; hap <= 2; ++hap) {
            std::deque<Chain> scaffolds;
            const std::vector<const Chain*> merged = join_scaffold_chains_(primary.low_quality[hap - 1], scaffolds);
            save_haplotype_(hap, merged, prefix + ".primary.hap" + std::to_string(hap) + ".lowQ", command_line, OutputRole::LOW_QUALITY);
        }
        std::cerr << '\n';
    }

    SAVE report(prefix + ".gapfill.tsv");
    report.save(
        "sample\thap\tcomponent\tcontig\tleft\tright\tbridge\tgap_interval\tphase_match\tphase_score\tphase_prob\tjoin\n"
    );
    for (const GapRecord& record : records_) {
        std::ostringstream line;
        line << record.sample << '\t' << static_cast<uint32_t>(record.hap) << '\t'
             << record.component << '\t'
             << record.contig << '\t' << record.left << '\t' << record.right << '\t'
             << record.bridge << '\t'
             << record.gap_beg << '-' << record.gap_end << '\t'
             << std::fixed << std::setprecision(2);
        line << metric_pair(record.phase_left, record.phase_right) << '\t' << record.phase_score << '\t' << record.phase_prob_text << '\t' << (record.scaffold ? "scaffold" : "fill") << '\n';
        report.save(line.str());
    }

    SAVE relocation_report(prefix + ".gapfill.relocations.tsv");
    relocation_report.save(
        "sample\thap\tsource_component\tsource_contig\tside\tstatus\trelocated_contig\t"
        "target_component\ttarget_component_path\tused_for_gap\n"
    );
    for (const RelocationRecord& record : relocations_) {
        std::ostringstream line;
        line << record.sample << '\t' << static_cast<uint32_t>(record.hap) << '\t'
             << record.source_component << '\t' << record.source << '\t' << record.side << '\t'
             << record.status << '\t'
             << (record.relocated_contig.empty() ? "." : record.relocated_contig) << '\t';
        if (record.target_component == UINT32_MAX) line << ".\t.\t";
        else line << record.target_component << '\t' << record.target_component_path << '\t';
        line << (record.used_for_gap ? 1 : 0) << '\n';
        relocation_report.save(line.str());
    }
    return vcf_outputs;
}

void GfaGapfill::save_haplotype_(
    uint8_t hap,
    const std::vector<const Chain*>& chains,
    const std::string& prefix,
    const std::string& command_line,
    OutputRole role,
    std::vector<GfaBubble::ReferencePath>* reference_paths
) {
    // ------------------------------------------------ Open files ------------------------------------------------
    const std::string suffix = ".gapfill";
    SAVE with_seq(prefix + suffix + ".gfa");
    SAVE no_seq(prefix + suffix + ".noseq.gfa");

    // ------------------------------------------------ GFA header ------------------------------------------------
    const std::string header = gfa_header(command_line, {
        {"S", "LN:i", "contig length (bp)"},
        {"S", "SN:Z", "sample the contig comes from"},
        {"S", "CP:i", "component of the input graph"},
        {"S", "GF:Z", "filled gaps, as start-end on this contig"},
        {"S", "NG:Z", "N's of scaffold joins, as start-end on this contig"},
        {"S", "SC:Z", "input contig pieces it is made of, as contig:start-end+/- on those contigs"},
        {"S", "GS:Z", "the haplotypes filling its gaps in GF order, as sample.hap:start-end+ on the filling walk"},
        {"S", "PB:Z", "unitig phase blocks of the primary (--utg_votes), as id:start-end on this contig; an id on hap1 and hap2 is one block"},
    });
    with_seq.save(header);
    no_seq.save(header);

    // ------------------------------------------------ Reserve names of unchanged chains ------------------------------------------------
    std::unordered_set<std::string> output_names;
    for (const Chain* chain_ptr : chains) {
        const Chain& chain = *chain_ptr;
        if (chain.parts.size() > 1) continue;
        const Fragment& source = fragments_[chain.source_fragments.front()];
        output_names.insert(output_contig_name(paths_[source.path_id].name, chain.sample));
    }

    // ------------------------------------------------ Process chains ------------------------------------------------
    size_t filled_number = 0;
    size_t primary_number = 0;
    for (const Chain* chain_ptr : chains) {
        const Chain& chain = *chain_ptr;
        const bool pieced = chain.parts.size() > 1;
        const Fragment& first_source = fragments_[chain.source_fragments.front()];

        // ------------------------------------------------ Choose output name ------------------------------------------------
        std::string name = output_contig_name(paths_[first_source.path_id].name, chain.sample);
        if (role != OutputRole::SAMPLE) {
            name = numbered_contig_name(hap, role == OutputRole::PRIMARY ? "pr" : "lq", ++primary_number);
        } else if (pieced) {
            do {
                name = numbered_contig_name(hap, "gf", ++filled_number);
            } while (!output_names.insert(name).second);
        }

        // ------------------------------------------------ Choose graph path ------------------------------------------------
        const std::vector<Vertex>& assembled_vertices = pieced ? chain.vertices : paths_[first_source.path_id].vertices;

        // ------------------------------------------------ Prepare sequence state ------------------------------------------------
        uint64_t assembled_length = 0;
        bool sequence_available = true;
        std::string sequence;
        std::vector<std::pair<uint64_t, uint64_t>> gap_intervals(chain.gaps.size());  // the fill or N's of each gap, on this contig

        // ------------------------------------------------ Build chain sequence ------------------------------------------------
        if (pieced) {
            sequence.reserve(chain_length_(chain));
            for (const Chain::Part& chain_part : chain.parts) {
                const uint64_t part_length = chain_part.end - chain_part.begin;
                if (chain_part.fragment == UINT32_MAX) {
                    gap_intervals[chain_part.gap] = {assembled_length, assembled_length + part_length};
                }
                if (chain_part.begin < chain_part.end) {
                    std::string part;
                    if (chain_part.filled) {
                        const Candidate& gap = chain.gaps[chain_part.gap];
                        if (gap.fill && chain_part.end <= gap.fill->sequence.size()) {
                            part = gap.fill->sequence.substr(
                                chain_part.begin, chain_part.end - chain_part.begin
                            );
                        }
                    } else if (chain_part.fragment == UINT32_MAX) {
                        part.assign(part_length, 'N');
                    } else {
                        part = fragment_subsequence_(
                            fragments_[chain_part.fragment], chain_part.begin, chain_part.end
                        );
                    }
                    if (part.empty()) sequence_available = false;
                    for (char& base : part) {
                        base = chain_part.filled ?
                            static_cast<char>(std::tolower(static_cast<unsigned char>(base))) :
                            static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
                    }
                    if (sequence_available) sequence += part;
                }
                assembled_length += part_length;
            }
        } else {
            // ------------------------------------------------ Build unchanged sequence ------------------------------------------------
            for (size_t i = 0; i < assembled_vertices.size(); ++i) {
                const Vertex vertex = assembled_vertices[i];
                const NodeId sid = vertex.node();
                const uint32_t overlap = i == 0 ? 0 : get_arc_ow(assembled_vertices[i - 1], vertex);
                const uint32_t added = nodes_[sid].length > overlap ? nodes_[sid].length - overlap : 0;
                std::string part = get_oriented_sequence(vertex, overlap);
                if (part.size() != added) sequence_available = false;
                for (char& base : part) {
                    base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
                }
                if (sequence_available) sequence += part;
                assembled_length += added;
            }
        }
        if (!sequence_available) sequence.clear();

        // ------------------------------------------------ Export the exact node path for the VCF ------------------------------------------------
        if (reference_paths) {
            uint64_t path_length = 0;
            for (size_t i = 0; i < assembled_vertices.size(); ++i) {
                const Vertex vertex = assembled_vertices[i];
                const uint32_t node_length = nodes_[vertex.node()].length;
                const uint32_t overlap = i == 0 ? 0 : get_arc_ow(assembled_vertices[i - 1], vertex);
                path_length += node_length > overlap ? node_length - overlap : 0;
            }
            std::vector<ContigEdit> scaffold_edits;  // the N's, which the node path does not spell
            std::vector<uint64_t> scaffold_bp;
            uint64_t n_bases = 0;
            for (size_t i = 0; i < chain.gaps.size(); ++i) {
                if (!chain.gaps[i].scaffold) continue;
                const auto [begin, end] = gap_intervals[i];
                scaffold_edits.push_back({begin, end, 0, -static_cast<int64_t>(n_bases)});
                scaffold_bp.push_back(begin - n_bases);
                n_bases += end - begin;
            }
            if (path_length + n_bases == assembled_length) {
                reference_paths->push_back({name, assembled_vertices, 0, 0, "", std::move(scaffold_edits), std::move(scaffold_bp)});
            } else {
                warning_stream() << "  ! Contig not used as VCF reference: "
                                 << name << " (node path " << path_length
                                 << " bp, sequence " << assembled_length << " bp)\n";
            }
        }

        // ------------------------------------------------ Build segment tags ------------------------------------------------
        std::ostringstream tags;
        tags << "\tLN:i:" << assembled_length << "\tSN:Z:" << chain.sample
             << "\tCP:i:" << chain.component;
        for (const bool scaffold : {false, true}) {  // GF: the fills, NG: the N's
            const char* separator = scaffold ? "\tNG:Z:" : "\tGF:Z:";
            for (size_t i = 0; i < chain.gaps.size(); ++i) {
                if (chain.gaps[i].scaffold != scaffold) continue;
                tags << separator << gap_intervals[i].first << '-' << gap_intervals[i].second;
                separator = ",";
            }
        }
        if (pieced) {
            const char* separator = "\tSC:Z:";
            for (const Chain::Part& part : chain.parts) {
                if (part.fragment == UINT32_MAX) continue;
                const Fragment& source = fragments_[part.fragment];
                const GfaPath& path = paths_[source.path_id];
                const ContigRange range = source.layout_to_contig_range(path, part.begin, part.end);
                tags << separator << output_contig_name(original_contig(path), chain.sample)
                     << ':' << range.begin << '-' << range.end << (source.reverse ? '-' : '+');
                separator = ",";
            }
            separator = "\tGS:Z:";  // only with a fill
            for (const Chain::Part& part : chain.parts) {
                if (!part.filled) continue;
                const Candidate& gap = chain.gaps[part.gap];
                const Fragment& bridge = fragments_[gap.bridge];
                tags << separator << bridge.sample << ".hap" << static_cast<uint32_t>(bridge.hap)
                     << ':' << part.begin << '-' << part.end << '+';
                separator = ",";
            }
        }
        const bool reversed = !pieced && first_source.reverse;  // written on the strand of its P line, against the layout
        const size_t written_blocks = role == OutputRole::PRIMARY ? chain.phase_blocks.size() : 0;  // none in lowQ
        const char* separator = "\tPB:Z:";
        for (size_t i = 0; i < written_blocks; ++i) {
            const Chain::PhaseBlock& block = chain.phase_blocks[reversed ? written_blocks - 1 - i : i];
            tags << separator << block.id << ':' << (reversed ? assembled_length - block.end : block.begin) << '-' << (reversed ? assembled_length - block.begin : block.end);
            separator = ",";
        }

        // ------------------------------------------------ Write GFA segment records ------------------------------------------------
        with_seq.save("S\t" + name + '\t');
        with_seq.save(sequence_available ? sequence : "*");
        with_seq.save(tags.str() + '\n');
        no_seq.save("S\t" + name + "\t*" + tags.str() + '\n');

        // ------------------------------------------------ Add gap report records ------------------------------------------------
        for (size_t i = 0; role == OutputRole::SAMPLE && i < chain.gaps.size(); ++i) {
            const Candidate& candidate = chain.gaps[i];
            records_.push_back({
                chain.sample,
                name,
                paths_[fragments_[candidate.left].path_id].name,
                paths_[fragments_[candidate.right].path_id].name,
                paths_[fragments_[candidate.bridge].path_id].name,
                hap,
                chain.component,
                gap_intervals[i].first,
                gap_intervals[i].second,
                candidate.left_boundary.phase.similarity,
                candidate.right_boundary.phase.similarity,
                candidate.phase_score,
                format_phase_prob_(candidate),
                candidate.scaffold
            });
        }
        std::vector<std::string> path_vertices;
        if (DEBUG_ENABLED) {
            path_vertices.reserve(assembled_vertices.size());
            for (Vertex vertex : assembled_vertices) path_vertices.push_back(vertex_name(vertex));
        }
        GfaGapfillDebugger::chain(
            name, hap, chain.component, chain.source_fragments.size(),
            gap_intervals.size(), assembled_length, path_vertices
        );
    }

    log_stream() << "  - " << std::filesystem::path(prefix).filename().string() << ": " << chains.size() << " contigs\n";
}

// The chains of one output, those that scaffold joins link end to end merged into one chain with --scaffold_n N's at each join (the merged copies kept in scaffolds)
std::vector<const GfaGapfill::Chain*> GfaGapfill::join_scaffold_chains_(
    const std::vector<const Chain*>& chains,
    std::deque<Chain>& scaffolds
) const {
    // ------------------------------------------------ Link each chain to the one its last contig is scaffold-joined to ------------------------------------------------
    std::unordered_map<uint32_t, const Chain*> chain_by_first;  // first contig -> its chain
    for (const Chain* chain : chains) chain_by_first.emplace(chain->source_fragments.front(), chain);
    std::unordered_map<const Chain*, std::pair<const Chain*, const Candidate*>> next;  // the chain after the join, and the join
    std::unordered_set<const Chain*> joined;  // chains after a scaffold join
    for (const Chain* chain : chains) {
        const auto join = scaffold_joins_.find(chain->source_fragments.back());
        if (join == scaffold_joins_.end()) continue;
        const auto right = chain_by_first.find(join->second.right);
        if (right == chain_by_first.end()) continue;
        next.emplace(chain, std::make_pair(right->second, &join->second));
        joined.insert(right->second);
    }

    // ------------------------------------------------ Merge each run of linked chains into a copy of its first chain ------------------------------------------------
    std::vector<const Chain*> merged;
    merged.reserve(chains.size());
    for (const Chain* chain : chains) {
        if (joined.count(chain)) continue;
        if (!next.count(chain)) {
            merged.push_back(chain);
            continue;
        }
        Chain& scaffold = scaffolds.emplace_back(*chain);
        uint64_t length = chain_length_(*chain);  // of the scaffold so far
        for (auto link = next.find(chain); link != next.end(); link = next.find(link->second.first)) {
            const auto& [right, join] = link->second;
            const uint32_t gap = static_cast<uint32_t>(scaffold.gaps.size());
            scaffold.gaps.push_back(*join);
            scaffold.parts.push_back({UINT32_MAX, gap, 0, params_.scaffold_n, false});
            length += params_.scaffold_n;  // where the right chain starts
            for (Chain::PhaseBlock block : right->phase_blocks) scaffold.phase_blocks.push_back({block.begin + length, block.end + length, block.id});
            for (Chain::Part part : right->parts) {
                if (part.gap != UINT32_MAX) part.gap += gap + 1;
                scaffold.parts.push_back(part);
            }
            scaffold.gaps.insert(scaffold.gaps.end(), right->gaps.begin(), right->gaps.end());
            scaffold.vertices.insert(scaffold.vertices.end(), right->vertices.begin(), right->vertices.end());
            scaffold.source_fragments.insert(scaffold.source_fragments.end(), right->source_fragments.begin(), right->source_fragments.end());
            length += chain_length_(*right);
        }
        merged.push_back(&scaffold);
    }
    return merged;
}


// ================================================= Sequence helpers =================================================
std::string GfaGapfill::fragment_sequence_(
    const Fragment& fragment,
    uint32_t begin,
    uint32_t end
) const {
    if (begin >= end || end > fragment.vertices.size()) return {};

    std::string sequence;
    sequence.reserve(fragment.path_bp[end] - fragment.path_bp[begin]);
    for (uint32_t i = begin; i < end; ++i) {
        const uint32_t overlap = i == begin ? 0 :
            get_arc_ow(fragment.vertices[i - 1], fragment.vertices[i]);
        std::string part = get_oriented_sequence(fragment.vertices[i], overlap);
        if (part.empty()) return {};
        sequence += part;
    }
    return sequence;
}

std::string GfaGapfill::fragment_subsequence_(
    const Fragment& fragment,
    uint64_t begin,
    uint64_t end
) const {
    if (begin >= end || end > fragment.length) return {};

    const auto first = std::upper_bound(
        fragment.path_bp.begin(), fragment.path_bp.end(), begin
    );
    uint32_t pos = first == fragment.path_bp.begin() ? 0 : static_cast<uint32_t>(first - fragment.path_bp.begin() - 1);
    std::string sequence;
    sequence.reserve(end - begin);
    while (pos < fragment.vertices.size() && fragment.path_bp[pos] < end) {
        const uint64_t node_begin = fragment.path_bp[pos];
        const uint64_t node_end = fragment.path_bp[pos + 1];
        std::string part = get_oriented_sequence(fragment.vertices[pos]);
        if (part.empty() || part.size() != node_end - node_begin) return {};
        const uint64_t from = std::max(begin, node_begin) - node_begin;
        const uint64_t to = std::min(end, node_end) - node_begin;
        sequence.append(part, from, to - from);
        ++pos;
    }
    return sequence.size() == end - begin ? sequence : std::string{};
}

uint64_t GfaGapfill::chain_length_(const Chain& chain) const {
    if (!chain.parts.empty()) {
        uint64_t length = 0;
        for (const Chain::Part& part : chain.parts) length += part.end - part.begin;
        return length;
    }
    uint64_t length = 0;
    for (size_t i = 0; i < chain.vertices.size(); ++i) {
        const uint32_t node_length = nodes_[chain.vertices[i].node()].length;
        const uint32_t overlap = i == 0 ? 0 : get_arc_ow(chain.vertices[i - 1], chain.vertices[i]);
        length += node_length > overlap ? node_length - overlap : 0;
    }
    return length;
}

uint64_t GfaGapfill::ng50_(std::vector<uint64_t> lengths, uint64_t component_bp) {
    if (component_bp == 0) return 0;
    std::sort(lengths.begin(), lengths.end(), std::greater<uint64_t>());
    const uint64_t threshold = component_bp / 2 + component_bp % 2;
    uint64_t covered = 0;
    for (uint64_t length : lengths) {
        covered += length;
        if (covered >= threshold) return length;
    }
    return 0;
}


/* =================================================================================================================
 * GAP BOUNDARY START
 * ================================================================================================================= */
// Build ordered graph anchors and cache the local evidence once.
bool GfaGapfillBoundary::prepare(
    uint32_t left_id, uint32_t right_id, uint32_t bridge_id,
    Boundary& left_boundary, Boundary& right_boundary
) const {
    if (!find_anchors_(left_id, right_id, bridge_id, left_boundary, right_boundary)) return false;
    const GfaGapfill::Fragment& left = gapfill_.fragments_[left_id];
    const GfaGapfill::Fragment& right = gapfill_.fragments_[right_id];
    const GfaGapfill::Fragment& bridge = gapfill_.fragments_[bridge_id];

    // Shared-node cuts are the final node-level gap boundaries. A three-way
    // crossover owns its shared node on the left and starts the right target
    // immediately after it, so the node appears exactly once.
    left_boundary.target_cut_bp = left.path_bp[left_boundary.target_pos + 1];
    left_boundary.bridge_cut_bp = bridge.path_bp[left_boundary.bridge_pos + 1];
    if (left_boundary.bridge_pos == right_boundary.bridge_pos) {
        right_boundary.bridge_cut_bp = left_boundary.bridge_cut_bp;
        right_boundary.target_cut_bp = right.path_bp[right_boundary.target_pos + 1];
    } else {
        right_boundary.bridge_cut_bp = bridge.path_bp[right_boundary.bridge_pos];
        right_boundary.target_cut_bp = right.path_bp[right_boundary.target_pos];
    }

    // Cache local phase evidence once per candidate.
    left_boundary.phase = phase_similarity_(
        left_id, left_boundary.target_pos,
        bridge_id, left_boundary.bridge_pos, true
    );
    right_boundary.phase = phase_similarity_(
        right_id, right_boundary.target_pos,
        bridge_id, right_boundary.bridge_pos, false
    );
    return true;
}

bool GfaGapfillBoundary::spans(
    uint32_t left, uint32_t right, uint32_t bridge
) const {
    Boundary left_boundary, right_boundary;
    return find_anchors_(left, right, bridge, left_boundary, right_boundary);
}

GfaGapfillBoundary::Boundary GfaGapfillBoundary::inspect(
    uint32_t target,
    uint32_t target_pos,
    uint32_t bridge,
    uint32_t bridge_pos,
    bool before
) const {
    Boundary boundary;
    boundary.target_pos = target_pos;
    boundary.bridge_pos = bridge_pos;
    boundary.phase = phase_similarity_(
        target, target_pos, bridge, bridge_pos, before
    );
    return boundary;
}

// --part_phase: the nearest --phase_sites phase sites from a gap end inward to stop_pos, the bridge's node on the target farthest from the gap: at a bubble of at most --phase_len bp between two nodes the target shares with just one of its other contigs, where the two differ, the bridge has one allele and another contig of its sample the other
void GfaGapfillBoundary::count_phase_sites(
    uint32_t target_id, uint32_t target_pos, uint32_t bridge_id, uint32_t stop_pos,
    const std::vector<uint32_t>& target_others, const std::vector<uint32_t>& bridge_others, bool before, PhaseSupport& phase
) const {
    if (target_others.empty() || bridge_others.empty()) return;  // no sample with two alleles to compare
    const GfaGapfill::Fragment& target = gapfill_.fragments_[target_id];
    const GfaGapfill::Fragment& bridge = gapfill_.fragments_[bridge_id];
    const uint64_t phase_len = gapfill_.params_.phase_len;

    // The allele of a contig between two target nodes it walks in their order, along the target; its first node, or UINT32_MAX
    const auto read_allele = [&](const GfaGapfill::Fragment& contig, Vertex from, Vertex to, std::vector<Vertex>& allele) {
        uint32_t begin = contig.index_of(from), end = contig.index_of(to);
        const bool forward = begin != UINT32_MAX && end != UINT32_MAX && begin < end;
        if (!forward) {
            begin = contig.index_of(to.flip());
            end = contig.index_of(from.flip());
            if (begin == UINT32_MAX || end == UINT32_MAX || begin > end) return UINT32_MAX;
        }
        if (contig.path_bp[end] - contig.path_bp[begin + 1] > phase_len) return UINT32_MAX;
        allele.assign(contig.vertices.begin() + begin + 1, contig.vertices.begin() + end);
        if (!forward) reverse_walk(allele);
        return begin;
    };

    // The other contig that alone walks a target node, on either strand; SIZE_MAX for none or several
    const auto only_walker = [&](Vertex vertex) {
        size_t other = SIZE_MAX, walks = 0;
        for (size_t k = 0; k < target_others.size(); ++k) {
            const GfaGapfill::Fragment& contig = gapfill_.fragments_[target_others[k]];
            if (contig.index_of(vertex) == UINT32_MAX && contig.index_of(vertex.flip()) == UINT32_MAX) continue;
            other = k;
            ++walks;
        }
        return walks == 1 ? other : SIZE_MAX;
    };
    const auto is_anchor = [&](Vertex vertex) {  // a target node one other contig alone walks
        return (target.index_of(vertex) != UINT32_MAX || target.index_of(vertex.flip()) != UINT32_MAX) && only_walker(vertex) != SIZE_MAX;
    };

    const uint64_t edge = before ? target.path_bp[target_pos + 1] : target.path_bp[target_pos];  // the outer edge of the gap's anchor node
    const uint32_t steps = (before ? target_pos - stop_pos : stop_pos - target_pos) + 1;
    std::vector<uint32_t> previous(target_others.size(), UINT32_MAX);  // the last anchor of each other contig
    std::vector<Vertex> target_allele, other_allele, bridge_allele, bridge_other_allele;
    for (uint32_t step = 0; step < steps && phase.sites() < gapfill_.params_.phase_sites; ++step) {
        // ------------------------------------------------ Anchor: a node one other contig walks ------------------------------------------------
        const uint32_t pos = before ? target_pos - step : target_pos + step;
        const size_t other = only_walker(target.vertices[pos]);
        if (other == SIZE_MAX) continue;
        const uint32_t last = std::exchange(previous[other], pos);
        if (last == UINT32_MAX) continue;

        // ------------------------------------------------ Bubble between its two anchors ------------------------------------------------
        const uint32_t from_pos = std::min(last, pos), to_pos = std::max(last, pos);
        const Vertex from = target.vertices[from_pos], to = target.vertices[to_pos];
        if (target.path_bp[to_pos] - target.path_bp[from_pos + 1] > phase_len || read_allele(gapfill_.fragments_[target_others[other]], from, to, other_allele) == UINT32_MAX) continue;
        target_allele.assign(target.vertices.begin() + from_pos + 1, target.vertices.begin() + to_pos);
        if (target_allele == other_allele || std::any_of(other_allele.begin(), other_allele.end(), is_anchor) || target.layout_to_contig_range(gapfill_.paths_[target.path_id], target.path_bp[from_pos], target.path_bp[to_pos + 1]).edited) continue;

        // ------------------------------------------------ Site of the bridge ------------------------------------------------
        const uint32_t bridge_from = read_allele(bridge, from, to, bridge_allele);
        if (bridge_from == UINT32_MAX || (bridge_allele != target_allele && bridge_allele != other_allele)) continue;
        const bool same = bridge_allele == target_allele;
        const uint32_t bridge_to = bridge_from + static_cast<uint32_t>(bridge_allele.size()) + 1;
        if (bridge.layout_to_contig_range(gapfill_.paths_[bridge.path_id], bridge.path_bp[bridge_from], bridge.path_bp[bridge_to + 1]).edited) continue;
        if (std::none_of(bridge_others.begin(), bridge_others.end(), [&](uint32_t id) {
                return read_allele(gapfill_.fragments_[id], from, to, bridge_other_allele) != UINT32_MAX && bridge_other_allele == (same ? other_allele : target_allele);
            })) continue;
        ++(same ? phase.same_sites : phase.opposite_sites);
        phase.sites_bp = before ? edge - target.path_bp[from_pos] : target.path_bp[to_pos + 1] - edge;
    }
}

// Anchor discovery keeps graph order and rejects ambiguous or non-unique bridge intervals.
bool GfaGapfillBoundary::find_anchors_(
    uint32_t left_id, uint32_t right_id, uint32_t bridge_id,
    Boundary& left_boundary, Boundary& right_boundary
) const {
    const GfaGapfill::Fragment& left = gapfill_.fragments_[left_id];
    const GfaGapfill::Fragment& right = gapfill_.fragments_[right_id];
    const GfaGapfill::Fragment& bridge = gapfill_.fragments_[bridge_id];
    GfaGapfill::Candidate candidate;

    // ------------------------------------------------ Check direct target overlap ------------------------------------------------
    // Reject target pairs whose shared nodes imply a large or incorrectly ordered overlap.
    uint64_t left_sum = 0, right_sum = 0, direct_bp = 0;
    uint32_t direct_matches = 0;
    for (uint32_t left_pos = 0; left_pos < left.vertices.size(); ++left_pos) {
        const uint32_t right_pos = right.index_of(left.vertices[left_pos]);
        if (right_pos == UINT32_MAX) continue;
        left_sum += left_pos;
        right_sum += right_pos;
        direct_bp += gapfill_.nodes_[left.vertices[left_pos].node()].length;
        ++direct_matches;
    }
    if (direct_matches > 0) {
        const uint64_t shorter_bp = std::min(left.length, right.length);
        if (shorter_bp == 0 || static_cast<double>(direct_bp) / shorter_bp > gapfill_.params_.max_overlap) {
            return false;
        }
        if (2 * left_sum + direct_matches <= direct_matches * left.vertices.size() || 2 * right_sum + direct_matches >= direct_matches * right.vertices.size()) {
            return false;
        }
    }

    // ------------------------------------------------ Collect shared nodes ------------------------------------------------
    std::vector<std::pair<uint32_t, uint32_t>> left_matches;  // {bridge_pos, left_pos}
    std::vector<std::pair<uint32_t, uint32_t>> right_matches;  // {bridge_pos, right_pos}
    left_matches.reserve(std::min(left.vertices.size(), bridge.vertices.size()));
    right_matches.reserve(std::min(right.vertices.size(), bridge.vertices.size()));

    for (uint32_t bridge_pos = 0; bridge_pos < bridge.vertices.size(); ++bridge_pos) {
        const Vertex vertex = bridge.vertices[bridge_pos];
        const uint32_t left_pos = left.index_of(vertex);
        if (left_pos != UINT32_MAX) left_matches.emplace_back(bridge_pos, left_pos);
        const uint32_t right_pos = right.index_of(vertex);
        if (right_pos != UINT32_MAX) right_matches.emplace_back(bridge_pos, right_pos);
    }
    if (left_matches.empty() || right_matches.empty()) return false;

    // ------------------------------------------------ Find an ordered source/sink pair ------------------------------------------------
    // Without a three-way crossover, retain as much target sequence as
    // possible while keeping source before sink on the spanning bridge.
    GfaGapfill::Candidate ordered;
    bool have_ordered = false;
    uint64_t ordered_retained = 0;
    uint32_t ordered_span = UINT32_MAX;
    std::vector<uint32_t> suffix(right_matches.size());
    suffix.back() = static_cast<uint32_t>(right_matches.size() - 1);
    for (size_t i = right_matches.size() - 1; i > 0; --i) {
        const uint32_t current = static_cast<uint32_t>(i - 1);
        const uint32_t best = suffix[i];
        suffix[current] = right_matches[current].second < right_matches[best].second ? current : best;
    }
    for (const auto& left_match : left_matches) {
        const auto it = std::upper_bound(
            right_matches.begin(), right_matches.end(),
            std::pair<uint32_t, uint32_t>{left_match.first, UINT32_MAX}
        );
        if (it == right_matches.end()) continue;

        const auto& right_match = right_matches[suffix[it - right_matches.begin()]];
        const uint64_t retained = left.path_bp[left_match.second + 1] +
            right.length - right.path_bp[right_match.second];
        const uint32_t span = right_match.first - left_match.first;
        if (!have_ordered || retained > ordered_retained ||
            (retained == ordered_retained && span < ordered_span) ||
            (retained == ordered_retained && span == ordered_span &&
             std::tie(left_match.first, right_match.first) <
             std::tie(ordered.left_boundary.bridge_pos, ordered.right_boundary.bridge_pos))) {
            ordered.left_boundary.target_pos = left_match.second;
            ordered.left_boundary.bridge_pos = left_match.first;
            ordered.right_boundary.bridge_pos = right_match.first;
            ordered.right_boundary.target_pos = right_match.second;
            ordered_retained = retained;
            ordered_span = span;
            have_ordered = true;
        }
    }

    // ------------------------------------------------ Find a three-way crossover ------------------------------------------------
    GfaGapfill::Candidate crossover;
    bool have_crossover = false;
    uint64_t crossover_retained = 0;
    for (const auto& match : left_matches) {
        const uint32_t right_pos = right.index_of(bridge.vertices[match.first]);
        if (right_pos == UINT32_MAX) continue;

        const uint64_t retained = left.path_bp[match.second + 1] +
            right.length - right.path_bp[right_pos + 1];
        if (!have_crossover || retained > crossover_retained ||
            (retained == crossover_retained && match.first < crossover.left_boundary.bridge_pos)) {
            crossover.left_boundary.target_pos = match.second;
            crossover.left_boundary.bridge_pos = match.first;
            crossover.right_boundary.bridge_pos = match.first;
            crossover.right_boundary.target_pos = right_pos;
            crossover_retained = retained;
            have_crossover = true;
        }
    }

    // ------------------------------------------------ Select and validate the boundary ------------------------------------------------
    if (have_crossover) {
        candidate = crossover;
    } else if (have_ordered) {
        candidate = ordered;
    } else {
        return false;
    }

    if (!is_cycle_free_(left_id, right_id, bridge_id, candidate.left_boundary, candidate.right_boundary)) {
        const bool selected_crossover = candidate.left_boundary.bridge_pos == candidate.right_boundary.bridge_pos;
        const GfaGapfill::Candidate* fallback = selected_crossover && have_ordered ? &ordered :
            (!selected_crossover && have_crossover ? &crossover : nullptr);
        if (!fallback || !is_cycle_free_(left_id, right_id, bridge_id, fallback->left_boundary, fallback->right_boundary)) {
            return false;
        }
        candidate = *fallback;
    }

    left_boundary = candidate.left_boundary;
    right_boundary = candidate.right_boundary;
    return true;
}

bool GfaGapfillBoundary::is_cycle_free_(
    uint32_t left_id, uint32_t right_id, uint32_t bridge_id,
    const Boundary& left_boundary, const Boundary& right_boundary
) const {
    const GfaGapfill::Fragment& left = gapfill_.fragments_[left_id];
    const GfaGapfill::Fragment& right = gapfill_.fragments_[right_id];
    const GfaGapfill::Fragment& bridge = gapfill_.fragments_[bridge_id];
    std::unordered_set<NodeId> seen;
    for (uint32_t i = 0; i <= left_boundary.target_pos; ++i) {
        if (!seen.insert(left.vertices[i].node()).second) return false;
    }
    for (uint32_t i = left_boundary.bridge_pos + 1; i < right_boundary.bridge_pos; ++i) {
        if (!seen.insert(bridge.vertices[i].node()).second) return false;
    }
    const bool crossover = left_boundary.bridge_pos == right_boundary.bridge_pos;
    const uint32_t right_begin = right_boundary.target_pos + static_cast<uint32_t>(crossover);
    for (uint32_t i = right_begin; i < right.vertices.size(); ++i) {
        if (!seen.insert(right.vertices[i].node()).second) return false;
    }
    return true;
}

std::pair<uint32_t, uint32_t> GfaGapfillBoundary::phase_region_(
    uint32_t fragment_id,
    uint32_t pos,
    bool before
) const {
    const GfaGapfill::Fragment& fragment = gapfill_.fragments_[fragment_id];
    const uint64_t window = gapfill_.params_.phase_win;
    uint64_t begin_bp = 0;
    uint64_t end_bp = 0;
    if (before) {
        end_bp = fragment.path_bp[pos + 1];
        begin_bp = end_bp > window ? end_bp - window : 0;
    } else {
        begin_bp = fragment.path_bp[pos];
        end_bp = std::min(fragment.length, begin_bp + window);
    }
    if (end_bp <= begin_bp) return {0, 0};

    const auto begin_it = std::lower_bound(fragment.path_bp.begin(), fragment.path_bp.end(), begin_bp);
    const auto end_it = std::upper_bound(fragment.path_bp.begin(), fragment.path_bp.end(), end_bp);
    const uint32_t begin = std::min(
        static_cast<uint32_t>(begin_it - fragment.path_bp.begin()),
        static_cast<uint32_t>(fragment.vertices.size())
    );
    const uint32_t end = end_it == fragment.path_bp.begin() ? 0 : std::min(
        static_cast<uint32_t>(end_it - fragment.path_bp.begin() - 1),
        static_cast<uint32_t>(fragment.vertices.size())
    );
    return end > begin ? std::make_pair(begin, end) : std::make_pair(0u, 0u);
}

GfaGapfillBoundary::PhaseSupport GfaGapfillBoundary::phase_similarity_(
    uint32_t target_id,
    uint32_t target_pos,
    uint32_t bridge_id,
    uint32_t bridge_pos,
    bool before
) const {
    const GfaGapfill::Fragment& target = gapfill_.fragments_[target_id];
    const GfaGapfill::Fragment& bridge = gapfill_.fragments_[bridge_id];
    PhaseSupport support;
    const auto target_region = phase_region_(target_id, target_pos, before);
    const auto bridge_region = phase_region_(bridge_id, bridge_pos, before);
    const uint64_t target_bp = target.bubble_bp[target_region.second] - target.bubble_bp[target_region.first];
    const uint64_t bridge_bp = bridge.bubble_bp[bridge_region.second] - bridge.bubble_bp[bridge_region.first];
    support.target_bp = target_bp;
    support.bridge_bp = bridge_bp;
    if (target_bp == 0 || bridge_bp == 0) return support;

    const GfaGapfill::Fragment* query = &target;
    const GfaGapfill::Fragment* reference = &bridge;
    auto query_region = target_region;
    auto reference_region = bridge_region;
    const auto target_begin = std::lower_bound(
        target.bubble_positions.begin(), target.bubble_positions.end(), target_region.first
    );
    const auto target_end = std::lower_bound(
        target.bubble_positions.begin(), target.bubble_positions.end(), target_region.second
    );
    const auto bridge_begin = std::lower_bound(
        bridge.bubble_positions.begin(), bridge.bubble_positions.end(), bridge_region.first
    );
    const auto bridge_end = std::lower_bound(
        bridge.bubble_positions.begin(), bridge.bubble_positions.end(), bridge_region.second
    );
    if (bridge_end - bridge_begin < target_end - target_begin) {
        query = &bridge;
        reference = &target;
        query_region = bridge_region;
        reference_region = target_region;
    }

    const auto query_begin = std::lower_bound(
        query->bubble_positions.begin(), query->bubble_positions.end(), query_region.first
    );
    const auto query_end = std::lower_bound(
        query->bubble_positions.begin(), query->bubble_positions.end(), query_region.second
    );
    for (auto it = query_begin; it != query_end; ++it) {
        const uint32_t pos = *it;
        const uint32_t reference_pos = reference->index_of(query->vertices[pos]);
        if (reference_pos >= reference_region.first && reference_pos < reference_region.second) {
            support.shared_bp += gapfill_.nodes_[query->vertices[pos].node()].length;
        }
    }
    const uint64_t compared_bp = std::min(target_bp, bridge_bp);
    support.similarity = std::min(1.0, static_cast<double>(support.shared_bp) / compared_bp);
    return support;
}

/* =================================================================================================================
 * GAP BOUNDARY END
 * ================================================================================================================= */
