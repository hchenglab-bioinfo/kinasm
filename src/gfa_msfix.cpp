#include "gfa_msfix.hpp"
#include "gfa_gapfill.hpp"
#include "gfa_gapfill_logger.hpp"
#include "gfa_origin.hpp"

#include "GZ_chunk_reader.hpp"
#include "logger.hpp"
#include "save.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <sstream>
#include <tuple>


namespace {

std::vector<std::string> split_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::istringstream in(line);
    for (std::string field; in >> field;) fields.push_back(std::move(field));
    return fields;
}

// A number of at least min in a table; exits naming the column when it is not one
int64_t to_number(const std::string& text, const std::string& column, const std::string& path, int64_t min = 0) {
    try {
        size_t used = 0;
        const long long value = std::stoll(text, &used);
        if (used == text.size() && value >= min) return value;
    } catch (const std::exception&) {}
    error_stream() << "Invalid " << column << " '" << text << "' in '" << path << "'\n";
    std::exit(1);
}

// Calls on_row(field) for each row of a table under its header line; field(column) is the row's value of a column
template <typename OnRow> void read_table(const std::string& path, const std::vector<std::string>& required, OnRow on_row) {
    std::unordered_map<std::string, size_t> column_of;
    size_t columns = 0;
    GzChunkReader reader(path);
    std::string line;
    for (uint64_t line_no = 1; reader.readLine(line); ++line_no) {
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> fields = split_fields(line);
        if (fields.empty()) continue;
        if (columns == 0) {
            columns = fields.size();
            for (size_t i = 0; i < fields.size(); ++i) column_of.emplace(fields[i], i);
            for (const std::string& column : required) {
                if (column_of.count(column)) continue;
                error_stream() << "Column '" << column << "' is missing in '" << path << "'\n";
                std::exit(1);
            }
            continue;
        }
        if (fields.size() != columns) {
            error_stream() << "Line " << line_no << " of '" << path << "' has " << fields.size() << " fields, the header " << columns << "\n";
            std::exit(1);
        }
        on_row([&](const std::string& column) -> const std::string& { return fields[column_of.at(column)]; });
    }
}

// SN name of a haplotype, e.g. 3C.hap1
std::string haplotype_sn(const std::string& sample, uint8_t hap) {
    return sample + ".hap" + std::to_string(hap);
}

// bp before each vertex of a walk; the last entry is the walk length
std::vector<uint64_t> bp_before(const std::vector<Vertex>& walk, const std::vector<GfaNode>& nodes) {
    std::vector<uint64_t> bp(walk.size() + 1, 0);
    for (size_t i = 0; i < walk.size(); ++i) bp[i + 1] = bp[i] + nodes[walk[i].node()].length;
    return bp;
}

// The vertex of a walk holding a base, given the bp of bp_before()
size_t holding(const std::vector<uint64_t>& bp, uint64_t base) {
    return std::upper_bound(bp.begin(), bp.end(), base) - bp.begin() - 1;
}

// True when a walk visits each node once, as gapfill and msreads need of a contig P line
bool visits_once(const std::vector<Vertex>& walk) {
    std::unordered_set<NodeId> seen;
    seen.reserve(walk.size());
    for (Vertex vertex : walk) {
        if (!seen.insert(vertex.node()).second) return false;
    }
    return true;
}

}  // namespace


// ================================================= Layout =================================================
class GfaMsFix::Layout : public GfaGapfill {
public:
    Layout(GfaGraph&& graph, const MsFixOpts& options)
        : GfaGapfill(GapfillOpts{.min_contig = options.min_contig, .haploid_overlap = options.haploid_overlap, .haploid_dup = options.haploid_dup, .misplaced_overlap = options.misplaced_overlap}) {
        static_cast<GfaGraph&>(*this) = std::move(graph);
        build_fragments_();
        build_graph_order_();
        move_misplaced_contigs_();
    }

    GfaGraph release() { return std::move(static_cast<GfaGraph&>(*this)); }

    bool is_haploid(uint32_t component) const { return haploid_components_.count(component) > 0; }

    std::vector<std::vector<Vertex>> take_duplicate_walks() { return std::move(duplicate_walks_); }

    std::optional<Vertex> anchor_vertex(const std::string& anchor) const {
        if (anchor.size() < 2 || (anchor.back() != '+' && anchor.back() != '-')) return std::nullopt;
        const NodeId node = node_id(std::string_view(anchor).substr(0, anchor.size() - 1));
        if (node == NodeId::none()) return std::nullopt;
        return Vertex(node, anchor.back() == '-');
    }

    bool locate(const Region& region, const std::string& head_name, uint64_t head_contig_bp, const std::string& tail_name, uint64_t tail_contig_bp, Row& row) const {
        const auto key = std::tie(row.sample, region.component);
        const auto lo = std::lower_bound(fragments_.begin(), fragments_.end(), key, [](const Fragment& f, const auto& k) { return std::tie(f.sample, f.component) < k; });
        const auto hi = std::upper_bound(lo, fragments_.end(), key, [](const auto& k, const Fragment& f) { return k < std::tie(f.sample, f.component); });
        const auto named = [&](const std::string& name) {
            return std::find_if(lo, hi, [&](const Fragment& f) { return f.eligible && f.hap == row.hap && original_contig(paths_[f.path_id]) == name; });
        };
        const auto head = named(head_name), tail = named(tail_name);
        if (head == hi || tail == hi) return false;

        std::vector<const Fragment*> contigs{&*head};
        for (auto it = std::next(head); it < tail; ++it) {
            if (it->eligible && it->hap == row.hap && it->layout_end() > contigs.back()->layout_end()) contigs.push_back(&*it);
        }
        if (tail != head) contigs.push_back(&*tail);
        const bool open_left = region.left_anchor == Vertex::none(), open_right = region.right_anchor == Vertex::none();  // an open side reaches the contig end
        const uint32_t first = open_left ? 0 : head->index_of(region.left_anchor);
        const uint32_t last = open_right ? static_cast<uint32_t>(tail->vertices.size()) - 1 : tail->index_of(region.right_anchor);
        if (first == UINT32_MAX || last == UINT32_MAX || (contigs.size() == 1 && first >= last)) return true;  // no contig: they do not walk the anchors, the left one first
        row.left_anchor_path_bp = head->path_bp[first];  // the anchors whole
        row.right_anchor_path_bp = open_right ? UINT64_MAX : tail->path_bp[last + 1] - 1;
        row.begin_path_bp = head->contig_to_layout_bp(paths_[head->path_id], head_contig_bp, true);
        row.end_path_bp = tail->contig_to_layout_bp(paths_[tail->path_id], tail_contig_bp, false);
        for (const Fragment* fragment : contigs) {
            row.contigs.push_back(paths_[fragment->path_id].name);
            row.reverse.push_back(fragment->reverse);
        }
        return true;
    }
};



GfaMsFix::GfaMsFix(CollapseOpts collapse, MsFixOpts options)
    : GfaCtgCollapser(std::move(collapse)), options_(std::move(options)) {}

void GfaMsFix::run(const std::string& command_line) {
    load_regions_();
    place_coassemblies_();

    stage_stream() << "Replacing the low-confidence stretches by complete haplotypes or co-assembled contigs ...\n";
    std::vector<Replacement> replacements;
    uint32_t component = UINT32_MAX;
    for (const Region& region : regions_) {
        if (region.component != component) layout_walks_.clear();
        component = region.component;
        plan_replacements_(region, replacements);
    }
    std::vector<std::vector<Vertex>> vacated = apply_replacements_(replacements);
    vacated.insert(vacated.end(), duplicate_walks_.begin(), duplicate_walks_.end());
    remove_unused_(vacated);
    save_report_(replacements);
    save_to_disk(options_.prefix + ".msfix.gfa.gz", true, false, true, command_line);
    save_to_disk(options_.prefix + ".msfix.noseq.gfa.gz", true, false, false, command_line);

    size_t coassembled = 0;
    for (const Region& region : regions_) coassembled += region.coassembled.size();
    const size_t replaced = std::count_if(replacements.begin(), replacements.end(), [](const Replacement& r) { return r.status == "replaced"; });
    stage_stream() << "msfix summary:\n";
    log_stream() << "  - Co-assembled contigs kept in the graph: " << kept_.size() << " of " << coassembled << '\n';
    log_stream() << "  - Low-confidence stretches replaced: " << replaced << " of " << replacements.size() << " (details in " << options_.prefix << ".msfix.tsv)\n";
    log_stream() << "  - Outputs: " << options_.prefix << ".msfix.{gfa.gz,noseq.gfa.gz,tsv" << (coassembled ? ",collapse.map.gz,paf.gz,all.paf.gz" : "") << "}\n";
}


// ================================================= Regions =================================================
// Reads the co-assembly table (-a) and the msreads regions (-r)
void GfaMsFix::load_regions_() {
    stage_stream() << "Loading msreads regions ...\n";

    // ------------------------------------------ 1. Co-assembly Table (-a) ------------------------------------------
    std::unordered_map<uint32_t, std::vector<std::string>> assemblies;
    read_table(options_.asm_file, {"region", "ctg1", "ctg2"}, [&](const auto& field) {
        assemblies[static_cast<uint32_t>(to_number(field("region"), "region", options_.asm_file))] = {field("ctg1"), field("ctg2")};
    });

    // ------------------------------------------ 2. msreads Regions Table (-r) ------------------------------------------
    {
        Layout layout(std::move(static_cast<GfaGraph&>(*this)), options_);
        const std::string& path = options_.regions_file;
        const auto parse_point = [&](const std::string& point) {
            const size_t colon = point.rfind(':');
            return std::make_pair(point.substr(0, colon), static_cast<uint64_t>(to_number(point.substr(colon + 1, point.size() - colon - 2), "left/right", path)));
        };
        const std::vector<std::string> columns = {"region", "component", "layout_beg", "layout_end", "left_anchor", "right_anchor", "complete", "sample", "hap", "type", "left", "right"};
        read_table(path, columns, [&](const auto& field) {
            const uint32_t id = static_cast<uint32_t>(to_number(field("region"), "region", path));
            if (regions_.empty() || regions_.back().id != id) {
                Region& region = regions_.emplace_back();
                region.id = id;
                region.component = static_cast<uint32_t>(to_number(field("component"), "component", path));
                region.haploid = layout.is_haploid(region.component);
                region.layout_begin = to_number(field("layout_beg"), "layout_beg", path, INT64_MIN);
                region.layout_end = to_number(field("layout_end"), "layout_end", path, INT64_MIN);
                const auto anchor = [&](const std::string& name) {
                    if (name == ".") return Vertex::none();
                    const std::optional<Vertex> vertex = layout.anchor_vertex(name);
                    if (vertex) return *vertex;
                    error_stream() << "Anchor " << name << " of region " << id << " is not in the graph; give the graph msreads used\n";
                    std::exit(1);
                };
                region.left_anchor = anchor(field("left_anchor"));
                region.right_anchor = anchor(field("right_anchor"));
                std::istringstream complete(field("complete"));
                for (std::string sample; std::getline(complete, sample, ';');) {
                    if (sample != ".") region.complete.push_back(sample);
                }
            }
            Region& region = regions_.back();
            Row row;
            row.sample = field("sample");
            row.hap = static_cast<uint8_t>(to_number(field("hap"), "hap", path));
            row.type = field("type");
            row.left = field("left");
            row.right = field("right");
            const auto [head_name, head_contig_bp] = parse_point(row.left);
            const auto [tail_name, tail_contig_bp] = parse_point(row.right);
            if (!layout.locate(region, head_name, head_contig_bp, tail_name, tail_contig_bp, row)) {
                error_stream() << "Contigs of " << haplotype_sn(row.sample, row.hap) << " at region " << id << " are not in the graph as the msreads table names them; give the graph, --min_contig and the misplaced contig options msreads used\n";
                std::exit(1);
            }
            region.rows.push_back(std::move(row));
        });
        duplicate_walks_ = layout.take_duplicate_walks();
        static_cast<GfaGraph&>(*this) = layout.release();
    }
    // ------------------------------------------ 3. Add Co-assembled Contigs to the Graph ------------------------------------------
    for (size_t i = 0; i < paths_.size(); ++i) path_of_[paths_[i].name] = i;

    if (std::any_of(paths_.begin(), paths_.end(), [](const GfaPath& path) { return is_coassembly_name(path.name); })) {
        error_stream() << "The graph holds co-assembled contigs already; give the graph msreads used\n";
        std::exit(1);
    }
    size_t assembled = 0, contigs = 0;
    for (Region& region : regions_) {
        const auto found = assemblies.find(region.id);
        if (found == assemblies.end()) continue;
        add_coassembly_(region, found->second);
        ++assembled;
        contigs += region.coassembled.size();
    }
    for (const auto& [id, gfas] : assemblies) {
        if (std::none_of(regions_.begin(), regions_.end(), [id = id](const Region& region) { return region.id == id; })) warning_stream() << "  ! Region " << id << " of " << options_.asm_file << " is not in the regions table\n";
    }
    // ------------------------------------------ 4. Report ------------------------------------------
    stage_stream() << "Summarizing the regions ...\n";
    log_stream() << "  - Regions: " << regions_.size() << '\n';
    log_stream() << "  - Regions with a co-assembly: " << assembled << " (" << contigs << " contigs)\n";
}

// The contigs of the co-assembly of a region: nodes coasm<region>_<name>, P lines coasm<region>.h<hap>tg<number>l
void GfaMsFix::add_coassembly_(Region& region, const std::vector<std::string>& gfas) {
    const std::string sample = coassembly_sample(region.id);
    std::unordered_set<std::string> names;
    std::string line;
    for (uint8_t hap = 1; hap <= gfas.size(); ++hap) {
        const std::string source = haplotype_sn(sample, hap);
        const uint32_t sn = SN_id_or_add_(source);
        size_t number = 0;
        GzChunkReader reader(gfas[hap - 1]);
        while (reader.readLine(line)) {
            if (line.compare(0, 2, "S\t") != 0) continue;
            std::vector<std::string> fields = split_fields(line);
            if (fields.size() < 3) continue;
            const std::string base = sample + '_' + fields[1];
            std::string node = base;
            for (size_t copy = 2; !names.insert(node).second; ++copy) node = base + '_' + std::to_string(copy);
            const NodeId segment = add_node_(node, fields[2], {sn});
            const std::string contig = sample + '.' + numbered_contig_name(hap, "tg", ++number);
            path_of_[contig] = paths_.size();
            paths_.push_back({contig, {segment.forward()}, source});
            region.coassembled.push_back(contig);
        }
    }
}

// Places the co-assembled contigs into their regions, and keeps those crossing a region both co-assembled haplotypes cross (one on a haploid chromosome)
void GfaMsFix::place_coassemblies_() {
    if (std::all_of(regions_.begin(), regions_.end(), [](const Region& region) { return region.coassembled.empty(); })) return;
    stage_stream() << "Collapsing co-assembled contigs into the graph ...\n";

    std::unordered_map<std::string, std::string> sample_of;
    for (const GfaPath& path : paths_) sample_of.emplace(path.name, path.sample);
    build_component_index(false);

    // ------------------------------------------------ Windows Align ------------------------------------------------
    std::unordered_map<NodeId, int64_t> anchor_layout_bp;
    for (const Region& region : regions_) {
        for (const Vertex anchor : {region.left_anchor, region.right_anchor}) {
            if (anchor != Vertex::none()) anchor_layout_bp.emplace(anchor.node(), INT64_MIN);
        }
    }
    for (const GfaPath& path : paths_) {
        if (!is_global_component_path(path.name)) continue;
        int64_t layout_bp = 0;
        for (Vertex vertex : path.vertices) {
            const auto found = anchor_layout_bp.find(vertex.node());
            if (found != anchor_layout_bp.end()) found->second = layout_bp;
            layout_bp += nodes_[vertex.node()].length;
        }
    }
    const auto backbone_layout_bp = [&](Vertex anchor) { return anchor == Vertex::none() ? INT64_MIN : anchor_layout_bp.at(anchor.node()); };
    std::unordered_map<std::string, uint32_t> components;
    Windows windows;
    for (const Region& region : regions_) {
        const int64_t left_layout_bp = backbone_layout_bp(region.left_anchor), right_layout_bp = backbone_layout_bp(region.right_anchor);
        const int64_t layout_begin = left_layout_bp == INT64_MIN ? region.layout_begin : left_layout_bp;
        const int64_t layout_end = right_layout_bp == INT64_MIN ? region.layout_end : right_layout_bp + static_cast<int64_t>(nodes_[region.right_anchor.node()].length);
        const int64_t ali_flank = static_cast<int64_t>(options_.ali_flank);
        const std::pair<int64_t, int64_t> window{layout_begin - ali_flank, std::max(layout_end, layout_begin + 1) + ali_flank};  // layout bp may be negative
        for (const std::string& contig : region.coassembled) {
            components.emplace(contig, region.component);
            windows.emplace(contig, window);
        }
    }

    // ------------------------------------------------ Place ------------------------------------------------
    const GfaGraph uncollapsed = static_cast<const GfaGraph&>(*this);
    const auto place = [&]() {
        const std::unordered_set<std::string> placed = place_contigs(components, ContigTarget::into, options_.prefix + ".msfix", &windows);
        path_of_.clear();
        for (size_t i = 0; i < paths_.size(); ++i) {
            paths_[i].sample = sample_of[paths_[i].name];
            path_of_[paths_[i].name] = i;
        }
        return placed;
    };
    const std::unordered_set<std::string> placed = place();

    // ------------------------------------------------ Keep ------------------------------------------------
    stage_stream() << "Keeping the co-assemblies whose haplotypes cross their region whole ...\n";
    std::vector<std::vector<std::string>> rows{{"Component", "Region", "Start (Mb)", "End (Mb)", "Hap1 contigs", "Hap2 contigs", "Result"}};
    size_t kept_regions = 0;
    uint32_t component = UINT32_MAX;
    for (const Region& region : regions_) {
        if (region.coassembled.empty()) continue;
        if (region.component != component) layout_walks_.clear();
        component = region.component;
        const auto crosses = [&](const GfaPath& path) {
            const std::vector<uint64_t> path_bp = bp_before(path.vertices, nodes_);
            std::unordered_map<NodeId, size_t> index_on_path;
            for (size_t j = 0; j < path.vertices.size(); ++j) index_on_path.emplace(path.vertices[j].node(), j);
            const auto reaches = [&](const LayoutWalk& walk, size_t from, size_t to, bool leftward, bool run_on, uint64_t edge_bp) {
                for (size_t i = 0; i < to - from; ++i) {
                    const size_t k = leftward ? from + i : to - 1 - i;
                    const auto found = index_on_path.find(walk.vertices[k].node());
                    if (found == index_on_path.end()) continue;
                    const size_t j = found->second;
                    const bool along = path.vertices[j] == walk.vertices[k];
                    const uint64_t out_bp = along == leftward ? path_bp[j] : path_bp.back() - path_bp[j + 1];
                    return !run_on || (leftward ? out_bp + edge_bp >= walk.path_bp[k] : out_bp + walk.path_bp[k + 1] >= edge_bp);
                }
                return false;
            };
            const bool open_left = region.left_anchor == Vertex::none(), open_right = region.right_anchor == Vertex::none();
            bool checked = false;
            for (const Row& row : region.rows) {
                if (row.type == "normal" || row.contigs.empty()) continue;
                const size_t c = row.contigs.size() - 1;
                const LayoutWalk& head = layout_walk_(row.contigs.front(), row.reverse.front());
                const LayoutWalk& tail = layout_walk_(row.contigs[c], row.reverse[c]);
                const auto [head_first, head_last] = anchor_span_(row, 0);
                const auto [tail_first, tail_last] = anchor_span_(row, c);
                const size_t head_to = open_left ? head_last : std::clamp(holding(head.path_bp, row.begin_path_bp), head_first, head_last - 1) + 1;
                const size_t tail_from = open_right ? tail_first : std::clamp(holding(tail.path_bp, std::max<uint64_t>(row.end_path_bp, 1) - 1), tail_first, tail_last - 1);
                const bool lowconf = row.type == "lowconf";
                if (!reaches(head, head_first, head_to, true, open_left && lowconf, row.begin_path_bp) ||
                    !reaches(tail, tail_from, tail_last, false, open_right && lowconf, row.end_path_bp)) return false;
                checked = true;
            }
            return checked;
        };
        std::vector<std::string> crossing[2];
        for (const std::string& contig : region.coassembled) {
            if (!placed.count(contig)) continue;
            const GfaPath& path = paths_[path_of_.at(contig)];
            if (crosses(path)) crossing[path.sample.back() - '1'].push_back(contig);
        }
        const bool hap1 = !crossing[0].empty(), hap2 = !crossing[1].empty(), kept = region.haploid ? hap1 || hap2 : hap1 && hap2;
        rows.push_back({std::to_string(region.component), std::to_string(region.id), format_mb(region.layout_begin, false), format_mb(region.layout_end, true),
                        std::to_string(crossing[0].size()), std::to_string(crossing[1].size()), !kept ? "left out" : region.haploid ? "kept (haploid)" : "kept"});
        if (!kept) continue;
        ++kept_regions;
        for (const std::vector<std::string>& contigs : crossing) kept_.insert(contigs.begin(), contigs.end());
    }
    if (rows.size() > 1) {
        for (const std::string& line : format_table(rows, "nnrrnnl")) log_stream() << line << '\n';
    }
    log_stream() << "  - Regions kept: " << kept_regions << " of " << std::count_if(regions_.begin(), regions_.end(), [](const Region& region) { return !region.coassembled.empty(); }) << "\n";
    if (kept_.size() == placed.size()) return;

    // ------------------------------------------------ Collapse the kept ones alone ------------------------------------------------
    static_cast<GfaGraph&>(*this) = uncollapsed;
    std::erase_if(components, [&](const auto& item) { return !kept_.count(item.first); });
    std::erase_if(windows, [&](const auto& item) { return !kept_.count(item.first); });
    stage_stream() << "Collapsing the kept co-assembled contigs into the graph again ...\n";
    place();
}


// ================================================= Replace =================================================
// The walk of a source over a row's stretch, between the nearest nodes they share around it (open side: to the source end); status no_span without one
GfaMsFix::Replacement GfaMsFix::find_walk_(const Region& region, const Row& row, const Source& source, NodeIndexes& index_on_sources) {
    const bool open_left = region.left_anchor == Vertex::none(), open_right = region.right_anchor == Vertex::none();
    const LayoutWalk& own = layout_walk_(row.contigs.front(), row.reverse.front());
    const auto [first, last] = anchor_span_(row, 0);
    const size_t begin = std::clamp(holding(own.path_bp, row.begin_path_bp), first, last - 1), end = std::clamp(holding(own.path_bp, row.end_path_bp - 1), begin, last - 1);  // the stretch
    const std::vector<Vertex>& source_walk = layout_walk_(*source.contig, source.against).vertices;
    std::unordered_map<NodeId, size_t>& index_on_source = index_on_sources[*source.contig];
    if (index_on_source.empty()) {
        for (size_t k = source.span.first; k < std::min(source.span.second, source_walk.size()); ++k) index_on_source.emplace(source_walk[k].node(), k);
    }
    const auto shared = [&](size_t k) {
        const auto found = index_on_source.find(own.vertices[k].node());
        return found != index_on_source.end() && (!source.row || source_walk[found->second] == own.vertices[k]);
    };
    Replacement none{.region = &region, .row = &row, .status = "no_span"};
    size_t from = begin;
    while (from > first && !shared(from)) --from;
    const bool shared_before = shared(from);
    if (!shared_before && !open_left) return none;
    size_t to = shared_before ? std::max(end, from + 1) : end;
    while (to < last && !shared(to)) ++to;
    const bool shared_after = to < last;
    if (!shared_after && (!open_right || !shared_before)) return none;
    if (!shared_after) to = last - 1;

    // ------------------------------------------------ The source along the contig ------------------------------------------------
    const Vertex pivot = own.vertices[shared_before ? from : to];
    const bool forward = source_walk[index_on_source.at(pivot.node())] == pivot;
    const size_t n = source_walk.size();
    const auto along = [&](size_t k) { return forward ? source_walk[k] : source_walk[n - 1 - k].flip(); };
    const auto index_along = [&](size_t k) { return forward ? index_on_source.at(own.vertices[k].node()) : n - 1 - index_on_source.at(own.vertices[k].node()); };
    const size_t h = shared_before ? index_along(from) : 0, t = shared_after ? index_along(to) : n - 1;
    if (h > t || (shared_before && along(h) != own.vertices[from]) || (shared_after && along(t) != own.vertices[to])) return none;
    std::vector<Vertex> walk;
    uint64_t walk_bp = 0;
    walk.reserve(t - h + 1);
    for (size_t k = h; k <= t; ++k) {
        walk.push_back(along(k));
        walk_bp += nodes_[walk.back().node()].length;
    }
    const uint64_t shared_bp = (shared_before ? nodes_[own.vertices[from].node()].length : 0) + (shared_after ? nodes_[own.vertices[to].node()].length : 0);  // the shared nodes stay
    if ((!shared_before && walk_bp - shared_bp < own.path_bp[to]) || (!shared_after && walk_bp - shared_bp < own.path_bp.back() - own.path_bp[from + 1])) return none;  // it falls short of the contig
    const bool same = std::equal(walk.begin(), walk.end(), own.vertices.begin() + from, own.vertices.begin() + to + 1);
    return Replacement{.region = &region, .row = &row, .status = same ? "unchanged" : "replaced", .source = *source.contig, .walk = std::move(walk), .from = from, .to = to,
                       .old_bp = own.path_bp[to + 1] - own.path_bp[from] - shared_bp, .new_bp = walk_bp - shared_bp};
}

// The layout walk of a contig with the replacements of a list put in by position; the later of two overlapping ones is marked overlap and left out
std::vector<Vertex> GfaMsFix::patch_walk_(const std::string& contig, bool against, std::vector<Replacement*>& list) {
    std::sort(list.begin(), list.end(), [](const Replacement* a, const Replacement* b) { return std::tie(a->from, b->to) < std::tie(b->from, a->to); });  // the longest first from one vertex
    const std::vector<Vertex>& vertices = layout_walk_(contig, against).vertices;
    std::vector<Vertex> walk;
    size_t next = 0;
    for (Replacement* replacement : list) {
        const bool shares_anchor = replacement->from + 1 == next;
        if (replacement->from + 1 < next || (shares_anchor && walk.back() != vertices[replacement->from])) {
            replacement->status = "overlap";
            continue;
        }
        if (shares_anchor) walk.pop_back();
        else walk.insert(walk.end(), vertices.begin() + next, vertices.begin() + replacement->from);
        walk.insert(walk.end(), replacement->walk.begin(), replacement->walk.end());
        next = replacement->to + 1;
    }
    walk.insert(walk.end(), vertices.begin() + next, vertices.end());
    return walk;
}

// Plans each low-confidence stretch: the walk of the paired haplotype of the best-scoring complete sample the genotype rule allows, else of a co-assembled contig; a sample the rule allows no donor keeps them all (status genotype)
void GfaMsFix::plan_replacements_(const Region& region, std::vector<Replacement>& replacements) {
    NodeIndexes index_on_sources;
    const bool anchored = region.left_anchor != Vertex::none() && region.right_anchor != Vertex::none();
    const auto find_room = [&](const Row& row) {
        const LayoutWalk& walk = layout_walk_(row.contigs.front(), row.reverse.front());
        const auto [first, last] = anchor_span_(row, 0);
        return std::pair{walk.path_bp[first], walk.path_bp.back() - walk.path_bp[last]};
    };
    const auto find_window = [&](const Row& row, uint64_t before, uint64_t after) {
        const LayoutWalk& walk = layout_walk_(row.contigs.front(), row.reverse.front());
        const auto [first, last] = anchor_span_(row, 0);
        const uint64_t from = walk.path_bp[first] - before, to = walk.path_bp[last] + after;
        Window window;
        for (size_t k = holding(walk.path_bp, from); k < walk.vertices.size() && walk.path_bp[k] < to; ++k) {
            window[walk.vertices[k]] = std::min(walk.path_bp[k + 1], to) - std::max(walk.path_bp[k], from);
        }
        return window;
    };
    std::vector<Source> complete_sources, coasm_sources;
    for (const Row& row : region.rows) {
        if (row.contigs.size() != 1 || !std::count(region.complete.begin(), region.complete.end(), row.sample)) continue;
        complete_sources.push_back({&row.contigs.front(), row.reverse.front(), anchor_span_(row, 0), &row});
    }
    for (const std::string& contig : region.coassembled) {
        if (kept_.count(contig)) coasm_sources.push_back({&contig, false, {0, SIZE_MAX}, nullptr});
    }

    // ------------------------------------------------ Stretches ------------------------------------------------
    // A stretch with a gap is left to gapfill (gap), one on several contigs has no anchor (no_anchor), the others no walk yet (no_span)
    std::unordered_map<const Row*, size_t> stretch_of;
    for (const Row& row : region.rows) {
        if (row.type.find("lowconf") == std::string::npos) continue;
        stretch_of[&row] = replacements.size();
        replacements.push_back({.region = &region, .row = &row, .status = row.type != "lowconf" ? "gap" : row.contigs.size() != 1 ? "no_anchor" : "no_span"});
    }
    const auto mark_conflicting_walks = [&](std::vector<Replacement>& planned) {
        std::map<std::string, bool> contigs;
        for (const Replacement& replacement : planned) contigs.emplace(replacement.row->contigs.front(), replacement.row->reverse.front());
        for (const auto& [contig, against] : contigs) {
            std::vector<Replacement*> earlier;
            for (Replacement& other : replacements) {
                if (other.status == "replaced" && other.row->contigs.front() == contig) earlier.push_back(&other);
            }
            std::vector<Replacement*> list = earlier;
            for (Replacement& replacement : planned) {
                if (replacement.status == "replaced" && replacement.row->contigs.front() == contig) list.push_back(&replacement);
            }
            const bool loops = !visits_once(patch_walk_(contig, against, list));
            bool displaced = false;
            for (Replacement* other : earlier) {
                displaced = displaced || other->status == "overlap";
                other->status = "replaced";
            }
            for (Replacement& replacement : planned) {
                if ((loops || displaced) && replacement.status == "replaced" && replacement.row->contigs.front() == contig) replacement.status = displaced ? "overlap" : "loop";
            }
        }
    };

    // ------------------------------------------------ Genotypes ------------------------------------------------
    // A sample's genotype: the bp between the anchors of each of its haplotypes, both off a haploid chromosome, each on one contig without a gap
    const auto measure_interior = [&](const Row& row) {
        const LayoutWalk& walk = layout_walk_(row.contigs.front(), row.reverse.front());
        const auto [first, last] = anchor_span_(row, 0);
        return walk.path_bp[last - 1] - walk.path_bp[first + 1];
    };
    std::map<std::string, std::map<uint8_t, uint64_t>> genotypes;
    if (anchored) {
        std::unordered_set<std::string> unknown;
        for (const Row& row : region.rows) {
            if (row.contigs.size() == 1 && row.type.find("gap") == std::string::npos) genotypes[row.sample][row.hap] = measure_interior(row);
            else unknown.insert(row.sample);
        }
        std::erase_if(genotypes, [&](const auto& item) { return unknown.count(item.first) || (!region.haploid && item.second.size() < 2); });
    }
    const auto match_lengths = [&](uint64_t a, uint64_t b) { return std::max(a, b) - std::min(a, b) <= std::max<double>(options_.genotype_tol_bp, options_.genotype_tol_frac * std::max(a, b)); };
    const auto has_genotype = [&](const std::string& sample, const std::vector<uint64_t>& bp) {
        return std::any_of(genotypes.begin(), genotypes.end(), [&](const auto& item) {
            const auto& [other_sample, haps] = item;
            std::vector<uint64_t> other;
            for (const auto& [hap, length] : haps) other.push_back(length);
            if (other_sample == sample || other.size() != bp.size()) return false;
            return bp.size() == 1 ? match_lengths(bp[0], other[0]) : (match_lengths(bp[0], other[0]) && match_lengths(bp[1], other[1])) || (match_lengths(bp[0], other[1]) && match_lengths(bp[1], other[0]));
        });
    };
    const auto allows_replacement = [&](const std::string& sample, const std::vector<Replacement>& planned) {
        std::map<uint8_t, std::pair<uint64_t, int64_t>> changes;
        for (const Replacement& replacement : planned) {
            if (replacement.status != "replaced") continue;
            auto& [bp, added] = changes.try_emplace(replacement.row->hap, measure_interior(*replacement.row), 0).first->second;
            added += static_cast<int64_t>(replacement.new_bp) - static_cast<int64_t>(replacement.old_bp);
        }
        if (std::all_of(changes.begin(), changes.end(), [&](const auto& item) { const auto& [bp, added] = item.second; return match_lengths(bp, bp + added); })) return true;
        if (!genotypes.count(sample)) return false;
        std::vector<uint64_t> before, after;
        for (const auto& [hap, bp] : genotypes.at(sample)) {
            before.push_back(bp);
            after.push_back(bp + (changes.count(hap) ? changes.at(hap).second : 0));
        }
        return !has_genotype(sample, before) && has_genotype(sample, after);
    };

    // ------------------------------------------------ Donors ------------------------------------------------
    const auto score_donor = [&](const Row* target, const Source& donor) {
        if (!target) return int64_t{0};
        const auto [target_before, target_after] = find_room(*target);
        const auto [donor_before, donor_after] = find_room(*donor.row);
        const uint64_t before = std::min({options_.pair_flank, target_before, donor_before}), after = std::min({options_.pair_flank, target_after, donor_after});
        const Window target_window = find_window(*target, before, after);
        int64_t shared_bp = 0, donor_bp = 0;
        for (const auto& [vertex, length] : find_window(*donor.row, before, after)) {
            donor_bp += length;
            const auto found = target_window.find(vertex);
            if (found != target_window.end()) shared_bp += std::min(length, found->second);
        }
        return 2 * shared_bp - donor_bp;
    };
    std::map<std::string, std::array<const Source*, 2>> donors;
    for (const Source& source : complete_sources) donors[source.row->sample][source.row->hap - 1] = &source;
    for (auto& [sample, haps] : donors) {
        if (region.haploid && !haps[0]) haps[0] = haps[1];
        if (region.haploid && !haps[1]) haps[1] = haps[0];
    }
    std::unordered_set<std::string> decided;
    for (const Row& row : region.rows) {
        if (row.type != "lowconf" || row.contigs.size() != 1 || donors.empty() || !decided.insert(row.sample).second) continue;
        std::array<const Row*, 2> targets{};
        for (const Row& other : region.rows) {
            if (other.sample != row.sample || targets[other.hap - 1] || other.contigs.size() != 1 || other.type.find("gap") != std::string::npos) continue;
            targets[other.hap - 1] = &other;
        }
        std::vector<std::pair<int64_t, std::array<const Source*, 2>>> ranked;
        for (const auto& [sample, haps] : donors) {
            const int64_t straight = score_donor(targets[0], *haps[0]) + score_donor(targets[1], *haps[1]);
            const int64_t swapped = score_donor(targets[0], *haps[1]) + score_donor(targets[1], *haps[0]);
            ranked.emplace_back(std::max(straight, swapped), swapped > straight ? std::array{haps[1], haps[0]} : haps);
        }
        std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        bool filled = false;
        for (const auto& [score, pair] : ranked) {
            std::vector<Replacement> planned;
            for (const Row& other : region.rows) {
                if (other.sample == row.sample && other.type == "lowconf" && other.contigs.size() == 1) planned.push_back(find_walk_(region, other, *pair[other.hap - 1], index_on_sources));
            }
            mark_conflicting_walks(planned);
            if (anchored && !allows_replacement(row.sample, planned)) continue;
            for (Replacement& replacement : planned) replacements[stretch_of.at(replacement.row)] = std::move(replacement);
            filled = true;
            break;
        }
        for (const Row& other : region.rows) {
            if (!filled && other.sample == row.sample && other.type == "lowconf" && other.contigs.size() == 1) replacements[stretch_of.at(&other)].status = "genotype";
        }
    }

    // ------------------------------------------------ Co-assembled contigs ------------------------------------------------
    for (const Row& row : region.rows) {
        if (coasm_sources.empty() || !stretch_of.count(&row) || replacements[stretch_of.at(&row)].status != "no_span") continue;
        const LayoutWalk& own = layout_walk_(row.contigs.front(), row.reverse.front());
        const auto [first, last] = anchor_span_(row, 0);
        const size_t begin = std::clamp(holding(own.path_bp, row.begin_path_bp), first, last - 1), end = std::clamp(holding(own.path_bp, row.end_path_bp - 1), begin, last - 1);  // the stretch

        // ------------------------------------------------ The other haplotype ------------------------------------------------
        std::unordered_set<NodeId> own_nodes, mate_nodes;
        for (size_t k = first; k < last; ++k) own_nodes.insert(own.vertices[k].node());
        const Row* mate = nullptr;
        std::vector<const Replacement*> moved;
        bool mate_later = false;
        for (const Row& other : region.rows) {
            if (other.sample != row.sample || other.hap == row.hap) continue;
            mate = &other;
            if (!stretch_of.count(&other)) continue;
            const Replacement& done = replacements[stretch_of.at(&other)];
            if (done.status == "no_span" && &other > &row) mate_later = true;
            else if (done.status == "replaced") moved.push_back(&done);
        }
        if (mate && !mate_later) {
            for (size_t c = 0; c < mate->contigs.size(); ++c) {
                const LayoutWalk& walk = layout_walk_(mate->contigs[c], mate->reverse[c]);
                const auto [from, to] = anchor_span_(*mate, c);
                for (size_t k = from; k < to; ++k) {
                    if (std::none_of(moved.begin(), moved.end(), [&](const Replacement* stretch) { return k >= stretch->from && k <= stretch->to; })) mate_nodes.insert(walk.vertices[k].node());
                }
            }
            for (const Replacement* stretch : moved) {
                for (Vertex vertex : stretch->walk) mate_nodes.insert(vertex.node());
            }
        }

        // ------------------------------------------------ Walks ------------------------------------------------
        std::vector<Replacement> planned(1, replacements[stretch_of.at(&row)]);
        uint64_t best_mate_bp = 0, best_kept_bp = 0;
        for (const Source& source : coasm_sources) {
            Replacement replacement = find_walk_(region, row, source, index_on_sources);
            if (replacement.walk.empty()) continue;
            std::unordered_set<NodeId> walk_nodes;
            uint64_t mate_bp = 0, kept_bp = 0;
            for (Vertex vertex : replacement.walk) {
                const NodeId node = vertex.node();
                if (walk_nodes.insert(node).second && !own_nodes.count(node) && mate_nodes.count(node)) mate_bp += nodes_[node].length;
            }
            for (size_t k = begin; k <= end; ++k) kept_bp += walk_nodes.count(own.vertices[k].node()) ? nodes_[own.vertices[k].node()].length : 0;
            if (!planned.front().walk.empty() && (mate_bp > best_mate_bp || (mate_bp == best_mate_bp && kept_bp <= best_kept_bp))) continue;
            best_mate_bp = mate_bp;
            best_kept_bp = kept_bp;
            planned.front() = std::move(replacement);
        }
        mark_conflicting_walks(planned);
        replacements[stretch_of.at(&row)] = std::move(planned.front());
    }
}


// ================================================= Patch =================================================
std::vector<std::vector<Vertex>> GfaMsFix::apply_replacements_(std::vector<Replacement>& replacements) {
    std::unordered_map<std::string, std::vector<Replacement*>> stretches;
    for (Replacement& replacement : replacements) {
        if (replacement.status == "replaced") stretches[replacement.row->contigs.front()].push_back(&replacement);
    }
    std::vector<std::vector<Vertex>> vacated;
    std::vector<uint8_t> touched(nodes_.size(), 0);
    std::unordered_map<std::string, std::vector<Vertex>> rebuilt;
    std::unordered_map<std::string, std::vector<PathEdit>> bp_edits;

    // ------------------------------------------------ Rebuild the contigs ------------------------------------------------
    for (auto& [contig, list] : stretches) {
        const bool against = list.front()->row->reverse.front();
        const LayoutWalk& own = layout_walk_(contig, against);
        const std::vector<Vertex>& vertices = own.vertices;
        std::vector<Vertex> walk = patch_walk_(contig, against, list);
        const uint64_t length = own.path_bp.back();
        for (const Replacement* replacement : list) {
            vacated.emplace_back(vertices.begin() + replacement->from, vertices.begin() + replacement->to + 1);
            for (Vertex vertex : vacated.back()) touched[vertex.node()] = 1;
            for (Vertex vertex : replacement->walk) touched[vertex.node()] = 1;
            for (const PathEdit& edit : find_path_edits(vacated.back(), replacement->walk, own.path_bp[replacement->from], nodes_)) {  // along the layout: the P line runs the other way when against it
                bp_edits[contig].push_back(against ? PathEdit{length - edit.end, length - edit.begin, edit.length} : edit);
            }
        }
        std::sort(bp_edits[contig].begin(), bp_edits[contig].end(), [](const PathEdit& a, const PathEdit& b) { return a.begin < b.begin; });
        if (against) reverse_walk(walk);
        rebuilt[contig] = std::move(walk);
    }

    // ------------------------------------------------ Co-assemblies not kept ------------------------------------------------
    std::unordered_set<std::string> dropped;
    for (const Region& region : regions_) {
        for (const std::string& contig : region.coassembled) {
            const std::vector<Vertex>& vertices = paths_[path_of_.at(contig)].vertices;
            for (Vertex vertex : vertices) touched[vertex.node()] = 1;
            if (kept_.count(contig)) continue;
            dropped.insert(contig);
            vacated.push_back(vertices);
        }
    }

    // ------------------------------------------------ SN tags ------------------------------------------------
    std::unordered_set<uint32_t> haplotypes;
    for (const GfaPath& path : paths_) {
        if (!is_component_path(path.name) && !path.sample.empty()) haplotypes.insert(SN_id_or_add_(path.sample));
    }
    std::erase_if(paths_, [&](const GfaPath& path) { return dropped.count(path.name) > 0; });
    for (GfaPath& path : paths_) {
        const auto found = rebuilt.find(path.name);
        if (found == rebuilt.end()) continue;
        path.vertices = std::move(found->second);
        record_path_edits(path, bp_edits.at(path.name));
    }
    path_of_.clear();
    layout_walks_.clear();

    std::vector<std::pair<const GfaPath*, uint32_t>> contigs;
    for (const GfaPath& path : paths_) {
        if (!is_component_path(path.name) && !path.sample.empty()) contigs.emplace_back(&path, SN_id_or_add_(path.sample));
    }
    for (uint32_t node = 0; node < nodes_.size(); ++node) {
        if (touched[node]) std::erase_if(nodes_[node].sample_ids, [&](uint32_t id) { return haplotypes.count(id) > 0; });
    }
    for (const auto& [path, id] : contigs) {
        for (Vertex vertex : path->vertices) {
            if (!touched[vertex.node()]) continue;
            std::vector<uint32_t>& ids = nodes_[vertex.node()].sample_ids;
            const auto pos = std::lower_bound(ids.begin(), ids.end(), id);
            if (pos == ids.end() || *pos != id) ids.insert(pos, id);
        }
    }
    return vacated;
}

// Removes the nodes and links of the vacated walks that no contig P line walks any more
void GfaMsFix::remove_unused_(const std::vector<std::vector<Vertex>>& vacated) {
    stage_stream() << "Removing the nodes and links no haplotype walks any more ...\n";
    std::vector<uint8_t> on_vacated(nodes_.size(), 0);
    for (const std::vector<Vertex>& walk : vacated) {
        for (Vertex vertex : walk) on_vacated[vertex.node()] = 1;
    }
    std::vector<uint8_t> walked(nodes_.size(), 0);
    std::unordered_set<uint64_t> walked_links;
    for (const GfaPath& path : paths_) {
        if (is_component_path(path.name)) continue;
        for (size_t i = 0; i < path.vertices.size(); ++i) {
            walked[path.vertices[i].node()] = 1;
            if (i == 0) continue;
            const Vertex from = path.vertices[i - 1], to = path.vertices[i];
            if (on_vacated[from.node()] || on_vacated[to.node()]) walked_links.insert(link_key(from, to));
        }
    }
    std::vector<uint8_t> unused_nodes(nodes_.size(), 0);
    std::unordered_set<uint64_t> unused_links;
    for (const std::vector<Vertex>& walk : vacated) {
        for (size_t i = 0; i < walk.size(); ++i) {
            const NodeId node = walk[i].node();
            if (!walked[node] && !nodes_[node].deleted) unused_nodes[node] = 1;
            if (i > 0 && !walked_links.count(link_key(walk[i - 1], walk[i]))) unused_links.insert(link_key(walk[i - 1], walk[i]));
        }
    }
    const auto unused_link = [&](Vertex from, Vertex to) { return unused_links.count(link_key(from, to)) > 0; };

    std::erase_if(paths_, [&](const GfaPath& path) {
        if (!is_component_path(path.name)) return false;
        bool through = false;
        for (size_t i = 0; i < path.vertices.size() && !through; ++i) {
            through = unused_nodes[path.vertices[i].node()] || (i > 0 && unused_link(path.vertices[i - 1], path.vertices[i]));
        }
        return through;
    });

    for (GfaArc& arc : arcs_) {
        if (!arc.deleted && unused_link(arc.source, arc.target)) arc.deleted = true;  // both strands of the link are unused, so add_complement_arcs_() cannot bring it back
    }
    for (uint32_t node = 0; node < nodes_.size(); ++node) {
        if (unused_nodes[node]) delete_node_(NodeId(node));
    }
    rebuild_after_edits_();
    rebuild_component_paths();
}

// One row per low-confidence stretch: its status, the contig replacing it, and bp between its nodes before and after
void GfaMsFix::save_report_(const std::vector<Replacement>& replacements) const {
    SAVE tsv(options_.prefix + ".msfix.tsv");
    tsv.save("region\tcomponent\tsample\thap\tleft\tright\tstatus\tsource\told_bp\tnew_bp\n");
    for (const Replacement& replacement : replacements) {
        const Row& row = *replacement.row;
        tsv.save(
            std::to_string(replacement.region->id) + '\t' + std::to_string(replacement.region->component) + '\t' + row.sample + '\t' + std::to_string(row.hap) + '\t' + row.left + '\t' + row.right + '\t' +
            replacement.status + '\t' + (replacement.source.empty() ? "." : replacement.source) + '\t' +
            (replacement.walk.empty() ? ".\t." : std::to_string(replacement.old_bp) + '\t' + std::to_string(replacement.new_bp)) + '\n'
        );
    }
}

// Vertices [first, last) of contig c of a row from the left anchor of its region to the right one; an open side reaches the contig end
std::pair<size_t, size_t> GfaMsFix::anchor_span_(const Row& row, size_t c) {
    const LayoutWalk& walk = layout_walk_(row.contigs[c], row.reverse[c]);
    const bool has_left_anchor = c == 0, has_right_anchor = c + 1 == row.contigs.size() && row.right_anchor_path_bp != UINT64_MAX;  // the contig holds them
    if (walk.path_bp.back() <= std::max(has_left_anchor ? row.left_anchor_path_bp : 0, has_right_anchor ? row.right_anchor_path_bp : 0)) {
        error_stream() << "Contig " << row.contigs[c] << " lost sequence in the collapse of the co-assembled contigs\n";
        std::exit(1);
    }
    return {has_left_anchor ? holding(walk.path_bp, row.left_anchor_path_bp) : 0, has_right_anchor ? holding(walk.path_bp, row.right_anchor_path_bp) + 1 : walk.vertices.size()};
}

// A P line along the layout, as the graph has it now
const GfaMsFix::LayoutWalk& GfaMsFix::layout_walk_(const std::string& contig, bool reverse) {
    const auto [item, inserted] = layout_walks_.try_emplace(contig);
    LayoutWalk& walk = item->second;
    if (!inserted) return walk;
    const GfaPath& path = paths_[path_of_.at(contig)];
    walk.vertices = path.vertices;
    if (reverse) reverse_walk(walk.vertices);
    walk.path_bp = bp_before(walk.vertices, nodes_);
    return walk;
}
