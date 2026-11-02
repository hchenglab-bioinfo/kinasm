#include "gfa_msfix.hpp"
#include "gfa_gapfill.hpp"
#include "gfa_origin.hpp"

#include "GZ_chunk_reader.hpp"
#include "logger.hpp"
#include "save.hpp"

#include <algorithm>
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
// The contig layout as gapfill and msreads lay it out, misplaced contigs moved onto their haplotype; it borrows the graph until release(), which keeps the moves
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

    // True on a component where a haploid chromosome moved onto one haplotype
    bool is_haploid(uint32_t component) const { return haploid_components_.count(component) > 0; }

    // The copies the haploid duplicate removal gave up, along the layout
    std::vector<std::vector<Vertex>> take_duplicate_walks() { return std::move(duplicate_walks_); }

    // Vertex of an anchor written "name+" or "name-"; none when the graph has no such node
    std::optional<Vertex> anchor_vertex(const std::string& anchor) const {
        if (anchor.size() < 2 || (anchor.back() != '+' && anchor.back() != '-')) return std::nullopt;
        const NodeId node = node_id(std::string_view(anchor).substr(0, anchor.size() - 1));
        if (node == NodeId::none()) return std::nullopt;
        return Vertex(node, anchor.back() == '-');
    }

    // The contigs of a haplotype from the first to the last the msreads table names, and its stretch there; false when they are missing
    bool locate(const Region& region, const std::string& head_name, uint64_t head_contig_bp, const std::string& tail_name, uint64_t tail_contig_bp, Row& row) const {
        // fragments_ are sorted by sample, component and layout start
        const auto key = std::tie(row.sample, region.component);
        const auto lo = std::lower_bound(fragments_.begin(), fragments_.end(), key, [](const Fragment& f, const auto& k) { return std::tie(f.sample, f.component) < k; });
        const auto hi = std::upper_bound(lo, fragments_.end(), key, [](const auto& k, const Fragment& f) { return k < std::tie(f.sample, f.component); });
        const auto named = [&](const std::string& name) {
            return std::find_if(lo, hi, [&](const Fragment& f) { return f.eligible && f.hap == row.hap && original_contig(paths_[f.path_id]) == name; });
        };
        const auto head = named(head_name), tail = named(tail_name);
        if (head == hi || tail == hi) return false;

        // The first, those between it and the last reaching ever further along the layout, and the last
        const auto layout_end = [](const Fragment& fragment) { return fragment.layout_start + static_cast<int64_t>(fragment.length); };
        std::vector<const Fragment*> contigs{&*head};
        for (auto it = std::next(head); it < tail; ++it) {
            if (it->eligible && it->hap == row.hap && layout_end(*it) > layout_end(*contigs.back())) contigs.push_back(&*it);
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

    log_stream() << "Replacing the low-confidence stretches by complete haplotypes or co-assembled contigs ...\n\n";
    std::vector<Replacement> replacements;
    uint32_t component = UINT32_MAX;
    for (const Region& region : regions_) {
        if (region.component != component) layout_walks_.clear();  // a contig walk is only reused within its component
        component = region.component;
        replace_lowconf_(region, replacements);
    }
    std::vector<std::vector<Vertex>> vacated = apply_replacements_(replacements);
    vacated.insert(vacated.end(), duplicate_walks_.begin(), duplicate_walks_.end());  // and the copies the haploid duplicate removal gave up
    remove_unused_(vacated);
    save_report_(replacements);
    save_to_disk(options_.prefix + ".msfix.gfa", true, false, true, command_line);
    save_to_disk(options_.prefix + ".msfix.noseq.gfa", true, false, false, command_line);

    size_t coassembled = 0;
    for (const Region& region : regions_) coassembled += region.coassembled.size();
    const size_t replaced = std::count_if(replacements.begin(), replacements.end(), [](const Replacement& r) { return r.status == "replaced"; });
    log_stream() << "msfix summary:\n";
    log_stream() << "  - Co-assembled contigs kept in the graph: " << kept_.size() << " of " << coassembled << '\n';
    log_stream() << "  - Low-confidence stretches replaced: " << replaced << " of " << replacements.size() << " (details in " << options_.prefix << ".msfix.tsv)\n";
    log_stream() << "  - Outputs: " << options_.prefix << ".msfix.{gfa,noseq.gfa,tsv" << (coassembled ? ",collapse.map,paf,all.paf" : "") << "}\n\n";
}


// ================================================= Regions =================================================
// read -a and -l
void GfaMsFix::load_regions_() {
    log_stream() << "Loading msreads regions ...\n\n";

    // ------------------------------------------ 1. Co-assembly Table (-a) ------------------------------------------
    // Such as: assemblies[2] = {"region2/asm.hap1.gfa", "region2/asm.hap2.gfa"}
    std::unordered_map<uint32_t, std::vector<std::string>> assemblies;  // region -> ctg1 and ctg2 GFA
    read_table(options_.asm_file, {"region", "ctg1", "ctg2"}, [&](const auto& field) {
        assemblies[static_cast<uint32_t>(to_number(field("region"), "region", options_.asm_file))] = {field("ctg1"), field("ctg2")};
    });

    // ------------------------------------------ 2. msreads Regions Table (-l) ------------------------------------------
    {
        Layout layout(std::move(static_cast<GfaGraph&>(*this)), options_);
        const std::string& path = options_.regions_file;
        const auto parse_point = [&](const std::string& point) {  // "contig:bp+" -> contig, bp
            const size_t colon = point.rfind(':');
            return std::make_pair(point.substr(0, colon), static_cast<uint64_t>(to_number(point.substr(colon + 1, point.size() - colon - 2), "left/right", path)));
        };
        const std::vector<std::string> columns = {"region", "component", "layout_beg", "layout_end", "left_anchor", "right_anchor", "complete", "sample", "hap", "type", "left", "right"};
        read_table(path, columns, [&](const auto& field) {
            const uint32_t id = static_cast<uint32_t>(to_number(field("region"), "region", path));
            if (regions_.empty() || regions_.back().id != id) {  // rows of one region are consecutive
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
                std::istringstream complete(field("complete"));  // "3C;3Q", or "."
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

    // The co-assembled contigs take node names of their own, so the graph must hold none yet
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
    log_stream() << "Summarizing the regions ...\n";
    log_stream() << "  - Regions: " << regions_.size() << '\n';
    log_stream() << "  - Regions with a co-assembly: " << assembled << " (" << contigs << " contigs)\n\n";
}

// The contigs of the co-assembly of a region: nodes coasm<region>_<name>, P lines coasm<region>.h<hap>tg<number>l
void GfaMsFix::add_coassembly_(Region& region, const std::vector<std::string>& gfas) {
    const std::string sample = coassembly_sample(region.id);
    std::unordered_set<std::string> names;  // node names taken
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
            const std::string base = sample + '_' + fields[1];  // S line, such as: coasm2_h1tg000001l
            std::string node = base;
            for (size_t copy = 2; !names.insert(node).second; ++copy) node = base + '_' + std::to_string(copy);
            const NodeId segment = add_node_(node, fields[2], {sn});
            const std::string contig = sample + '.' + numbered_contig_name(hap, "tg", ++number);  // P line, such as: coasm2.h1tg000001l
            path_of_[contig] = paths_.size();
            paths_.push_back({contig, {segment.forward()}, source});
            region.coassembled.push_back(contig);
        }
    }
}

// Places the co-assembled contigs into their regions, and keeps those crossing a region both co-assembled haplotypes cross (one on a haploid chromosome)
void GfaMsFix::place_coassemblies_() {
    if (std::all_of(regions_.begin(), regions_.end(), [](const Region& region) { return region.coassembled.empty(); })) return;
    log_stream() << "Collapsing co-assembled contigs into the graph ...\n\n";

    // The collapse rewrites the P lines without their haplotype; it is kept for the SN tags
    std::unordered_map<std::string, std::string> sample_of;
    for (const GfaPath& path : paths_) sample_of.emplace(path.name, path.sample);
    build_component_index(false);  // the co-assembled nodes come last and unlinked: the components of the regions keep their ids

    // ------------------------------------------------ Windows Align ------------------------------------------------
    // A co-assembly aligns to the backbone from anchor to anchor of its region, where its reads came from, and --ali_flank out;
    // an open side, or an anchor off the backbone, keeps the region end on the layout
    std::unordered_map<NodeId, int64_t> anchor_layout_bp;  // anchor node -> bp of its backbone before it, INT64_MIN off the backbone
    for (const Region& region : regions_) {
        for (const Vertex anchor : {region.left_anchor, region.right_anchor}) {
            if (anchor != Vertex::none()) anchor_layout_bp.emplace(anchor.node(), INT64_MIN);
        }
    }
    for (const GfaPath& path : paths_) {
        if (!is_global_component_path(path.name)) continue;
        int64_t layout_bp = 0;  // of the backbone before the segment
        for (Vertex vertex : path.vertices) {
            const auto found = anchor_layout_bp.find(vertex.node());
            if (found != anchor_layout_bp.end()) found->second = layout_bp;
            layout_bp += nodes_[vertex.node()].length;
        }
    }
    const auto backbone_layout_bp = [&](Vertex anchor) { return anchor == Vertex::none() ? INT64_MIN : anchor_layout_bp.at(anchor.node()); };
    std::unordered_map<std::string, uint32_t> components;  // co-assembled contig -> the component of its region
    Windows windows;  // co-assembled contig -> its window to be aligned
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
    log_stream() << "Keeping the co-assemblies whose haplotypes cross their region whole ...\n";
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
        const bool hap1 = !crossing[0].empty(), hap2 = !crossing[1].empty();
        if (region.haploid ? !hap1 && !hap2 : !hap1 || !hap2) {
            log_stream() << "  - Region " << region.id << " left out: no " << (hap1 ? "hap2" : hap2 ? "hap1" : "hap1 or hap2") << " contig crosses it\n";
            continue;
        }
        ++kept_regions;
        for (const std::vector<std::string>& contigs : crossing) kept_.insert(contigs.begin(), contigs.end());
    }
    log_stream() << "  - Regions kept: " << kept_regions << " of " << std::count_if(regions_.begin(), regions_.end(), [](const Region& region) { return !region.coassembled.empty(); }) << "\n\n";
    if (kept_.size() == placed.size()) return;

    // ------------------------------------------------ Collapse the kept ones alone ------------------------------------------------
    static_cast<GfaGraph&>(*this) = uncollapsed;
    std::erase_if(components, [&](const auto& item) { return !kept_.count(item.first); });
    std::erase_if(windows, [&](const auto& item) { return !kept_.count(item.first); });
    log_stream() << "Collapsing the kept co-assembled contigs into the graph again ...\n\n";
    place();
}


// ================================================= Replace =================================================
// Each low-confidence stretch takes the walk of a complete haplotype, else of a co-assembled contig, between the nearest nodes they share around it (open side: to the source end)
void GfaMsFix::replace_lowconf_(const Region& region, std::vector<Replacement>& replacements) {
    const bool open_left = region.left_anchor == Vertex::none(), open_right = region.right_anchor == Vertex::none();
    struct Source {
        const std::string* contig;
        bool against;  // it runs against the layout
        std::pair<size_t, size_t> span;  // the vertices it shares nodes with: a complete haplotype from anchor to anchor
    };
    std::vector<Source> complete_sources, coasm_sources;
    for (const Row& row : region.rows) {
        if (row.contigs.size() == 1 && std::count(region.complete.begin(), region.complete.end(), row.sample)) complete_sources.push_back({&row.contigs.front(), row.reverse.front(), anchor_span_(row, 0)});
    }
    for (const std::string& contig : region.coassembled) {
        if (kept_.count(contig)) coasm_sources.push_back({&contig, false, {0, SIZE_MAX}});
    }
    std::unordered_map<std::string, std::unordered_map<NodeId, size_t>> index_on_sources;  // source -> node -> its index on the source
    const size_t first_replacement = replacements.size();  // the stretches of this region come from here on

    for (const Row& row : region.rows) {
        if (row.type.find("lowconf") == std::string::npos) continue;
        Replacement& r = replacements.emplace_back(Replacement{.region = &region, .row = &row, .status = row.type == "lowconf" ? "no_span" : "gap"});
        if (r.status == "gap") continue;  // a gap lies there too: left to gapfill
        if (row.contigs.size() != 1) {
            r.status = "no_anchor";
            continue;
        }
        const LayoutWalk& own = layout_walk_(row.contigs.front(), row.reverse.front());
        const auto [first, last] = anchor_span_(row, 0);  // from the left anchor to the right one
        const size_t begin = std::clamp(holding(own.path_bp, row.begin_path_bp), first, last - 1), end = std::clamp(holding(own.path_bp, row.end_path_bp - 1), begin, last - 1);  // the stretch

        // ------------------------------------------------ The other haplotype ------------------------------------------------
        // Its nodes as they will stand: a low-confidence mate that comes second avoids this walk instead
        std::unordered_set<NodeId> own_nodes, mate_nodes;  // nodes in the region of the haplotype, and of the other one of its sample
        for (size_t k = first; k < last; ++k) own_nodes.insert(own.vertices[k].node());
        const Row* mate = nullptr;  // a row of the other haplotype; a low-confidence one has a row per stretch
        std::vector<const Replacement*> moved;  // its stretches that have a walk now
        bool mate_later = false;  // a stretch of it comes later
        for (const Row& other : region.rows) {
            if (other.sample != row.sample || other.hap == row.hap) continue;
            mate = &other;
            const auto done = std::find_if(replacements.begin() + first_replacement, replacements.end(), [&](const Replacement& replacement) { return replacement.row == &other; });
            if (done == replacements.end()) mate_later = mate_later || other.type == "lowconf";
            else if (!done->walk.empty()) moved.push_back(&*done);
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
        uint64_t best_mate_bp = 0, best_kept_bp = 0;
        for (const std::vector<Source>* sources : {&complete_sources, &coasm_sources}) {
            if (!r.walk.empty()) break;
            for (const Source& source : *sources) {
                const std::vector<Vertex>& source_walk = layout_walk_(*source.contig, source.against).vertices;
                std::unordered_map<NodeId, size_t>& index_on_source = index_on_sources[*source.contig];
                if (index_on_source.empty()) {
                    for (size_t k = source.span.first; k < std::min(source.span.second, source_walk.size()); ++k) index_on_source.emplace(source_walk[k].node(), k);
                }
                const auto shared = [&](size_t k) {  // a complete haplotype runs along the layout: only a node it walks the same way
                    const auto found = index_on_source.find(own.vertices[k].node());
                    return found != index_on_source.end() && (sources != &complete_sources || source_walk[found->second] == own.vertices[k]);
                };
                size_t from = begin;  // the nearest shared node at or before the start of the stretch
                while (from > first && !shared(from)) --from;
                const bool shared_before = shared(from);  // else the walk starts at the start of the source (an open left side)
                if (!shared_before && !open_left) continue;
                size_t to = shared_before ? std::max(end, from + 1) : end;  // and at or after its end
                while (to < last && !shared(to)) ++to;
                const bool shared_after = to < last;  // else the walk ends at the end of the source (an open right side)
                if (!shared_after && (!open_right || !shared_before)) continue;
                if (!shared_after) to = last - 1;

                // The source along the contig, the way a shared node runs on both
                const Vertex pivot = own.vertices[shared_before ? from : to];
                const bool forward = source_walk[index_on_source.at(pivot.node())] == pivot;
                const size_t n = source_walk.size();
                const auto along = [&](size_t k) { return forward ? source_walk[k] : source_walk[n - 1 - k].flip(); };
                const auto index_along = [&](size_t k) { return forward ? index_on_source.at(own.vertices[k].node()) : n - 1 - index_on_source.at(own.vertices[k].node()); };
                const size_t h = shared_before ? index_along(from) : 0, t = shared_after ? index_along(to) : n - 1;
                if (h > t || (shared_before && along(h) != own.vertices[from]) || (shared_after && along(t) != own.vertices[to])) continue;
                std::vector<Vertex> walk;  // from own[from] (or the start of the source) to own[to] (or its end)
                uint64_t walk_bp = 0;
                walk.reserve(t - h + 1);
                for (size_t k = h; k <= t; ++k) {
                    walk.push_back(along(k));
                    walk_bp += nodes_[walk.back().node()].length;
                }
                const uint64_t shared_bp = (shared_before ? nodes_[own.vertices[from].node()].length : 0) + (shared_after ? nodes_[own.vertices[to].node()].length : 0);  // the shared nodes stay
                if ((!shared_before && walk_bp - shared_bp < own.path_bp[to]) || (!shared_after && walk_bp - shared_bp < own.path_bp.back() - own.path_bp[from + 1])) continue;  // it falls short of the contig

                std::unordered_set<NodeId> walk_nodes;
                uint64_t mate_bp = 0, kept_bp = 0;  // bp it brings in of the other haplotype; bp of the stretch it keeps
                for (Vertex vertex : walk) {
                    const NodeId node = vertex.node();
                    if (walk_nodes.insert(node).second && !own_nodes.count(node) && mate_nodes.count(node)) mate_bp += nodes_[node].length;
                }
                for (size_t k = begin; k <= end; ++k) kept_bp += walk_nodes.count(own.vertices[k].node()) ? nodes_[own.vertices[k].node()].length : 0;
                if (!r.walk.empty() && (mate_bp > best_mate_bp || (mate_bp == best_mate_bp && kept_bp <= best_kept_bp))) continue;
                best_mate_bp = mate_bp;
                best_kept_bp = kept_bp;
                r.source = *source.contig;
                r.from = from;
                r.to = to;
                r.old_bp = own.path_bp[to + 1] - own.path_bp[from] - shared_bp;
                r.new_bp = walk_bp - shared_bp;
                r.walk = std::move(walk);
            }
        }
        if (r.walk.empty()) continue;
        r.status = std::equal(r.walk.begin(), r.walk.end(), own.vertices.begin() + r.from, own.vertices.begin() + r.to + 1) ? "unchanged" : "replaced";
    }
}


// ================================================= Patch =================================================
// Rebuilds the contig P lines from the replacements and retags the nodes they touch; returns the walks the edits vacated
std::vector<std::vector<Vertex>> GfaMsFix::apply_replacements_(std::vector<Replacement>& replacements) {
    std::unordered_map<std::string, std::vector<Replacement*>> stretches;  // contig -> its stretches replaced
    for (Replacement& replacement : replacements) {
        if (replacement.status == "replaced") stretches[replacement.row->contigs.front()].push_back(&replacement);
    }
    std::vector<std::vector<Vertex>> vacated;  // the stretches replaced and the co-assembled contigs dropped
    std::vector<uint8_t> touched(nodes_.size(), 0);  // vacated, walked by a replacement, or co-assembled
    std::unordered_map<std::string, std::vector<Vertex>> rebuilt;  // contig -> its new P line
    std::unordered_map<std::string, std::vector<PathEdit>> bp_edits;  // contig -> the edits of its P line, in bp, by position

    // ------------------------------------------------ Rebuild the contigs ------------------------------------------------
    for (auto& [contig, list] : stretches) {
        std::sort(list.begin(), list.end(), [](const Replacement* a, const Replacement* b) { return std::tie(a->from, b->to) < std::tie(b->from, a->to); });  // the longest first from one vertex
        const bool against = list.front()->row->reverse.front();
        const LayoutWalk& own = layout_walk_(contig, against);
        const std::vector<Vertex>& vertices = own.vertices;
        std::vector<Vertex> walk;
        std::vector<Replacement*> taken;
        size_t next = 0;  // the index of the next vertex the contig keeps
        for (Replacement* replacement : list) {
            const bool shares_anchor = replacement->from + 1 == next;  // it starts at the node the stretch before it ends at
            if (replacement->from + 1 < next || (shares_anchor && walk.back() != vertices[replacement->from])) {
                replacement->status = "overlap";  // it starts before the stretch before it ends, or that stretch runs on to the end of its source
                continue;
            }
            if (shares_anchor) walk.pop_back();
            else walk.insert(walk.end(), vertices.begin() + next, vertices.begin() + replacement->from);
            walk.insert(walk.end(), replacement->walk.begin(), replacement->walk.end());
            next = replacement->to + 1;
            taken.push_back(replacement);
        }
        walk.insert(walk.end(), vertices.begin() + next, vertices.end());
        if (!visits_once(walk)) {  // a replacement goes over a node the contig keeps elsewhere
            for (Replacement* replacement : taken) replacement->status = "loop";
            continue;
        }
        const uint64_t length = own.path_bp.back();
        for (const Replacement* replacement : taken) {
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
    // The touched nodes carry the haplotypes (and the co-assemblies) whose P lines walk them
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

    std::vector<std::pair<const GfaPath*, uint32_t>> contigs;  // contig P line -> SN id of its haplotype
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
    log_stream() << "Removing the nodes and links no haplotype walks any more ...\n";
    std::vector<uint8_t> on_vacated(nodes_.size(), 0);  // node -> on a vacated walk
    for (const std::vector<Vertex>& walk : vacated) {
        for (Vertex vertex : walk) on_vacated[vertex.node()] = 1;
    }
    std::vector<uint8_t> walked(nodes_.size(), 0);  // node -> a contig P line walks it
    std::unordered_set<uint64_t> walked_links;  // links at those nodes that a contig P line walks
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
    std::unordered_set<uint64_t> unused_links;  // on the vacated walks only: links no P line ever walked (VCF alleles) stay
    for (const std::vector<Vertex>& walk : vacated) {
        for (size_t i = 0; i < walk.size(); ++i) {
            const NodeId node = walk[i].node();
            if (!walked[node] && !nodes_[node].deleted) unused_nodes[node] = 1;
            if (i > 0 && !walked_links.count(link_key(walk[i - 1], walk[i]))) unused_links.insert(link_key(walk[i - 1], walk[i]));
        }
    }
    const auto unused_link = [&](Vertex from, Vertex to) { return unused_links.count(link_key(from, to)) > 0; };

    size_t sample_backbones = 0;
    std::erase_if(paths_, [&](const GfaPath& path) {
        if (!is_component_path(path.name)) return false;
        bool through = false;
        for (size_t i = 0; i < path.vertices.size() && !through; ++i) {
            through = unused_nodes[path.vertices[i].node()] || (i > 0 && unused_link(path.vertices[i - 1], path.vertices[i]));
        }
        sample_backbones += through && !is_global_component_path(path.name);
        return through;
    });

    size_t links = 0, removed = 0;
    for (GfaArc& arc : arcs_) {
        if (arc.deleted || !unused_link(arc.source, arc.target)) continue;
        arc.deleted = true;  // both strands of the link are unused, so add_complement_arcs_() cannot bring it back
        links += !arc.complement;
    }
    for (uint32_t node = 0; node < nodes_.size(); ++node) {
        if (!unused_nodes[node]) continue;
        delete_node_(NodeId(node));
        ++removed;
    }
    rebuild_after_edits_();
    log_stream() << "  - Nodes removed: " << removed << '\n';
    log_stream() << "  - Links removed: " << links << '\n';
    log_stream() << "  - Sample component paths dropped (they walked these nodes or links): " << sample_backbones << "\n\n";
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
