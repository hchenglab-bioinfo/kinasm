#include "gfa_msfix.hpp"
#include "gfa_gapfill.hpp"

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
std::vector<uint64_t> bp_before(const std::vector<uint32_t>& walk, const std::vector<GfaNode>& nodes) {
    std::vector<uint64_t> bp(walk.size() + 1, 0);
    for (size_t i = 0; i < walk.size(); ++i) bp[i + 1] = bp[i] + nodes[Vertex::get_segment_id(walk[i])].length;
    return bp;
}

// The vertex of a walk holding a base, given the bp of bp_before()
size_t holding(const std::vector<uint64_t>& bp, uint64_t base) {
    return std::upper_bound(bp.begin(), bp.end(), base) - bp.begin() - 1;
}

// True when a walk visits each node once, as gapfill and msreads need of a contig P line
bool visits_once(const std::vector<uint32_t>& walk) {
    std::unordered_set<uint32_t> seen;
    seen.reserve(walk.size());
    for (uint32_t vertex : walk) {
        if (!seen.insert(Vertex::get_segment_id(vertex)).second) return false;
    }
    return true;
}

// A link, the same for both strands
uint64_t link_key(uint32_t from, uint32_t to) {
    return std::min(static_cast<uint64_t>(from) << 32 | to, static_cast<uint64_t>(to ^ 1u) << 32 | (from ^ 1u));
}

uint32_t vertex_of(const PathSegment& segment) {
    return Vertex::make_vertex(static_cast<uint32_t>(segment.node_id), segment.is_reverse);
}

}  // namespace


// ================================================= Layout =================================================
// The contig layout as gapfill and msreads place it, haploid chromosomes moved onto one haplotype; it borrows the graph until release(), which keeps the move
class GfaMsFix::Layout : public GfaGapfill {
public:
    Layout(GfaGraph&& graph, const MsFixOpts& options)
        : GfaGapfill(GapfillOpts{.min_contig = options.min_contig, .haploid_overlap = options.haploid_overlap, .haploid_dup = options.haploid_dup}) {
        static_cast<GfaGraph&>(*this) = std::move(graph);
        build_fragments_();
        build_graph_order_();
        move_haploid_contigs_();
    }

    GfaGraph release() { return std::move(static_cast<GfaGraph&>(*this)); }

    // The copies the haploid duplicate removal gave up, along the layout
    std::vector<std::vector<uint32_t>> take_duplicate_walks() { return std::move(duplicate_walks_); }

    // Vertex of an anchor written "name+" or "name-"; none when the graph has no such node
    std::optional<uint32_t> anchor_vertex(const std::string& anchor) const {
        if (anchor.size() < 2 || (anchor.back() != '+' && anchor.back() != '-')) return std::nullopt;
        const auto found = name_to_id_map_.find(anchor.substr(0, anchor.size() - 1));
        if (found == name_to_id_map_.end()) return std::nullopt;
        return Vertex::make_vertex(found->second, anchor.back() == '-');
    }

    // The contigs of a haplotype across a locus as msreads found them; false when they differ from its table
    bool locate(const Locus& locus, const std::string& head_name, const std::string& tail_name, Haplotype& hap) const {
        // fragments_ are sorted by sample, component and layout start
        const auto key = std::tie(hap.sample, locus.component);
        const auto lo = std::lower_bound(fragments_.begin(), fragments_.end(), key, [](const Fragment& f, const auto& k) { return std::tie(f.sample, f.component) < k; });
        const auto hi = std::upper_bound(lo, fragments_.end(), key, [](const auto& k, const Fragment& f) { return k < std::tie(f.sample, f.component); });
        const auto layout_end = [](const Fragment& fragment) { return fragment.layout_start + static_cast<int64_t>(fragment.length); };
        std::vector<const Fragment*> contigs;
        int64_t reach = INT64_MIN;
        for (auto it = lo; it != hi; ++it) {
            if (!it->eligible || it->hap != hap.hap || layout_end(*it) < locus.begin || it->layout_start > locus.end || layout_end(*it) <= reach) continue;
            reach = layout_end(*it);
            contigs.push_back(&*it);
        }
        if (contigs.empty() || paths_[contigs.front()->path_id].name != head_name || paths_[contigs.back()->path_id].name != tail_name) return false;

        const Fragment& head = *contigs.front();
        const Fragment& tail = *contigs.back();
        const bool open_left = locus.left == UINT32_MAX, open_right = locus.right == UINT32_MAX;  // an open side reaches the contig end
        const int64_t first = open_left ? 0 : anchor_index_(head, locus.left), last = open_right ? 0 : anchor_index_(tail, locus.right);
        if (first < 0 || last < 0) return true;  // no contig: they do not hold the anchors
        hap.left_bp = head.path_bp[first];  // the anchors whole
        hap.right_bp = open_right ? UINT64_MAX : tail.path_bp[last + 1] - 1;
        hap.begin_bp = static_cast<uint64_t>(std::clamp<int64_t>(locus.begin - head.layout_start, 0, head.length));
        hap.end_bp = static_cast<uint64_t>(std::clamp<int64_t>(locus.end - tail.layout_start, 0, tail.length));
        if ((!open_left && head.path_bp[first + 1] > hap.begin_bp) || (!open_right && tail.path_bp[last] < hap.end_bp)) return true;  // the anchors lie outside the locus
        for (const Fragment* fragment : contigs) {
            hap.contigs.push_back(paths_[fragment->path_id].name);
            hap.reverse.push_back(fragment->reverse);
        }
        return true;
    }

    // Where it lays the contigs, as Windows::layout has it
    std::unordered_map<std::string, std::pair<int64_t, bool>> contig_layout() const {
        std::unordered_map<std::string, std::pair<int64_t, bool>> layout;
        for (const Fragment& fragment : fragments_) {
            if (!fragment.eligible) continue;
            const int64_t origin = fragment.layout_start + (fragment.reverse ? static_cast<int64_t>(fragment.length) : 0);
            layout.emplace(paths_[fragment.path_id].name, std::make_pair(origin, fragment.reverse));
        }
        return layout;
    }

private:
    // Position of an anchor on a contig along the layout; -1 when the contig does not walk it
    static int64_t anchor_index_(const Fragment& fragment, uint32_t anchor) {
        const auto it = std::lower_bound(fragment.vertex_index.begin(), fragment.vertex_index.end(), std::make_pair(anchor, 0u));
        return it != fragment.vertex_index.end() && it->first == anchor ? static_cast<int64_t>(it->second) : -1;
    }
};



GfaMsFix::GfaMsFix(CollapseOpts collapse, MsFixOpts options)
    : GfaCtgCollapser(std::move(collapse)), options_(std::move(options)) {}

void GfaMsFix::run(const std::string& command_line) {
    load_loci_();
    place_coassemblies_();

    log_stream() << "Replacing the low-confidence stretches by complete haplotypes or co-assembled contigs ...\n\n";
    std::vector<Replacement> replacements;
    uint32_t component = UINT32_MAX;
    for (const Locus& locus : loci_) {
        if (locus.component != component) layout_walks_.clear();  // a contig walk is only reused within its component
        component = locus.component;
        replace_lowconf_(locus, replacements);
    }
    std::vector<std::vector<uint32_t>> vacated = apply_replacements_(replacements);
    vacated.insert(vacated.end(), duplicate_walks_.begin(), duplicate_walks_.end());  // and the copies the haploid duplicate removal gave up
    remove_unused_(vacated);
    save_report_(replacements);
    save_to_disk(options_.prefix + ".msfix.gfa", true, false, true, command_line);
    save_to_disk(options_.prefix + ".msfix.noseq.gfa", true, false, false, command_line);

    size_t coassembled = 0;
    for (const Locus& locus : loci_) coassembled += locus.coassembled.size();
    const size_t replaced = std::count_if(replacements.begin(), replacements.end(), [](const Replacement& r) { return r.status == "replaced"; });
    log_stream() << "msfix summary:\n";
    log_stream() << "  - Co-assembled contigs placed into the graph: " << placed_.size() << " of " << coassembled << '\n';
    log_stream() << "  - Low-confidence stretches replaced: " << replaced << " of " << replacements.size() << ", see the report\n";
    log_stream() << "  - Outputs: " << options_.prefix << ".msfix.{gfa,noseq.gfa,tsv" << (coassembled ? ",collapse.map,paf,all.paf" : "") << "}\n\n";
}


// ================================================= Loci =================================================
// read -a and -l
void GfaMsFix::load_loci_() {
    log_stream() << "Loading msreads loci ...\n\n";

    // ------------------------------------------ 1. Co-assembly Table (-a) ------------------------------------------
    // Such as: assemblies[2] = {"locus2/asm.hap1.gfa", "locus2/asm.hap2.gfa"}
    std::unordered_map<uint32_t, std::vector<std::string>> assemblies;  // locus -> ctg1 and ctg2 GFA
    read_table(options_.asm_file, {"locus", "ctg1", "ctg2"}, [&](const auto& field) {
        assemblies[static_cast<uint32_t>(to_number(field("locus"), "locus", options_.asm_file))] = {field("ctg1"), field("ctg2")};
    });

    // ------------------------------------------ 2. msreads Loci Table (-l) ------------------------------------------
    {
        Layout layout(std::move(static_cast<GfaGraph&>(*this)), options_);
        const std::string& path = options_.loci_file;
        const auto contig_of = [](const std::string& point) { return point.substr(0, point.rfind(':')); };  // "contig:bp+" -> contig
        const std::vector<std::string> columns = {"locus", "component", "layout_beg", "layout_end", "left_anchor", "right_anchor", "complete", "sample", "hap", "type", "left", "right"};
        read_table(path, columns, [&](const auto& field) {
            const uint32_t id = static_cast<uint32_t>(to_number(field("locus"), "locus", path));
            if (loci_.empty() || loci_.back().id != id) {  // rows of one locus are consecutive
                Locus& locus = loci_.emplace_back();
                locus.id = id;
                locus.component = static_cast<uint32_t>(to_number(field("component"), "component", path));
                locus.begin = to_number(field("layout_beg"), "layout_beg", path, INT64_MIN);
                locus.end = to_number(field("layout_end"), "layout_end", path, INT64_MIN);
                const auto anchor = [&](const std::string& name) {
                    if (name == ".") return static_cast<uint32_t>(UINT32_MAX);
                    const std::optional<uint32_t> vertex = layout.anchor_vertex(name);
                    if (vertex) return *vertex;
                    error_stream() << "Anchor " << name << " of locus " << id << " is not in the graph; give the graph msreads used\n";
                    std::exit(1);
                };
                locus.left = anchor(field("left_anchor"));
                locus.right = anchor(field("right_anchor"));
                std::istringstream complete(field("complete"));  // "3C;3Q", or "."
                for (std::string sample; std::getline(complete, sample, ';');) {
                    if (sample != ".") locus.complete.push_back(sample);
                }
            }
            Locus& locus = loci_.back();
            Haplotype hap;
            hap.sample = field("sample");
            hap.hap = static_cast<uint8_t>(to_number(field("hap"), "hap", path));
            hap.type = field("type");
            if (!layout.locate(locus, contig_of(field("left")), contig_of(field("right")), hap)) {
                error_stream() << "Contigs of " << haplotype_sn(hap.sample, hap.hap) << " at locus " << id << " differ from the msreads table; give the graph, --min_contig and --haploid_* msreads used\n";
                std::exit(1);
            }
            locus.haps.push_back(std::move(hap));
        });
        windows_.layout = layout.contig_layout();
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
    for (Locus& locus : loci_) {
        const auto found = assemblies.find(locus.id);
        if (found == assemblies.end()) continue;
        add_coassembly_(locus, found->second);
        ++assembled;
        contigs += locus.coassembled.size();
    }
    for (const auto& [id, gfas] : assemblies) {
        if (std::none_of(loci_.begin(), loci_.end(), [id = id](const Locus& locus) { return locus.id == id; })) warning_stream() << "  ! Locus " << id << " of " << options_.asm_file << " is not in the loci table\n";
    }
    // ------------------------------------------ 4. Report ------------------------------------------
    log_stream() << "Loaded msreads loci:\n";
    log_stream() << "  - Loci: " << loci_.size() << '\n';
    log_stream() << "  - Co-assembled: " << assembled << " (" << contigs << " contigs)\n\n";
}

// The contigs of the co-assembly of a locus: nodes coasm<locus>_<name>, P lines coasm<locus>.h<hap>tg<number>l
void GfaMsFix::add_coassembly_(Locus& locus, const std::vector<std::string>& gfas) {
    const std::string sample = coassembly_sample(locus.id);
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
            const uint32_t segment = add_segment(node, fields[2], true, {sn});
            const std::string contig = sample + '.' + numbered_contig_name(hap, "tg", ++number);  // P line, such as: coasm2.h1tg000001l
            path_of_[contig] = paths_.size();
            paths_.push_back({contig, {{segment, false}}, source});
            locus.coassembled.push_back(contig);
        }
    }
}

// Places the co-assembled contigs into their loci, and relays those that run on into each other
void GfaMsFix::place_coassemblies_() {
    if (std::all_of(loci_.begin(), loci_.end(), [](const Locus& locus) { return locus.coassembled.empty(); })) return;
    log_stream() << "Collapsing co-assembled contigs into the graph ...\n\n";

    // The collapse rewrites the P lines without their haplotype; it is kept for the SN tags
    std::unordered_map<std::string, std::string> sample_of;
    for (const GfaPath& path : paths_) sample_of.emplace(path.name, path.sample);
    build_component_index(false);  // the co-assembled nodes come last and unlinked: the components of the loci keep their ids

    // ------------------------------------------------ Windows Align ------------------------------------------------
    // A co-assembly aligns to the backbone from anchor to anchor of its locus, where its reads came from, and --flank out
    std::unordered_map<uint32_t, uint64_t> anchor_bp;  // anchor node -> bp before it on its backbone
    for (const Locus& locus : loci_) {
        for (const uint32_t anchor : {locus.left, locus.right}) {
            if (anchor != UINT32_MAX) anchor_bp.emplace(Vertex::get_segment_id(anchor), UINT64_MAX);
        }
    }
    for (const GfaPath& path : paths_) {
        if (!is_global_component_path(path.name)) continue;
        uint64_t offset = 0;  // bp of the backbone before the segment
        for (const PathSegment& segment : path.segments) {
            const auto found = anchor_bp.find(segment.node_id);
            if (found != anchor_bp.end()) found->second = std::min(found->second, offset);
            offset += nodes_[segment.node_id].length;
        }
    }
    std::unordered_map<std::string, uint32_t> components;  // co-assembled contig -> the component of its locus
    for (const Locus& locus : loci_) {
        int64_t begin = locus.begin, end = locus.end;
        for (const uint32_t anchor : {locus.left, locus.right}) {  // an open side, or an anchor off the backbone, keeps the locus end
            const auto found = anchor == UINT32_MAX ? anchor_bp.end() : anchor_bp.find(Vertex::get_segment_id(anchor));
            if (found == anchor_bp.end() || found->second == UINT64_MAX) continue;
            begin = std::min(begin, static_cast<int64_t>(found->second));
            end = std::max(end, static_cast<int64_t>(found->second + nodes_[found->first].length));
        }
        const int64_t flank = static_cast<int64_t>(options_.flank);
        const std::pair<int64_t, int64_t> window{begin - flank, std::max(end, begin + 1) + flank};  // layout positions may be negative
        for (const std::string& contig : locus.coassembled) {
            components.emplace(contig, locus.component);
            windows_.queries.emplace(contig, window);
        }
    }

    // ------------------------------------------------ Place ------------------------------------------------
    placed_ = place_contigs(components, ContigTarget::into, options_.prefix + ".msfix", &windows_);
    path_of_.clear();
    for (size_t i = 0; i < paths_.size(); ++i) {
        paths_[i].sample = sample_of[paths_[i].name];
        path_of_[paths_[i].name] = i;
    }

    // ------------------------------------------------ Relays ------------------------------------------------
    // Two co-assembled contigs overlapping from one node, each reaching more than --ctg_side past the other, relay as
    // one more bridge <first>_<second>: the first up to that node, then the second
    std::vector<GfaPath> relays;
    for (const Locus& locus : loci_) {
        for (const std::string& first_name : locus.coassembled) {
            if (!placed_.count(first_name)) continue;
            const GfaPath& first = paths_[path_of_.at(first_name)];
            std::unordered_map<uint64_t, size_t> place_on_first;  // node -> its place on the first
            for (size_t k = 0; k < first.segments.size(); ++k) place_on_first.emplace(first.segments[k].node_id, k);
            for (const std::string& second_name : locus.coassembled) {
                if (second_name == first_name || !placed_.count(second_name)) continue;
                for (const bool flip : {false, true}) {  // the second either way along the first
                    std::vector<PathSegment> second = paths_[path_of_.at(second_name)].segments;
                    if (flip) {
                        std::reverse(second.begin(), second.end());
                        for (PathSegment& segment : second) segment.is_reverse = !segment.is_reverse;
                    }
                    const auto on_first = [&](const PathSegment& segment) {
                        const auto found = place_on_first.find(segment.node_id);
                        return found != place_on_first.end() && first.segments[found->second].is_reverse == segment.is_reverse;
                    };
                    const auto join = std::find_if(second.begin(), second.end(), on_first);
                    if (join == second.end()) continue;
                    std::unordered_set<uint64_t> second_nodes;  // of the second
                    for (const PathSegment& segment : second) second_nodes.insert(segment.node_id);
                    const size_t join_index = place_on_first.at(join->node_id);
                    bool apart = true;  // the first reaches the join off the second
                    uint64_t head_bp = 0, tail_bp = 0;  // bp of the first before the join, and of the second past its last node on the first
                    for (size_t k = 0; k < join_index; ++k) {
                        apart = apart && !second_nodes.count(first.segments[k].node_id);
                        head_bp += nodes_[first.segments[k].node_id].length;
                    }
                    for (auto it = second.rbegin(); it != second.rend() && !on_first(*it); ++it) tail_bp += nodes_[it->node_id].length;
                    if (!apart || head_bp <= collapser_params_.ctg_side_len || tail_bp <= collapser_params_.ctg_side_len) continue;
                    GfaPath relay{first_name + '_' + second_name.substr(second_name.find('.') + 1), {first.segments.begin(), first.segments.begin() + join_index}, first.sample};
                    relay.segments.insert(relay.segments.end(), join, second.end());
                    relays.push_back(std::move(relay));
                    break;
                }
            }
        }
    }
    log_stream() << "Relayed co-assembled contigs:\n";
    log_stream() << "  - Relays: " << relays.size() << "\n\n";
    for (GfaPath& relay : relays) {
        path_of_[relay.name] = paths_.size();
        paths_.push_back(std::move(relay));
    }
}


// ================================================= Replace =================================================
// Each low-confidence stretch takes the walk of a haplotype of a complete sample, or else of a co-assembled contig, between
// the nearest nodes it shares with the contig around the stretch; on an open side of the locus the walk runs to its end
void GfaMsFix::replace_lowconf_(const Locus& locus, std::vector<Replacement>& replacements) {
    const auto node = [](uint32_t vertex) { return Vertex::get_segment_id(vertex); };
    const bool open_left = locus.left == UINT32_MAX, open_right = locus.right == UINT32_MAX;
    struct Source {
        const std::string* contig;
        bool against;  // it runs against the layout
        std::pair<size_t, size_t> span;  // the vertices it shares nodes with: a complete haplotype from anchor to anchor
    };
    std::vector<Source> complete_sources, coasm_sources;
    for (const Haplotype& hap : locus.haps) {
        if (hap.contigs.size() == 1 && std::count(locus.complete.begin(), locus.complete.end(), hap.sample)) complete_sources.push_back({&hap.contigs.front(), hap.reverse.front(), anchor_span_(hap, 0)});
    }
    for (const std::string& contig : locus.coassembled) {
        if (placed_.count(contig)) coasm_sources.push_back({&contig, false, {0, SIZE_MAX}});
    }
    std::unordered_map<std::string, std::unordered_map<uint32_t, size_t>> places;  // source -> node -> its place on the source

    for (size_t row = 0; row < locus.haps.size(); ++row) {
        const Haplotype& hap = locus.haps[row];
        if (hap.type != "lowconf") continue;
        Replacement& r = replacements.emplace_back(Replacement{.locus = &locus, .hap = &hap, .status = "no_span"});
        if (hap.contigs.size() != 1) {
            r.status = "no_anchor";
            continue;
        }
        const LayoutWalk& own = layout_walk_(hap.contigs.front(), hap.reverse.front());
        const auto [first, last] = anchor_span_(hap, 0);  // from the left anchor to the right one
        const size_t begin = std::clamp(holding(own.bp, hap.begin_bp), first, last - 1), end = std::clamp(holding(own.bp, hap.end_bp - 1), begin, last - 1);  // the stretch

        // ------------------------------------------------ The other haplotype ------------------------------------------------
        // Its nodes as they will stand: a low-confidence mate that comes second avoids this walk instead
        std::unordered_set<uint32_t> own_nodes, mate_nodes;  // nodes in the locus of the haplotype, and of the other one of its sample
        for (size_t k = first; k < last; ++k) own_nodes.insert(node(own.vertices[k]));
        for (size_t mate_row = row > 0 ? row - 1 : 0; mate_row < std::min(row + 2, locus.haps.size()); ++mate_row) {
            const Haplotype& mate = locus.haps[mate_row];
            if (mate_row == row || mate.sample != hap.sample) continue;
            const auto done = std::find_if(replacements.begin(), replacements.end(), [&](const Replacement& other) { return other.hap == &mate; });
            if (mate.type == "lowconf" && done == replacements.end()) continue;
            const bool moved = done != replacements.end() && !done->walk.empty();  // its stretch has a walk now
            for (size_t c = 0; c < mate.contigs.size(); ++c) {
                const LayoutWalk& walk = layout_walk_(mate.contigs[c], mate.reverse[c]);
                const auto [from, to] = anchor_span_(mate, c);
                for (size_t k = from; k < to; ++k) {
                    if (!moved || k < done->from || k > done->to) mate_nodes.insert(node(walk.vertices[k]));
                }
            }
            if (!moved) continue;
            for (uint32_t vertex : done->walk) mate_nodes.insert(node(vertex));
        }

        // ------------------------------------------------ Walks ------------------------------------------------
        // A source shares a node with the contig at or around each end of the stretch, within the anchors; on an open side
        // without one it runs to its end there, and must reach as far as the contig. The walk bringing in the fewest bp of the
        // other haplotype wins, then the one keeping the most of the stretch; co-assembled contigs only when no complete one spans it
        uint64_t best_mate_bp = 0, best_kept_bp = 0;
        for (const std::vector<Source>* sources : {&complete_sources, &coasm_sources}) {
            if (!r.walk.empty()) break;
            for (const Source& source : *sources) {
                const std::vector<uint32_t>& source_walk = layout_walk_(*source.contig, source.against).vertices;
                std::unordered_map<uint32_t, size_t>& place = places[*source.contig];
                if (place.empty()) {
                    for (size_t k = source.span.first; k < std::min(source.span.second, source_walk.size()); ++k) place.emplace(node(source_walk[k]), k);
                }
                const auto shared = [&](size_t k) { return place.count(node(own.vertices[k])) > 0; };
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
                const uint32_t pivot = own.vertices[shared_before ? from : to];
                const bool forward = source_walk[place.at(node(pivot))] == pivot;
                const size_t n = source_walk.size();
                const auto along = [&](size_t k) { return forward ? source_walk[k] : source_walk[n - 1 - k] ^ 1u; };
                const auto place_along = [&](size_t k) { return forward ? place.at(node(own.vertices[k])) : n - 1 - place.at(node(own.vertices[k])); };
                const size_t h = shared_before ? place_along(from) : 0, t = shared_after ? place_along(to) : n - 1;
                if (h >= t || (shared_before && along(h) != own.vertices[from]) || (shared_after && along(t) != own.vertices[to])) continue;
                std::vector<uint32_t> walk;  // from own[from] (or the start of the source) to own[to] (or its end)
                uint64_t walk_bp = 0;
                walk.reserve(t - h + 1);
                for (size_t k = h; k <= t; ++k) {
                    walk.push_back(along(k));
                    walk_bp += nodes_[node(walk.back())].length;
                }
                const uint64_t shared_bp = (shared_before ? nodes_[node(own.vertices[from])].length : 0) + (shared_after ? nodes_[node(own.vertices[to])].length : 0);  // the shared nodes stay
                if ((!shared_before && walk_bp - shared_bp < own.bp[to]) || (!shared_after && walk_bp - shared_bp < own.bp.back() - own.bp[from + 1])) continue;  // it falls short of the contig

                std::unordered_set<uint32_t> walk_nodes;
                uint64_t mate_bp = 0, kept_bp = 0;  // bp it brings in of the other haplotype; bp of the stretch it keeps
                for (uint32_t vertex : walk) {
                    if (walk_nodes.insert(node(vertex)).second && !own_nodes.count(node(vertex)) && mate_nodes.count(node(vertex))) mate_bp += nodes_[node(vertex)].length;
                }
                for (size_t k = begin; k <= end; ++k) kept_bp += walk_nodes.count(node(own.vertices[k])) ? nodes_[node(own.vertices[k])].length : 0;
                if (!r.walk.empty() && (mate_bp > best_mate_bp || (mate_bp == best_mate_bp && kept_bp <= best_kept_bp))) continue;
                best_mate_bp = mate_bp;
                best_kept_bp = kept_bp;
                r.source = *source.contig;
                r.from = from;
                r.to = to;
                r.old_bp = own.bp[to + 1] - own.bp[from] - shared_bp;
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
std::vector<std::vector<uint32_t>> GfaMsFix::apply_replacements_(std::vector<Replacement>& replacements) {
    std::unordered_map<std::string, std::vector<Replacement*>> stretches;  // contig -> its stretches replaced
    for (Replacement& replacement : replacements) {
        if (replacement.status == "replaced") stretches[replacement.hap->contigs.front()].push_back(&replacement);
    }
    std::vector<std::vector<uint32_t>> vacated;  // the stretches replaced and the co-assembled contigs dropped
    std::vector<uint8_t> touched(nodes_.size(), 0);  // vacated, walked by a replacement, or co-assembled
    std::unordered_map<std::string, std::vector<PathSegment>> rebuilt;  // contig -> its new P line

    // ------------------------------------------------ Rebuild the contigs ------------------------------------------------
    // Stretch by stretch along a contig, keeping its name and orientation; a stretch may start where the one before ends
    for (auto& [contig, list] : stretches) {
        std::sort(list.begin(), list.end(), [](const Replacement* a, const Replacement* b) { return a->from < b->from; });
        const bool against = list.front()->hap->reverse.front();
        const std::vector<uint32_t>& vertices = layout_walk_(contig, against).vertices;
        std::vector<uint32_t> walk;
        std::vector<Replacement*> taken;
        size_t position = 0;  // where the contig goes on
        for (Replacement* replacement : list) {
            if (replacement->from + 1 < position) {
                replacement->status = "overlap";  // it starts before the stretch before it ends
                continue;
            }
            if (replacement->from < position) walk.pop_back();  // it starts at the node the stretch before it ends at
            else walk.insert(walk.end(), vertices.begin() + position, vertices.begin() + replacement->from);
            walk.insert(walk.end(), replacement->walk.begin(), replacement->walk.end());
            position = replacement->to + 1;
            taken.push_back(replacement);
        }
        walk.insert(walk.end(), vertices.begin() + position, vertices.end());
        if (!visits_once(walk)) {  // a replacement goes over a node the contig keeps elsewhere
            for (Replacement* replacement : taken) replacement->status = "loop";
            continue;
        }
        for (const Replacement* replacement : taken) {
            vacated.emplace_back(vertices.begin() + replacement->from, vertices.begin() + replacement->to + 1);
            for (uint32_t vertex : vacated.back()) touched[Vertex::get_segment_id(vertex)] = 1;
            for (uint32_t vertex : replacement->walk) touched[Vertex::get_segment_id(vertex)] = 1;
        }
        rebuilt[contig] = to_segments(walk, against);
    }

    // ------------------------------------------------ Co-assemblies placed nowhere ------------------------------------------------
    std::unordered_set<std::string> dropped;
    for (const Locus& locus : loci_) {
        for (const std::string& contig : locus.coassembled) {
            const std::vector<PathSegment>& segments = paths_[path_of_.at(contig)].segments;
            for (const PathSegment& segment : segments) touched[segment.node_id] = 1;
            if (placed_.count(contig)) continue;
            dropped.insert(contig);
            vacated.emplace_back();
            for (const PathSegment& segment : segments) vacated.back().push_back(vertex_of(segment));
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
        if (found != rebuilt.end()) path.segments = std::move(found->second);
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
        for (const PathSegment& segment : path->segments) {
            if (!touched[segment.node_id]) continue;
            std::vector<uint32_t>& ids = nodes_[segment.node_id].sample_ids;
            const auto pos = std::lower_bound(ids.begin(), ids.end(), id);
            if (pos == ids.end() || *pos != id) ids.insert(pos, id);
        }
    }
    return vacated;
}

// Removes the nodes and links of the vacated walks that no contig P line walks any more
void GfaMsFix::remove_unused_(const std::vector<std::vector<uint32_t>>& vacated) {
    log_stream() << "Removing the nodes and links no haplotype walks any more ...\n";
    std::vector<uint8_t> on_vacated(nodes_.size(), 0);  // node -> on a vacated walk
    for (const std::vector<uint32_t>& walk : vacated) {
        for (uint32_t vertex : walk) on_vacated[Vertex::get_segment_id(vertex)] = 1;
    }
    std::vector<uint8_t> walked(nodes_.size(), 0);  // node -> a contig P line walks it
    std::unordered_set<uint64_t> walked_links;  // links at those nodes that a contig P line walks
    for (const GfaPath& path : paths_) {
        if (is_component_path(path.name)) continue;
        for (size_t i = 0; i < path.segments.size(); ++i) {
            walked[path.segments[i].node_id] = 1;
            if (i == 0) continue;
            const uint32_t from = vertex_of(path.segments[i - 1]), to = vertex_of(path.segments[i]);
            if (on_vacated[Vertex::get_segment_id(from)] || on_vacated[Vertex::get_segment_id(to)]) walked_links.insert(link_key(from, to));
        }
    }
    std::vector<uint8_t> unused_nodes(nodes_.size(), 0);
    std::unordered_set<uint64_t> unused_links;  // on the vacated walks only: links no P line ever walked (VCF alleles) stay
    for (const std::vector<uint32_t>& walk : vacated) {
        for (size_t i = 0; i < walk.size(); ++i) {
            const uint32_t node = Vertex::get_segment_id(walk[i]);
            if (!walked[node] && !nodes_[node].deleted) unused_nodes[node] = 1;
            if (i > 0 && !walked_links.count(link_key(walk[i - 1], walk[i]))) unused_links.insert(link_key(walk[i - 1], walk[i]));
        }
    }
    const auto unused_link = [&](uint32_t from, uint32_t to) { return unused_links.count(link_key(from, to)) > 0; };

    size_t sample_backbones = 0;
    std::erase_if(paths_, [&](const GfaPath& path) {
        if (!is_component_path(path.name)) return false;
        bool through = false;
        for (size_t i = 0; i < path.segments.size() && !through; ++i) {
            through = unused_nodes[path.segments[i].node_id] || (i > 0 && unused_link(vertex_of(path.segments[i - 1]), vertex_of(path.segments[i])));
        }
        sample_backbones += through && !is_global_component_path(path.name);
        return through;
    });

    size_t links = 0, removed = 0;
    for (GfaArc& arc : arcs_) {
        if (arc.get_del() || !unused_link(arc.get_source_vertex_id(), arc.get_target_vertex_id())) continue;
        arc.set_del(true);  // both strands of the link are unused, so fixSymmAdd() cannot bring it back
        links += !arc.get_comp();
    }
    for (uint32_t node = 0; node < nodes_.size(); ++node) {
        if (!unused_nodes[node]) continue;
        delete_segment(node);
        ++removed;
    }
    rebuild_after_edits();
    log_stream() << "  - Nodes removed: " << removed << '\n';
    log_stream() << "  - Links removed: " << links << '\n';
    log_stream() << "  - Sample backbone paths through them dropped: " << sample_backbones << "\n\n";
    rebuild_component_paths();
}

// One row per low-confidence stretch: its status, the contig replacing it, and bp between its nodes before and after
void GfaMsFix::save_report_(const std::vector<Replacement>& replacements) const {
    SAVE tsv(options_.prefix + ".msfix.tsv");
    tsv.save("locus\tsample\thap\tcontig\tstatus\tsource\told_bp\tnew_bp\n");
    for (const Replacement& replacement : replacements) {
        const std::vector<std::string>& contigs = replacement.hap->contigs;
        tsv.save(
            std::to_string(replacement.locus->id) + '\t' + replacement.hap->sample + '\t' + std::to_string(replacement.hap->hap) + '\t' + (contigs.empty() ? "." : contigs.front()) + '\t' +
            replacement.status + '\t' + (replacement.source.empty() ? "." : replacement.source) + '\t' +
            (replacement.walk.empty() ? ".\t." : std::to_string(replacement.old_bp) + '\t' + std::to_string(replacement.new_bp)) + '\n'
        );
    }
}

// Vertices [first, last) of contig c of a haplotype from the left anchor of its locus to the right one; an open side reaches the contig end
std::pair<size_t, size_t> GfaMsFix::anchor_span_(const Haplotype& hap, size_t c) {
    const LayoutWalk& walk = layout_walk_(hap.contigs[c], hap.reverse[c]);
    const bool left_anchor = c == 0, right_anchor = c + 1 == hap.contigs.size() && hap.right_bp != UINT64_MAX;  // the contig holds them
    if (walk.bp.back() <= std::max(left_anchor ? hap.left_bp : 0, right_anchor ? hap.right_bp : 0)) {
        error_stream() << "Contig " << hap.contigs[c] << " lost sequence in the collapse of the co-assembled contigs\n";
        std::exit(1);
    }
    return {left_anchor ? holding(walk.bp, hap.left_bp) : 0, right_anchor ? holding(walk.bp, hap.right_bp) + 1 : walk.vertices.size()};
}

// A P line along the layout, as the graph has it now
const GfaMsFix::LayoutWalk& GfaMsFix::layout_walk_(const std::string& contig, bool reverse) {
    const auto [item, inserted] = layout_walks_.try_emplace(contig);
    LayoutWalk& walk = item->second;
    if (!inserted) return walk;
    const GfaPath& path = paths_[path_of_.at(contig)];
    walk.vertices.reserve(path.segments.size());
    for (const PathSegment& segment : path.segments) walk.vertices.push_back(vertex_of(segment));
    if (reverse) {
        std::reverse(walk.vertices.begin(), walk.vertices.end());
        for (uint32_t& vertex : walk.vertices) vertex ^= 1u;
    }
    walk.bp = bp_before(walk.vertices, nodes_);
    return walk;
}
