#include "../include/gfa_gapfill_mosaic.hpp"
#include "../include/gfa_origin.hpp"

#include "../include/gfa_parser_AUX.hpp"
#include "../include/logger.hpp"
#include "../include/save.hpp"

#include <algorithm>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <unordered_set>


namespace {

struct Block {
    uint64_t begin{0};
    uint64_t end{0};
};

struct IndexedPath {
    const GfaBubble::ReferencePath* path{nullptr};
    std::vector<uint64_t> begins;
    uint64_t length{0};
    std::string sequence;
};

struct Occurrence {
    uint32_t path{0};
    uint32_t position{0};
};

struct Placement {
    uint32_t bubble{0};
    uint32_t place{0};  // 0 for the first place of the bubble, 1 for the second ...
    uint32_t path{0};
    uint32_t reference_allele{0};
    uint64_t left{0};
    uint64_t right{0};
    bool reverse{false};
};

struct Segment {
    std::string name;
    std::string sequence;
    std::string tags;
    uint64_t length{0};
};

struct Edge {
    uint32_t from{0};
    uint32_t to{0};
    bool from_reverse{false};
    bool to_reverse{false};

    auto key() const {
        return std::tie(from, from_reverse, to, to_reverse);
    }
};

struct PathRecord {
    std::string name;
    std::vector<std::pair<uint32_t, bool>> segments;
    std::string tags;
};

struct OutputGraph {
    std::vector<Segment> segments;
    std::vector<Edge> edges;
    std::vector<PathRecord> paths;
};

class ReferenceIndex {
public:
    ReferenceIndex(
        const GfaGraph& graph,
        const std::vector<GfaBubble::Bubble>& bubbles,
        const std::vector<GfaBubble::ReferencePath>& reference_paths
    ) : graph_(graph), bubbles_(bubbles)
    {
        std::unordered_set<Vertex> anchors;
        anchors.reserve(bubbles.size() * 2);
        for (const auto& bubble : bubbles) {
            if (bubble.get_source() == Vertex::none() || bubble.get_sink() == Vertex::none()) continue;
            anchors.insert(bubble.get_source());
            anchors.insert(bubble.get_sink().flip());
        }
        occurrences_.reserve(anchors.size());

        paths_.reserve(reference_paths.size());
        for (const auto& path : reference_paths) {
            IndexedPath indexed;
            indexed.path = &path;
            indexed.begins.resize(path.vertices.size());

            uint64_t assembled = 0;
            bool valid = !path.vertices.empty();
            for (uint32_t i = 0; valid && i < path.vertices.size(); ++i) {
                const Vertex vertex = path.vertices[i];
                const NodeId sid = vertex.node();
                if (sid >= graph.node_count() || graph.node_deleted(sid)) {
                    valid = false;
                    break;
                }

                const uint64_t length = graph.node_length(sid);
                const uint64_t overlap = i == 0 ? 0 : std::min<uint64_t>(
                    graph.get_arc_ow(path.vertices[i - 1], vertex), length
                );
                if (overlap > assembled) {
                    valid = false;
                    break;
                }
                indexed.begins[i] = assembled - overlap;
                assembled = indexed.begins[i] + length;
            }
            if (!valid || assembled == 0) continue;

            indexed.length = assembled;
            indexed.sequence = graph.get_path_sequence(path.vertices);
            if (indexed.sequence == "*" || indexed.sequence.size() != indexed.length) {
                indexed.sequence.clear();
            }

            const uint32_t path_id = static_cast<uint32_t>(paths_.size());
            paths_.push_back(std::move(indexed));
            for (uint32_t position = 0; position < path.vertices.size(); ++position) {
                const Vertex vertex = path.vertices[position];
                if (anchors.contains(vertex)) occurrences_[vertex].push_back({path_id, position});
            }
        }
    }

    const std::vector<IndexedPath>& paths() const { return paths_; }

    // Every place of each bubble on the reference contigs, in allele order, forward before reverse, found like ReferencePathIndex::find_all
    std::vector<Placement> place_bubbles() const
    {
        std::vector<Placement> placements;
        placements.reserve(bubbles_.size());

        for (uint32_t bubble_id = 0; bubble_id < bubbles_.size(); ++bubble_id) {
            const auto& alleles = bubbles_[bubble_id].get_paths();
            std::vector<std::tuple<uint32_t, uint32_t, uint32_t>> places;

            for (uint32_t allele_id = 0; allele_id < alleles.size(); ++allele_id) {
                const auto& allele = alleles[allele_id];
                if (allele.size() < 2) continue;

                for (bool reverse : {false, true}) {
                    const Vertex first = reverse ? allele.back().flip() : allele.front();
                    const auto occurrence = occurrences_.find(first);
                    if (occurrence == occurrences_.end()) continue;

                    for (const Occurrence& hit : occurrence->second) {
                        const IndexedPath& path = paths_[hit.path];
                        if (allele.size() > path.path->vertices.size() - hit.position) continue;

                        bool equal = true;
                        for (uint32_t i = 0; i < allele.size(); ++i) {
                            const Vertex expected = reverse ? allele[allele.size() - i - 1].flip() : allele[i];
                            if (path.path->vertices[hit.position + i] != expected) {
                                equal = false;
                                break;
                            }
                        }
                        if (!equal) continue;

                        const uint32_t end = hit.position + static_cast<uint32_t>(allele.size()) - 1;
                        if (path.path->spans_scaffold(path.begins[hit.position], path.begins[end])) continue;
                        if (std::find(places.begin(), places.end(), std::make_tuple(hit.path, hit.position, end)) != places.end()) continue;
                        places.emplace_back(hit.path, hit.position, end);
                        const uint64_t first_pos = path.begins[hit.position]
                            + graph_.node_length(path.path->vertices[hit.position].node()) - 1;
                        const uint64_t last_pos = path.begins[end];
                        const uint64_t source_pos = reverse ? last_pos : first_pos;
                        const uint64_t sink_pos = reverse ? first_pos : last_pos;

                        const Placement placement{
                            bubble_id, static_cast<uint32_t>(places.size() - 1), hit.path, allele_id,
                            std::min(source_pos, sink_pos) + 1,
                            std::max(source_pos, sink_pos), reverse
                        };
                        if (placement.left <= placement.right) placements.push_back(placement);
                    }
                }
            }
        }
        return placements;
    }

private:
    const GfaGraph& graph_;
    const std::vector<GfaBubble::Bubble>& bubbles_;
    std::vector<IndexedPath> paths_;
    std::unordered_map<Vertex, std::vector<Occurrence>> occurrences_;
};

// Mosaic sites (VCF positions on the whole contig) widened by the flank and merged per path, in path positions without the TB trim
static std::vector<std::vector<Block>> build_blocks(
    const std::vector<IndexedPath>& paths,
    const std::vector<GfaBubble::MosaicSite>& sites,
    uint64_t flank
) {
    std::unordered_map<std::string, std::vector<Block>> raw;
    raw.reserve(paths.size());
    for (const auto& site : sites) {
        raw[site.chrom].push_back({site.begin, site.end});
    }

    std::vector<std::vector<Block>> blocks(paths.size());
    for (uint32_t path_id = 0; path_id < paths.size(); ++path_id) {
        const IndexedPath& path = paths[path_id];
        const auto found = raw.find(path.path->name);
        if (found == raw.end()) continue;

        const uint64_t trimmed = path.path->trimmed_bp;
        for (const Block& vcf_site : found->second) {
            const Block site{vcf_site.begin - trimmed, vcf_site.end - trimmed};
            const uint64_t begin = site.begin > flank ? site.begin - flank : 0;
            const uint64_t end = site.end >= path.length || flank >= path.length - site.end
                ? path.length : site.end + flank;
            if (begin < end) blocks[path_id].push_back({begin, end});
        }

        auto& path_blocks = blocks[path_id];
        std::sort(path_blocks.begin(), path_blocks.end(), [](const Block& a, const Block& b) {
            return a.begin != b.begin ? a.begin < b.begin : a.end < b.end;
        });
        size_t kept = 0;
        for (const Block& block : path_blocks) {
            if (kept > 0 && block.begin <= path_blocks[kept - 1].end) {
                path_blocks[kept - 1].end = std::max(path_blocks[kept - 1].end, block.end);
            } else {
                path_blocks[kept++] = block;
            }
        }
        path_blocks.resize(kept);
    }
    return blocks;
}

static bool overlaps_block(const Placement& placement, const std::vector<Block>& blocks)
{
    const uint64_t end = std::max(placement.right, placement.left + 1);
    for (const Block& block : blocks) {
        if (placement.left < block.end && block.begin < end) return true;
        if (block.begin >= end) break;
    }
    return false;
}

static std::string node_sample_csv(const GfaGraph& graph, NodeId sid)
{
    std::string out;
    for (uint32_t sample : graph.node_sample_ids(sid)) {
        if (sample >= graph.sample_names().size()) continue;
        if (!out.empty()) out.push_back(',');
        out += graph.sample_names()[sample];
    }
    return out;
}

} // namespace


GfaGapfillMosaic::GfaGapfillMosaic(
    const GfaGraph& graph,
    const std::vector<GfaBubble::Bubble>& bubbles,
    const std::vector<GfaBubble::ReferencePath>& reference_paths,
    const std::vector<GfaBubble::MosaicSite>& mosaic_sites,
    uint64_t flank
) : graph_(graph), bubbles_(bubbles), reference_paths_(reference_paths),
    mosaic_sites_(mosaic_sites), flank_(flank)
{}

void GfaGapfillMosaic::save(const std::string& prefix, const std::string& command_line) const
{
    stage_stream() << "Writing the graph around mosaic sites to " << prefix << ".mosaic.gfa.gz ...\n";

    const ReferenceIndex index(graph_, bubbles_, reference_paths_);
    const auto& paths = index.paths();
    const std::vector<Placement> placements = index.place_bubbles();
    const std::vector<std::vector<Block>> blocks = build_blocks(paths, mosaic_sites_, flank_);

    std::vector<std::vector<Placement>> retained(paths.size());
    for (const Placement& placement : placements) {
        if (placement.path < blocks.size() && overlaps_block(placement, blocks[placement.path])) {
            retained[placement.path].push_back(placement);
        }
    }

    OutputGraph output;
    std::unordered_map<NodeId, uint32_t> original_nodes;
    original_nodes.reserve(bubbles_.size());

    auto add_original_node = [&](NodeId sid) {
        const auto found = original_nodes.find(sid);
        if (found != original_nodes.end()) return found->second;

        const GfaNode* node = graph_.find_node(sid);
        if (!node || node->deleted) return UINT32_MAX;

        std::string tags;
        const std::string samples = node_sample_csv(graph_, sid);
        if (!samples.empty()) tags += "\tSN:Z:" + samples;
        if (node->is_complex) tags += "\tCX:i:1";
        tags += GfaAuxParser::write_aux_as_text(node->aux.aux_data);

        const uint32_t id = static_cast<uint32_t>(output.segments.size());
        output.segments.push_back({node->name, node->sequence, std::move(tags), node->length});
        original_nodes.emplace(sid, id);
        return id;
    };

    size_t retained_bubbles = 0;
    size_t block_count = 0;
    std::unordered_set<std::string> backbone_names;  // pieces in one edited contig stretch share its coordinates
    for (uint32_t path_id = 0; path_id < paths.size(); ++path_id) {
        const IndexedPath& path = paths[path_id];
        block_count += blocks[path_id].size();

        const std::vector<uint64_t>& scaffold_bp = path.path->scaffold_bp;
        std::vector<uint64_t> cuts{0, path.length};
        cuts.reserve(retained[path_id].size() * 2 + blocks[path_id].size() * 2 + scaffold_bp.size() + 2);
        cuts.insert(cuts.end(), scaffold_bp.begin(), scaffold_bp.end());
        for (const Block& block : blocks[path_id]) {
            cuts.push_back(block.begin);
            cuts.push_back(block.end);
        }
        for (const Placement& placement : retained[path_id]) {
            cuts.push_back(placement.left);
            cuts.push_back(placement.right);
        }
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

        const std::string& contig = original_contig(*path.path);
        std::vector<uint32_t> backbone;
        backbone.reserve(cuts.size() - 1);
        PathRecord reference_path;  // the backbone, with a segment of N's at each scaffold join
        reference_path.name = contig;
        uint64_t contig_end = 0;  // where the last piece ends on the original contig
        for (size_t i = 1; i < cuts.size(); ++i) {
            if (cuts[i - 1] >= cuts[i]) continue;
            const uint64_t begin = cuts[i - 1];
            const uint64_t end = cuts[i];
            const ContigRange piece = path_to_contig_range(*path.path, begin, end);  // on the original contig
            if (std::binary_search(scaffold_bp.begin(), scaffold_bp.end(), begin)) {
                reference_path.segments.push_back({static_cast<uint32_t>(output.segments.size()), false});
                output.segments.push_back({contig + ':' + std::to_string(contig_end) + '-' + std::to_string(piece.begin), std::string(piece.begin - contig_end, 'N'), {}, piece.begin - contig_end});
            }
            const std::string base = contig + ':' + std::to_string(piece.begin) + '-' + std::to_string(piece.end);
            std::string name = base;
            for (size_t copy = 2; !backbone_names.insert(name).second; ++copy) name = base + '_' + std::to_string(copy);
            const std::string sequence = path.sequence.empty() ? "*" : path.sequence.substr(begin, end - begin);
            backbone.push_back(static_cast<uint32_t>(output.segments.size()));
            reference_path.segments.push_back({backbone.back(), false});
            output.segments.push_back({name, sequence, {}, end - begin});
            contig_end = piece.end;
        }

        for (size_t i = 1; i < reference_path.segments.size(); ++i) {
            output.edges.push_back({reference_path.segments[i - 1].first, reference_path.segments[i].first, false, false});
        }
        output.paths.push_back(std::move(reference_path));

        for (const Placement& placement : retained[path_id]) {
            const auto left_cut = std::lower_bound(cuts.begin(), cuts.end(), placement.left);
            const auto right_cut = std::lower_bound(cuts.begin(), cuts.end(), placement.right);
            if (left_cut == cuts.begin() || right_cut == cuts.end() || *left_cut != placement.left || *right_cut != placement.right) continue;

            const size_t left_index = static_cast<size_t>(left_cut - cuts.begin() - 1);
            const size_t right_index = static_cast<size_t>(right_cut - cuts.begin());
            if (left_index >= backbone.size() || right_index >= backbone.size()) continue;

            const auto& alleles = bubbles_[placement.bubble].get_paths();
            ++retained_bubbles;
            for (uint32_t allele_id = 0; allele_id < alleles.size(); ++allele_id) {
                if (allele_id == placement.reference_allele || alleles[allele_id].size() < 2) continue;

                std::vector<Vertex> allele = alleles[allele_id];
                if (placement.reverse) reverse_walk(allele);

                PathRecord route;
                route.name = "m" + std::to_string(placement.bubble) + (placement.place ? "." + std::to_string(placement.place + 1) : "")
                    + ".p" + std::to_string(allele_id);
                const auto& bubble = bubbles_[placement.bubble];
                route.tags = "\tBI:i:" + std::to_string(placement.bubble)
                    + "\tPI:i:" + std::to_string(allele_id)
                    + "\tSR:Z:" + graph_.vertex_name(bubble.get_source())
                    + "\tSK:Z:" + graph_.vertex_name(bubble.get_sink());
                route.segments.push_back({backbone[left_index], false});

                for (size_t i = 1; i + 1 < allele.size(); ++i) {
                    const NodeId sid = allele[i].node();
                    const uint32_t segment = add_original_node(sid);
                    if (segment == UINT32_MAX) continue;
                    route.segments.push_back({segment, allele[i].is_reverse()});
                }
                route.segments.push_back({backbone[right_index], false});

                for (size_t i = 1; i < route.segments.size(); ++i) {
                    output.edges.push_back({
                        route.segments[i - 1].first, route.segments[i].first,
                        route.segments[i - 1].second, route.segments[i].second
                    });
                }
                output.paths.push_back(std::move(route));
            }
        }
    }

    std::sort(output.edges.begin(), output.edges.end(), [](const Edge& a, const Edge& b) {
        return a.key() < b.key();
    });
    output.edges.erase(std::unique(output.edges.begin(), output.edges.end(), [](const Edge& a, const Edge& b) {
        return a.key() == b.key();
    }), output.edges.end());

    SAVE with_seq(prefix + ".mosaic.gfa.gz", graph_.threads());
    SAVE no_seq(prefix + ".mosaic.noseq.gfa.gz", graph_.threads());
    const std::string header = gfa_header(command_line, {
        {"S", "LN:i", "node length (bp)"},
        {"S", "SN:Z", "samples, or sample haplotypes, that carry the node"},
        {"S", "CX:i", "1 for a node of a complex region, left unmerged"},
        {"P", "BI:i", "bubble id"},
        {"P", "PI:i", "allele path id within the bubble"},
        {"P", "SR:Z", "bubble source node"},
        {"P", "SK:Z", "bubble sink node"},
    });
    with_seq.save(header);
    no_seq.save(header);

    for (const Segment& segment : output.segments) {
        const std::string tags = "\tLN:i:" + std::to_string(segment.length) + segment.tags + '\n';
        with_seq.save("S\t" + segment.name + '\t' + (segment.sequence.empty() ? "*" : segment.sequence) + tags);
        no_seq.save("S\t" + segment.name + "\t*" + tags);
    }
    for (const Edge& edge : output.edges) {
        const std::string line = "L\t" + output.segments[edge.from].name + '\t'
            + (edge.from_reverse ? '-' : '+') + '\t' + output.segments[edge.to].name + '\t'
            + (edge.to_reverse ? '-' : '+') + "\t0M\n";
        with_seq.save(line);
        no_seq.save(line);
    }
    for (const PathRecord& path : output.paths) {
        if (path.segments.empty()) continue;
        std::ostringstream line;
        line << "P\t" << path.name << '\t';
        for (size_t i = 0; i < path.segments.size(); ++i) {
            if (i) line << ',';
            line << output.segments[path.segments[i].first].name << (path.segments[i].second ? '-' : '+');
        }
        line << '\t';
        if (path.segments.size() == 1) line << '*';
        else {
            for (size_t i = 1; i < path.segments.size(); ++i) {
                if (i > 1) line << ',';
                line << "0M";
            }
        }
        line << path.tags << '\n';
        with_seq.save(line.str());
        no_seq.save(line.str());
    }

    log_stream() << "  - Regions around mosaic sites (--mosaic_flank): " << block_count << "\n";
    log_stream() << "  - Bubbles kept in them (a bubble at several places counts at each): " << retained_bubbles << "\n";
    log_stream() << "  - Nodes written: " << output.segments.size() << "\n";
}
