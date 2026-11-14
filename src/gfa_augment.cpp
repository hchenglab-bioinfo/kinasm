#include "../include/gfa_augment.hpp"
#include "../include/kvcf.hpp"
#include "../include/gfa_name.hpp"
#include "../include/logger.hpp"

#include <algorithm>
#include <cctype>
#include <iterator>
#include <stdexcept>
#include <unordered_set>

namespace {

std::string upper(std::string value) {
    for (char& c : value) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return value;
}

bool literal_allele(const std::string& allele) {
    if (allele.empty()) return false;
    for (unsigned char c : allele) {
        c = static_cast<unsigned char>(std::toupper(c));
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return false;
    }
    return true;
}

void append_op(std::vector<CIGAR::COp>& ops, uint32_t len, char op) {
    if (len == 0) return;
    if (!ops.empty() && ops.back().op == op) ops.back().len += len;
    else ops.emplace_back(len, op);
}

std::vector<CIGAR::COp> allele_ops(uint32_t ref_len, uint32_t alt_len) {
    const uint32_t paired = std::min(ref_len, alt_len);
    std::vector<CIGAR::COp> ops;
    ops.reserve(3);
    append_op(ops, paired, 'X');
    append_op(ops, ref_len - paired, 'D');
    append_op(ops, alt_len - paired, 'I');
    return ops;
}

} // namespace

GfaAugmenter::Stats GfaAugmenter::read_vcfs_(
    const std::vector<std::string>& files,
    VcfSampleMode sample_mode
) {
    variants_.assign(nodes_.size(), {});
    Stats stats;
    const bool read_genotypes = sample_mode == VcfSampleMode::Genotype;

    for (const std::string& file : files) {
        kvcf::Reader reader(file, threads_);
        kvcf::Record rec;
        std::vector<uint32_t> sample_ids;
        std::vector<std::vector<uint32_t>> haplotype_ids;

        while (reader.next(rec)) {
            NodeId sid = NodeId::none();
            const auto original_it = original_name_to_id_.find(rec.chrom);
            if (original_it != original_name_to_id_.end()) sid = original_it->second;
            if (sid == NodeId::none()) sid = node_id(rec.chrom);
            if (sid == NodeId::none()) {
                error_stream() << file + ":" + std::to_string(rec.line_no) + ": CHROM '" + rec.chrom + "' is not a GFA node" << std::endl;
                std::exit(1);
            }

            const GfaNode& node = nodes_[sid];
            if (node.deleted) continue;
            if (node.sequence.empty() || node.sequence == "*") {
                error_stream() << file + ":" + std::to_string(rec.line_no) + ": node '" + rec.chrom + "' has no sequence" << std::endl;
                std::exit(1);
            }
            if (!literal_allele(rec.ref)) {
                error_stream() << file + ":" + std::to_string(rec.line_no) + ": unsupported REF allele" << std::endl;
                std::exit(1);
            }
            for (const std::string& alt : rec.alts) {
                if (!literal_allele(alt)) {
                    error_stream() << file + ":" + std::to_string(rec.line_no) + ": unsupported symbolic/breakend ALT: " + alt << std::endl;
                    std::exit(1);
                }
            }

            const uint64_t beg64 = uint64_t(rec.pos) - 1;
            const uint64_t end64 = beg64 + rec.ref.size();
            if (end64 > node.length || end64 > node.sequence.size()) {
                error_stream() << file + ":" + std::to_string(rec.line_no) + ": REF interval exceeds node '" + rec.chrom + "'" << std::endl;
                std::exit(1);
            }

            const uint32_t beg = static_cast<uint32_t>(beg64);
            const uint32_t end = static_cast<uint32_t>(end64);
            const std::string ref = upper(rec.ref);
            if (upper(node.sequence.substr(beg, ref.size())) != ref) {
                error_stream() << file + ":" + std::to_string(rec.line_no) + ": REF does not match node '" + rec.chrom + "'" << std::endl;
                std::exit(1);
            }

            const bool mt_is_ref = rec.mutation_types.size() == rec.alts.size() + 1;
            const bool mt_is_alt = rec.mutation_types.size() == rec.alts.size();

            std::vector<AltInput> alts;
            alts.reserve(rec.alts.size());
            for (size_t i = 0; i < rec.alts.size(); ++i) {
                const size_t mt_index = i + (mt_is_ref ? 1 : 0);
                std::string type;
                if (mt_is_ref || mt_is_alt) type = rec.mutation_types[mt_index];
                alts.push_back({
                    rec.alts[i],
                    read_genotypes ? std::vector<uint32_t>{} : node.sample_ids,
                    std::move(type)
                });
            }

            std::vector<uint32_t> ref_sample_ids;
            std::string ref_type;
            if (read_genotypes) {
                const std::vector<std::string>& samples = reader.samples();
                if (sample_ids.empty()) {
                    sample_ids.assign(samples.size(), UINT32_MAX);
                    haplotype_ids.resize(samples.size());
                }
                for (const kvcf::AlleleCall& call : rec.allele_calls) {
                    if (call.sample >= samples.size() || call.allele > alts.size()) {
                        error_stream() << file + ":" + std::to_string(rec.line_no) + ": GT allele exceeds the ALT count" << std::endl;
                        std::exit(1);
                    }

                    uint32_t id = UINT32_MAX;
                    if (call.ploidy == 1) {
                        id = sample_ids[call.sample];
                        if (id == UINT32_MAX) {
                            id = sample_ids[call.sample] = SN_id_or_add_(samples[call.sample]);
                        }
                    } else {
                        std::vector<uint32_t>& ids = haplotype_ids[call.sample];
                        if (ids.size() <= call.haplotype) ids.resize(call.haplotype + 1, UINT32_MAX);
                        id = ids[call.haplotype];
                        if (id == UINT32_MAX) {
                            id = ids[call.haplotype] = SN_id_or_add_(
                                samples[call.sample] + ".hap" + std::to_string(call.haplotype + 1)
                            );
                        }
                    }
                    std::vector<uint32_t>& ids = call.allele == 0 ?
                        ref_sample_ids : alts[call.allele - 1].sample_ids;
                    ids.push_back(id);
                }

                std::sort(ref_sample_ids.begin(), ref_sample_ids.end());
                ref_sample_ids.erase(std::unique(ref_sample_ids.begin(), ref_sample_ids.end()), ref_sample_ids.end());
                for (AltInput& alt : alts) {
                    std::sort(alt.sample_ids.begin(), alt.sample_ids.end());
                    alt.sample_ids.erase(std::unique(alt.sample_ids.begin(), alt.sample_ids.end()), alt.sample_ids.end());
                }
                if (mt_is_ref) ref_type = rec.mutation_types.front();
            }

            variants_[sid].push_back({
                beg, end, rec.id, ref,
                std::move(ref_sample_ids), std::move(ref_type), std::move(alts)
            });
            ++stats.records;
        }
    }
    return stats;
}

void GfaAugmenter::sort_variants_() {
    for (auto& variants : variants_) {
        std::sort(variants.begin(), variants.end(), [](const VariantInput& a, const VariantInput& b) {
            return a.beg < b.beg || (a.beg == b.beg && a.end < b.end);
        });
    }
}

void GfaAugmenter::create_alt_nodes_() {
    alt_nodes_.clear();
    uint64_t serial = 1;

    for (uint32_t sid = 0; sid < variants_.size(); ++sid) {
        for (const VariantInput& variant : variants_[sid]) {
            for (const AltInput& input : variant.alts) {
                const std::string alt = upper(input.sequence);
                if (alt == variant.ref) continue;

                std::string temporary_name;
                do { temporary_name = "__fuguasm_vcf_" + std::to_string(serial++); }
                while (node_id(temporary_name) != NodeId::none());

                const NodeId alt_sid = add_node_(temporary_name, alt, input.sample_ids);
                if (!input.type.empty()) {
                    GfaAuxParser::append_str_tag(nodes_[alt_sid].aux.aux_data, "VT", input.type);
                }
                if (!variant.id.empty() && variant.id != ".") {
                    GfaAuxParser::append_str_tag(nodes_[alt_sid].aux.aux_data, "VI", variant.id);
                }
                alt_nodes_.push_back({NodeId(sid), alt_sid, variant.beg, variant.end});
            }
        }
    }
}

void GfaAugmenter::inject_variant_alignments_() {
    for (const AltNode& alt : alt_nodes_) {
        cuts_[alt.ref_sid].v.push_back(alt.ref_beg);
        cuts_[alt.ref_sid].v.push_back(alt.ref_end);

        auto ops = allele_ops(alt.ref_end - alt.ref_beg, nodes_[alt.alt_sid].length);
        bubble_aligns_.emplace_back(
            nodes_[alt.ref_sid].name, nodes_[alt.alt_sid].name,
            alt.ref_beg, alt.ref_end, 0, nodes_[alt.alt_sid].length,
            alt.ref_sid.forward(), alt.alt_sid.forward(),
            60, std::move(ops)
        );
        bubble_aligns_.back().force_cuts = true;
    }
}

Vertex GfaAugmenter::materialized_vertex_(SegReplace::Seg interval) const {
    gfaName namer;
    const NodeId sid(static_cast<uint32_t>(SegReplace::Interval::seg_id(interval)));
    if (sid >= nodes_.size()) {
        error_stream() << "invalid canonical VCF interval node" << std::endl;
        std::exit(1);
    }

    NodeId output_sid = sid;
    const uint32_t beg = SegReplace::Interval::beg(interval);
    const uint32_t end = SegReplace::Interval::end(interval);
    if (beg != 0 || end != nodes_[sid].length) {
        const std::string name = namer.format_interval_name(nodes_[sid].name, beg, end, false);
        output_sid = node_id(name);
        if (output_sid == NodeId::none()) {
            error_stream() << "canonical VCF interval was not materialized: " + name << std::endl;
            std::exit(1);
        }
    }
    return Vertex(output_sid, SegReplace::Interval::is_reverse(interval));
}

void GfaAugmenter::annotate_ref_nodes_(const SegReplace::Expander& expander) {
    for (uint32_t sid = 0; sid < variants_.size(); ++sid) {
        const std::vector<uint32_t>& cuts = cuts_[sid].v;
        for (const VariantInput& variant : variants_[sid]) {
            if (variant.ref_sample_ids.empty()) continue;

            const auto first = std::lower_bound(cuts.begin(), cuts.end(), variant.beg);
            const auto last = std::lower_bound(cuts.begin(), cuts.end(), variant.end);
            if (first == cuts.end() || last == cuts.end() || *first != variant.beg || *last != variant.end) {
                error_stream() << "missing VCF interval cut points" << std::endl;
                std::exit(1);
            }

            GfaAux tags;
            if (!variant.ref_type.empty()) {
                GfaAuxParser::append_str_tag(tags.aux_data, "VT", variant.ref_type);
            }
            for (auto cut = first; cut != last; ++cut) {
                const SegReplace::Seg piece = SegReplace::Interval::pack(sid, *cut, *std::next(cut), false);
                for (SegReplace::Seg interval : expander.query(piece)) {
                    GfaNode& node = nodes_[materialized_vertex_(interval).node()];
                    merge_sample_ids_into(node.sample_ids, variant.ref_sample_ids);
                    if (!variant.ref_type.empty()) merge_variant_tags_into(node.aux, tags);
                }
            }
        }
    }
}

void GfaAugmenter::connect_alt_nodes_(const SegReplace::Expander& expander) {

    for (const AltNode& alt : alt_nodes_) {
        const auto& cuts = cuts_[alt.ref_sid].v;
        const auto first_cut = std::lower_bound(cuts.begin(), cuts.end(), alt.ref_beg);
        const auto last_cut = std::lower_bound(cuts.begin(), cuts.end(), alt.ref_end);
        if (first_cut == cuts.end() || last_cut == cuts.end() ||
            *first_cut != alt.ref_beg || *last_cut != alt.ref_end || first_cut == last_cut) {
            error_stream() << "missing VCF interval cut points" << std::endl;
            std::exit(1);
        }

        const SegReplace::Seg first_piece = SegReplace::Interval::pack(
            alt.ref_sid, *first_cut, *std::next(first_cut), false
        );
        const SegReplace::Seg last_piece = SegReplace::Interval::pack(
            alt.ref_sid, *std::prev(last_cut), *last_cut, false
        );
        const SegReplace::Expansion first_expansion = expander.query(first_piece);
        const SegReplace::Expansion last_expansion = expander.query(last_piece);
        if (first_expansion.empty() || last_expansion.empty()) {
            error_stream() << "empty canonical expansion for VCF interval boundary" << std::endl;
            std::exit(1);
        }

        const Vertex first = materialized_vertex_(first_expansion.front());
        const Vertex last = materialized_vertex_(last_expansion.back());
        const Vertex alt_vertex = alt.alt_sid.forward();

        std::vector<Vertex> incoming;
        std::vector<Vertex> outgoing;
        for (const GfaArc* arc : in_arcs(first)) incoming.push_back(arc->source);
        for (const GfaArc& arc : out_arcs(last)) outgoing.push_back(arc.target);
        std::sort(incoming.begin(), incoming.end());
        incoming.erase(std::unique(incoming.begin(), incoming.end()), incoming.end());
        std::sort(outgoing.begin(), outgoing.end());
        outgoing.erase(std::unique(outgoing.begin(), outgoing.end()), outgoing.end());

        for (Vertex source : incoming) add_arc_(source, alt_vertex, 0, 0);
        for (Vertex target : outgoing) add_arc_(alt_vertex, target, 0, 0);
    }
    rebuild_after_edits_();
}

void GfaAugmenter::rename_alt_nodes_(const std::string& prefix) {
    uint64_t serial = 1;
    for (AltNode& alt : alt_nodes_) {
        GfaNode& node = nodes_[alt.alt_sid];
        if (node.deleted) continue;

        std::string name;
        do { name = prefix + "A" + std::to_string(serial++); }
        while (node_id(name) != NodeId::none());
        name_to_id_map_.erase(node.name);
        node.name = name;
        name_to_id_map_[name] = alt.alt_sid;
    }
}

void GfaAugmenter::run_augment_pipeline_(const std::string& prefix) {
    bubble_aligns_.clear();
    cuts_.clear();
    rulemap_.clear();

    prune_overlaps_();
    initialize_cuts_();
    overlaps_align_();
    dedup_aligns_(bubble_aligns_.size());
    inject_variant_alignments_();

    const auto groups = build_align_groups_();
    build_propagate_prune_cuts_(groups);
    if (DEBUG_ENABLED) print_cuts_(cuts_);
    build_rulemap_(groups);

    SegReplace::Expander expander = build_SegReplace_();
    expander.save_map(prefix + ".augment.map.gz", threads_);
    expand_and_rewire_edges_(expander);
    annotate_ref_nodes_(expander);
    connect_alt_nodes_(expander);
    remove_unused_nodes_();
}

GfaAugmenter::Stats GfaAugmenter::augment(
    const std::string& file,
    const std::string& prefix
) {
    stage_stream() << "Adding VCF ALT alleles to the graph ...\n";

    Stats stats = read_vcfs_({file}, VcfSampleMode::Genotype);
    if (stats.records == 0) return stats;
    sort_variants_();
    create_alt_nodes_();
    stats.alleles = alt_nodes_.size();
    stats.split_segments = std::count_if(variants_.begin(), variants_.end(), [](const auto& v) { return !v.empty(); });
    if (alt_nodes_.empty()) return stats;

    run_augment_pipeline_(prefix);
    rename_alt_nodes_();

    stage_stream() << "Summarizing the added alleles ...\n";
    log_stream() << "  - ALT alleles added: " << stats.alleles << '\n';
    log_stream() << "  - VCF records used: " << stats.records << '\n';
    log_stream() << "  - Nodes with ALT alleles: " << stats.split_segments << "\n";

    return stats;
}
