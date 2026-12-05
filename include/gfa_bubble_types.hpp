#pragma once
#include <algorithm>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "gfa_parser_types.hpp"

namespace GfaBubble {

struct ReferencePath {
    std::string name;
    std::vector<Vertex> vertices;
    uint64_t trimmed_bp{0};                // bp cut off the start of the contig (P line tag TB:i)
    uint64_t trimmed_end_bp{0};            // bp cut off the end of the contig (P line tag TE:i)
    std::string contig;                    // the original contig, without the sample prefix, when it is not the name
    std::vector<ContigEdit> contig_edits;  // edited contig stretches (P line tag CE:Z)
    std::vector<uint64_t> scaffold_bp;     // path bp where a contig after scaffold N's starts: no allele or sequence context across them

    // Path bp first and last lie on the two sides of scaffold N's
    bool spans_scaffold(uint64_t first, uint64_t last) const
    {
        const auto join = std::upper_bound(scaffold_bp.begin(), scaffold_bp.end(), first);
        return join != scaffold_bp.end() && *join <= last;
    }
};

enum class Type : uint8_t {
    Tip,        // bubble formed by dead-end branches
    InDel,      // insertion/deletion bubble
    Normal,     // ordinary alternative path bubble
    SameSource, // Homologous paths from the same source
    DiffSource  // Homologous paths from different sources
};

struct Bubble {
    Bubble() = default;
    Bubble(Vertex s, Vertex t, std::vector<std::vector<Vertex>> p, Type type, uint64_t len = 0)
        : source_(s), sink_(t), paths_(std::move(p)), type_(type), len_(len) {}

    // Setters
    void set_source(Vertex s) { source_ = s; }
    void set_sink(Vertex t) { sink_ = t; }
    void set_paths(std::vector<std::vector<Vertex>> p) { paths_ = std::move(p); }
    void set_path_clusters(std::vector<uint32_t> clusters) { path_clusters_ = std::move(clusters); }
    void set_type(Type t) { type_ = t; }
    void set_len(uint64_t len) { len_ = len; }

    // Getters
    Vertex   get_source() const noexcept { return source_; }
    Vertex   get_sink()   const noexcept { return sink_;   }
    uint64_t get_len()    const noexcept { return len_;    }
    const std::vector<std::vector<Vertex>>& get_paths() const noexcept { return paths_; }
    const std::vector<uint32_t>& get_path_clusters() const noexcept { return path_clusters_; }
    std::string get_type() const {
        switch (type_) {
            case Type::Tip:    return "Tip";
            case Type::InDel:  return "Indel";
            case Type::Normal: return "Normal";
        }
        return "unknown";
    }

private:
    Vertex source_{Vertex::none()};
    Vertex sink_{Vertex::none()};
    std::vector<std::vector<Vertex>> paths_;
    std::vector<uint32_t> path_clusters_;
    Type type_{Type::Normal};  // "Tip", "InDel", "Normal"
    uint64_t len_{0};
};

struct VcfRecord {
    std::string chrom;
    uint32_t pos{0};
    uint32_t end{0};
    uint32_t bubble_pos{0};  // the whole bubble before trimming, 1-based: last base of the source to first base of the sink
    uint32_t bubble_end{0};
    std::string id;
    std::string ref;
    std::string alt;
    std::string src;
    std::string snk;
    uint32_t ns{0};
    uint64_t ln{0};
    uint32_t nc{0};
    std::string vt;
    std::string mt;
    std::string tf;
    std::vector<std::string> path_names;
    std::vector<std::string> sample_gt_tokens;  // GT column of each sample haplotype
    std::string sample_uts;                     // UT of each sample haplotype (the unitigs of its calls, by allele), tab-separated: one string
    bool marked{false};                         // an allele is mosaic (tissue mode) or denovo (trio mode)
    std::vector<std::pair<uint32_t, uint32_t>> denovo_calls;  // GT column and allele of each child call that makes an allele denovo (trio mode)
    std::vector<uint32_t> germline_alleles;                   // with denovo calls: the alleles a child haplotype and its parent have

    // REF for 0, else that ALT
    std::string_view allele(size_t index) const
    {
        if (index == 0) return ref;
        size_t begin = 0;
        while (--index > 0) begin = alt.find(',', begin) + 1;
        return std::string_view(alt).substr(begin, alt.find(',', begin) - begin);
    }

    // This record starts right after before and makes the same change with its ALT: either ALT alone spells the same sequence
    bool same_change_after(const VcfRecord& before, size_t before_allele, size_t this_allele) const
    {
        if (pos != before.end + 1 || before_allele == 0 || this_allele == 0) return false;
        return std::string(before.allele(before_allele)) + ref == before.ref + std::string(allele(this_allele));
    }

    // This record's bubble holds the bubble of other
    bool holds_bubble(const VcfRecord& other) const { return bubble_pos <= other.bubble_pos && other.bubble_end <= bubble_end; }
};

struct MosaicSite {
    std::string chrom;
    uint32_t begin{0};  // 0-based, half-open
    uint32_t end{0};
};


// For homologous path finding (v0.1.3-r11, 2026-06-13)
struct BubbleBranchPairs_ {
    std::unordered_map<NodeId, std::vector<uint32_t>> seg_to_groups;  // node -> bubble group ids

    bool empty() const {
        return seg_to_groups.empty();
    }
};


struct NodeGroupEntry {
    std::vector<Vertex> vtxs;
    double min_similarity{0.0};
};

struct HomologousParam {
    uint32_t min_source_len{100000};
    double   min_similarity{0.9};
    uint64_t min_path_bp{100000};  // The minimum total length of the path
    Type type{Type::SameSource};

    HomologousParam(uint32_t min_source_len, double min_similarity, uint64_t min_path_bp, Type type)
        : min_source_len(min_source_len), min_similarity(min_similarity), min_path_bp(min_path_bp), type(type) {}

    void set_preset_sameSource() {
        min_source_len = 1e5;
        min_similarity = 0.8;
        min_path_bp = 1e5;
        type = Type::SameSource;
    }
    void set_preset_diffSource() {
        min_source_len = 1e6;
        min_similarity = 0.9;
        min_path_bp = 3e6;
        type = Type::DiffSource;
    }
};
struct HomologousPath {
    std::vector<Vertex> sources;
    std::vector<Vertex> starts;
    std::vector<Vertex> ends;
    std::vector<std::uint64_t> lens;  // The size of lens is equal to sources/starts/ends.
    std::vector<std::vector<Vertex>> paths;  // <start1->end1, start2->end2, ...>
    std::vector<uint32_t> path_clusters;
    double min_hi_similarity = 0.0;
    double max_hi_similarity = 0.0;
    Type type = Type::SameSource;  // "SameSource" or "DiffSource"
    bool path_guided = false;      // paths were walked directly from contig P-lines

    const std::vector<std::vector<Vertex>>& get_paths() const noexcept { return paths; }
    const std::vector<uint32_t>& get_path_clusters() const noexcept { return path_clusters; }

    std::string get_type() const {
        switch (type) {
            case Type::SameSource: return "SameSource";
            case Type::DiffSource: return "DiffSource";
            default: return "unknown";
        }
    }
};

struct HomoTask_ {
    Type type{Type::SameSource};
    uint32_t topo_rank{UINT32_MAX};
    Vertex tie_vertex{Vertex::none()};
    std::vector<Vertex> srcs;
};

} // namespace GfaBubble
