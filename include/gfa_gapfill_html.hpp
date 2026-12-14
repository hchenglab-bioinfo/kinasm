#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace gapfill_html {

struct Contig {
    uint32_t id{0}, component{0};
    uint8_t hap{0};
    uint64_t bp{0}, backbone_bp{0};
    int64_t start{0};
    bool reverse{false};
    std::string name, sample, first_vertex, last_vertex;
    std::string contig;  // the original contig
};

struct Connection {
    // Spanning contig that proves the two target boundaries are connected.
    uint32_t component{0}, left{0}, right{0}, bridge{0}, phase_bridge{0};
    double phase_left{0.0}, phase_right{0.0};
    uint64_t phase_left_target_bp{0}, phase_left_bridge_bp{0};
    uint64_t phase_right_target_bp{0}, phase_right_bridge_bp{0};
    double phase_score{0.5};
    double phase_prob{-1.0};  // --part_phase: the share of phase sites agreeing with the bridge at the weaker end; -1 for other samples
    std::array<uint32_t, 4> phase_sites{};  // --part_phase: same and opposite phase sites at the left end, then at the right end
    std::array<uint64_t, 2> phase_sites_bp{};  // --part_phase: bp from each gap end to its farthest phase site
    bool copied{false};  // the fill copies the bridge
    bool homolog_span{false};
    int64_t gap_bp{0};  // gap between the two target contigs; negative when they overlap
    uint64_t left_cut_bp{0}, right_cut_bp{0}; // target contig cuts
    uint64_t bridge_left_bp{0}, bridge_right_bp{0};
    std::array<uint64_t, 2> left_kept{}, right_kept{}, bridge_span{};  // kept parts of the left and right contigs and the bridge span, on their original contigs

    // Node-level path used for the actual gap sequence.
    uint64_t walk_length{0}, walk_left_cut_bp{0}, walk_right_cut_bp{0};
    std::string status;
};

// A scaffold join of the sample outputs: N's between two neighbouring contigs that no fill joins
struct ScaffoldJoin {
    uint32_t component{0}, left{0}, right{0};
    uint64_t left_cut_bp{0}, right_cut_bp{0};
    int64_t gap_bp{0};
};

std::string json_string(const std::string& value);

void save(
    const std::string& file,
    const std::vector<Contig>& contigs,
    const std::vector<Connection>& connections,
    const std::vector<ScaffoldJoin>& scaffold_joins,
    uint64_t scaffold_n,
    double phase_prob
);

}  // namespace gapfill_html
