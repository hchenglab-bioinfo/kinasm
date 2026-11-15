#include "gfa_gapfill_logger.hpp"

#include "gfa_gapfill.hpp"
#include "logger.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <tuple>
#include <unordered_map>

namespace {

std::string metric(double value) {
    if (value < 0.0) return "NA";
    std::ostringstream out;
    out << std::fixed << std::setprecision(2) << value;
    return out.str();
}

std::string boundary_table_header() {
    std::ostringstream out;
    out << "  - " << std::left << std::setw(9) << "Boundary"
        << std::right << std::setw(8) << "Phase"
        << std::setw(18) << "Bubble bp";
    return out.str();
}

std::string boundary_table_row(
    const char* label,
    const GfaGapfillDebugger::BoundarySupport& support
) {
    std::ostringstream bubble;
    bubble << support.first_bubble_bp << '/' << support.second_bubble_bp;
    std::ostringstream out;
    out << "  - " << std::left << std::setw(9) << label
        << std::right << std::setw(8) << metric(support.phase)
        << std::setw(18) << bubble.str();
    return out.str();
}

}  // namespace

std::vector<std::string> format_table(const std::vector<std::vector<std::string>>& rows, const char* align) {
    const size_t columns = rows[0].size();
    std::vector<size_t> width(columns, 0), body(columns, 0);  // widest cell, widest cell below the header
    for (size_t r = 0; r < rows.size(); ++r) {
        for (size_t k = 0; k < columns; ++k) {
            width[k] = std::max(width[k], rows[r][k].size());
            if (r > 0) body[k] = std::max(body[k], rows[r][k].size());
        }
    }
    std::string border = "  +";
    for (size_t k = 0; k < columns; ++k) border += std::string(width[k] + 2, '-') + '+';
    std::vector<std::string> lines{border};
    for (size_t r = 0; r < rows.size(); ++r) {
        std::string line = "  |";
        for (size_t k = 0; k < columns; ++k) {
            const size_t size = rows[r][k].size(), space = width[k] - size;
            const size_t before = r == 0 ? space / 2 : align[k] == 'l' ? 0 : align[k] == 'r' ? space : (width[k] - body[k]) / 2 + body[k] - size;
            line += ' ' + std::string(before, ' ') + rows[r][k] + std::string(space - before, ' ') + " |";
        }
        lines.push_back(line);
        if (r == 0) lines.push_back(border);
    }
    lines.push_back(border);
    return lines;
}

std::string format_mb(int64_t bp, bool round_up) {
    return format_decimal((round_up ? std::ceil(bp / 1e4) : std::floor(bp / 1e4)) / 100, 2);
}

std::vector<std::string> format_contig_moves(const std::vector<ContigMove>& moves) {
    if (moves.empty()) return {};

    // ------------------------------------------------ Moves by component and start, each followed by the trims of its contig ------------------------------------------------
    std::unordered_map<std::string, size_t> moved_as;  // new name -> its move
    for (size_t i = 0; i < moves.size(); ++i) {
        if (moves[i].action == ContigAction::moved) moved_as.emplace(moves[i].new_name, i);
    }
    std::vector<std::tuple<uint32_t, int64_t, size_t, size_t>> order;  // (component, start of the move, the move, the row)
    for (size_t i = 0; i < moves.size(); ++i) {
        const auto it = moves[i].action == ContigAction::moved ? moved_as.end() : moved_as.find(moves[i].contig);
        const size_t lead = it == moved_as.end() ? i : it->second;
        order.emplace_back(moves[i].component, moves[lead].begin, lead, i);
    }
    std::sort(order.begin(), order.end());

    // ------------------------------------------------ Table ------------------------------------------------
    static const char* const actions[] = {"moved", "trimmed", "removed"};
    std::vector<std::vector<std::string>> rows{{"Component", "Action", "Contig", "Start (Mb)", "End (Mb)", "New name"}};
    for (const auto& [component, start, lead, i] : order) {
        const ContigMove& move = moves[i];
        rows.push_back({std::to_string(component), actions[static_cast<size_t>(move.action)], move.contig, format_mb(move.begin, false), format_mb(move.end, true), move.new_name});
    }
    return format_table(rows, "nlrrrr");
}

void GfaGapfillDebugger::path(
    const std::string& name,
    const std::string& decision,
    const std::string& sample,
    uint8_t hap,
    uint32_t component,
    size_t nodes,
    uint64_t bp,
    const std::string& first,
    bool first_reverse,
    const std::string& last,
    bool last_reverse
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Path: " << name << '\n';
    debug_stream() << "  - Decision: " << decision << '\n';
    if (decision != "keep") return;
    debug_stream() << "  - Sample: " << sample << '\n';
    debug_stream() << "  - Component: " << component << " hap=" << static_cast<uint32_t>(hap) << '\n';
    debug_stream() << "  - Size: nodes=" << nodes << " bp=" << bp << '\n';
    debug_stream() << "  - Endpoints: " << first << (first_reverse ? '-' : '+')
                   << " -> " << last << (last_reverse ? '-' : '+') << '\n';
}

void GfaGapfillDebugger::component(const std::string& sample, uint32_t component, size_t paths) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Component: " << component << '\n';
    debug_stream() << "  - Sample: " << sample << '\n';
    debug_stream() << "  - Contig paths: " << paths << '\n';
}

void GfaGapfillDebugger::overlap(
    const std::string& a,
    const std::string& b,
    uint64_t shared_bp,
    uint64_t overlap_bp,
    double similarity,
    double a_fraction,
    double b_fraction,
    const BoundarySupport& left,
    const BoundarySupport& right
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Overlap support:\n";
    debug_stream() << "  - Paths: " << a << " <-> " << b << '\n';
    debug_stream() << "  - Whole-node bp: shared=" << shared_bp << " overlap=" << overlap_bp << " similarity=" << std::fixed << std::setprecision(3) << similarity << '\n';
    debug_stream() << "  - Contig overlap fractions: " << std::fixed << std::setprecision(3) << a_fraction << ", " << b_fraction << '\n';
    std::ostringstream left_line;
    left_line << std::fixed << std::setprecision(3) << "  - Left overlap boundary: phase=";
    if (left.phase < 0.0) left_line << "NA";
    else left_line << left.phase;
    left_line << " bubble_bp=" << left.first_bubble_bp << '/' << left.second_bubble_bp;
    debug_stream() << left_line.str() << '\n';

    std::ostringstream right_line;
    right_line << std::fixed << std::setprecision(3) << "  - Right overlap boundary: phase=";
    if (right.phase < 0.0) right_line << "NA";
    else right_line << right.phase;
    right_line << " bubble_bp=" << right.first_bubble_bp << '/' << right.second_bubble_bp;
    debug_stream() << right_line.str() << '\n';
}

void GfaGapfillDebugger::search(
    const std::string& sample,
    size_t paths,
    uint64_t tested,
    uint64_t low_support,
    uint64_t wrong_group,
    uint64_t anchor_failed,
    size_t candidates
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Candidate search: " << sample << '\n';
    debug_stream() << "  - Contig paths: " << paths << '\n';
    debug_stream() << "  - Pairs tested: " << tested << '\n';
    debug_stream() << "  - Rejected: low_support=" << low_support << " wrong_group=" << wrong_group << " anchor_failed=" << anchor_failed << '\n';
    debug_stream() << "  - Candidates: " << candidates << '\n';
}

void GfaGapfillDebugger::phase_sites(
    const std::string& left,
    const std::string& right,
    const std::string& bridge,
    uint32_t left_same,
    uint32_t left_opposite,
    uint64_t left_sites_bp,
    uint32_t right_same,
    uint32_t right_opposite,
    uint64_t right_sites_bp,
    double phase_prob
) {
    if (!DEBUG_ENABLED) return;
    std::ostringstream out;
    out << "Phase sites: " << left << " -> " << right << " bridge=" << bridge
        << " left=" << left_same << ':' << left_opposite << '/' << left_sites_bp << "bp right=" << right_same << ':' << right_opposite << '/' << right_sites_bp << "bp"
        << " phase_prob=" << std::setprecision(17) << phase_prob;
    debug_stream() << out.str() << '\n';
}

void GfaGapfillDebugger::candidate(
    const std::string& left,
    const std::string& right,
    const std::string& bridge,
    uint32_t component,
    double left_phase,
    double right_phase,
    uint64_t left_target_bp,
    uint64_t left_bridge_bp,
    uint64_t right_target_bp,
    uint64_t right_bridge_bp,
    bool homolog_span,
    double phase_score
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Candidate:\n";
    debug_stream() << "  - Component: " << component << '\n';
    debug_stream() << "  - Left: " << left << '\n';
    debug_stream() << "  - Right: " << right << '\n';
    debug_stream() << "  - Bridge: " << bridge << '\n';
    const BoundarySupport left_support{left_phase, left_target_bp, left_bridge_bp};
    const BoundarySupport right_support{right_phase, right_target_bp, right_bridge_bp};
    debug_stream() << boundary_table_header() << '\n';
    debug_stream() << boundary_table_row("Left", left_support) << '\n';
    debug_stream() << boundary_table_row("Right", right_support) << '\n';
    debug_stream() << "  - Other hap spans gap: " << (homolog_span ? "yes" : "no") << '\n';
    debug_stream() << "  - Phase score: " << std::fixed << std::setprecision(3)
                   << phase_score << '\n';
}

void GfaGapfillDebugger::selection(
    const std::string& left,
    const std::string& right,
    const std::string& bridge,
    const std::string& decision
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Selection: " << decision << '\n';
    debug_stream() << "  - Left: " << left << '\n';
    debug_stream() << "  - Right: " << right << '\n';
    debug_stream() << "  - Bridge: " << bridge << '\n';
}

void GfaGapfillDebugger::node_walk(
    const std::string& left,
    const std::string& right,
    const std::string& bridge,
    uint64_t walk_length,
    uint64_t left_cut,
    uint64_t right_cut,
    const std::vector<std::string>& vertices
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Node walk: " << left << " -> " << right << '\n';
    debug_stream() << "  - Bridge: " << bridge << '\n';
    debug_stream() << "  - Walk: bp=" << walk_length << " cuts=" << left_cut << '/' << right_cut
                   << " fill_bp=" << (right_cut - left_cut) << '\n';
    debug_stream() << "  - Vertices (" << vertices.size() << "):\n";
    for (const std::string& vertex : vertices) {
        debug_stream() << "    - " << vertex << '\n';
    }
}

void GfaGapfillDebugger::primary_candidate(
    uint32_t component,
    const std::string& sample,
    uint64_t component_bp,
    uint64_t hap1_ng50,
    uint64_t hap2_ng50
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Primary candidate: component=" << component
                   << " sample=" << sample
                   << " component_bp=" << component_bp
                   << " hap1_NG50=" << hap1_ng50
                   << " hap2_NG50=" << hap2_ng50
                   << " mean_NG50=" << (hap1_ng50 + hap2_ng50) / 2
                   << '\n';
}

void GfaGapfillDebugger::chain(
    const std::string& name,
    uint8_t hap,
    uint32_t component,
    size_t contigs,
    size_t gaps,
    uint64_t bp,
    const std::vector<std::string>& vertices
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Output contig: " << name << '\n';
    debug_stream() << "  - Component: " << component << " hap=" << static_cast<uint32_t>(hap) << '\n';
    debug_stream() << "  - Sources: contigs=" << contigs << " gaps=" << gaps << '\n';
    debug_stream() << "  - Length: " << bp << " bp\n";
    std::ostream& path = debug_stream() << "  - Path:";
    for (size_t i = 0; i < vertices.size(); ++i) path << (i ? ',' : ' ') << vertices[i];
    path << '\n';
}

void GfaGapfillDebugger::utg_vote(
    uint32_t component,
    const std::string& hap1,
    const std::string& sample,
    uint32_t utg,
    bool opposite
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "UTG vote: component=" << component << " hap1=" << hap1
                   << " voter=" << sample << ":utg" << utg << ' ' << (opposite ? "opposite" : "same") << '\n';
}

void GfaGapfillDebugger::phase_junction(
    uint32_t component,
    const std::string& hap1,
    const std::string& hap2,
    uint32_t same,
    uint32_t opposite,
    const char* decision,
    bool swapped
) {
    if (!DEBUG_ENABLED) return;
    debug_stream() << "Phase junction: component=" << component << " hap1=" << hap1 << " hap2=" << hap2
                   << " same=" << same << " opposite=" << opposite
                   << " decision=" << decision << " swapped=" << (swapped ? "yes" : "no") << '\n';
}
