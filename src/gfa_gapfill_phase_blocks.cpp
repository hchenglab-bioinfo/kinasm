#include "gfa_gapfill.hpp"
#include "gfa_gapfill_logger.hpp"

#include "ThreadPool.hpp"
#include "logger.hpp"
#include "progress_tracker.hpp"

#include <algorithm>
#include <numeric>
#include <span>
#include <tuple>
#include <unordered_map>

// A hap1 and a hap2 chain of the primary and their anchors: nodes the sample walks twice in the component, once on each chain, in one direction and order
struct GfaGapfill::PhasePair {
    std::array<const Chain*, 2> chains;
    std::vector<std::array<uint32_t, 2>> anchors;  // vertex index of each anchor on hap1 and hap2
    std::vector<std::array<uint64_t, 2>> ends;     // chain bp at the end of each anchor node on hap1 and hap2

    // The vertices of a haplotype's chain between anchors k and k + 1
    std::span<const Vertex> side(uint8_t hap, uint32_t k) const {
        const std::vector<Vertex>& walk = chains[hap]->vertices;
        return {walk.data() + anchors[k][hap] + 1, walk.data() + anchors[k + 1][hap]};
    }
};

// An anchor interval whose two sides spell different sequences
struct GfaGapfill::PhaseSite {
    uint32_t pair, anchor;      // the site lies between anchors anchor and anchor + 1 of pairs[pair]
    uint64_t begin[2], end[2];  // chain bp of each side's inside
    uint32_t run, own_block;    // run between obstacles, and own block (an index of own_block_starts)
    uint32_t phase_block{0};    // phase block, numbered within the component
    bool swapped{false};        // each output haplotype takes the other one's side
};

// The anchor pairs of a component and the sites between their anchors
struct GfaGapfill::PhaseSites {
    std::vector<PhasePair> pairs;
    std::vector<PhaseSite> sites;
    std::vector<uint32_t> own_block_starts;  // the first site of each own block, then sites.size()
};

// The rebuilt chains of a component and what the log reports of them
struct GfaGapfill::PhaseSwap {
    std::vector<std::pair<const Chain*, Chain>> chains;  // each chain of a pair with sites, rebuilt with its phase blocks
    std::vector<uint64_t> own_block_bp, phase_block_bp;  // spans of the own blocks and the phase blocks on hap1
    size_t stretches{0};
    uint64_t swapped_bp{0};  // hap1 bp swapped
};

// Join the primary's unitig phase blocks in each large component through the other samples' unitigs, swapping stretches between its hap1 and hap2 chains; not for --part_phase samples
void GfaGapfill::join_primary_phase_blocks_(
    std::map<uint32_t, ChainRefs>& components,
    std::unordered_map<const Chain*, uint64_t>& chain_lengths,
    std::deque<Chain>& rebuilt_chains
) const {
    // ------------------------------------------------ Large components: the chains to pair, all the primary's chains, the voters ------------------------------------------------
    std::vector<uint32_t> ids;
    std::vector<ChainRefs> large;
    std::unordered_map<uint32_t, size_t> index_of;  // component -> its index in ids
    for (const auto& [id, pair] : components) {
        ChainRefs chains;
        uint64_t bp[2]{0, 0};
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain* chain : pair[hap]) {
                bp[hap] += chain_lengths.at(chain);
                if (chain_lengths.at(chain) >= params_.min_contig) chains[hap].push_back(chain);
            }
        }
        if (std::max(bp[0], bp[1]) <= params_.dedup_len || chains[0].empty() || chains[1].empty() || part_phase_.count(chains[0].front()->sample)) continue;
        index_of.emplace(id, ids.size());
        ids.push_back(id);
        large.push_back(std::move(chains));
    }
    if (ids.empty()) return;
    log_stream() << "Joining the primary's phase blocks through other samples' unitigs (--utg_votes " << params_.utg_votes << ") ...\n";
    std::vector<std::vector<const Chain*>> all_chains(ids.size());  // every chain of the sample in the component, the short and unmapped ones too
    for (const auto& [sample, haps] : sample_chains_) {
        for (const std::vector<Chain>& hap_chains : haps) {
            for (const Chain& chain : hap_chains) {
                const auto found = index_of.find(chain.component);
                if (found != index_of.end() && sample == large[found->second][0].front()->sample) all_chains[found->second].push_back(&chain);
            }
        }
    }
    std::vector<std::vector<uint32_t>> voters(ids.size());
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const auto found = index_of.find(fragments_[i].component);
        if (found != index_of.end() && fragments_[i].sample != large[found->second][0].front()->sample) voters[found->second].push_back(i);
    }

    // ------------------------------------------------ Find sites, count votes, choose swap points and swap stretches, one component at a time ------------------------------------------------
    std::vector<PhaseSwap> swaps(ids.size());
    ProgressTracker progress(ids.size());
    ThreadPool pool(params_.threads);
    pool.parallel_for(ids.size(), [&](size_t i) {
        PhaseSites phase_sites = find_phase_sites_(large[i], all_chains[i]);
        const std::vector<std::array<uint32_t, 2>> votes = count_utg_votes_(voters[i], phase_sites);
        choose_swap_points_(votes, phase_sites);
        swaps[i] = swap_phase_stretches_(phase_sites);
        progress.hit();
    });
    progress.finish();

    // ------------------------------------------------ Put the rebuilt chains in place, phase blocks numbered along hap1 ------------------------------------------------
    std::vector<uint64_t> own_block_bp, phase_block_bp;
    size_t stretches = 0;
    uint64_t swapped_bp = 0;
    uint32_t phase_blocks = 0;
    for (size_t i = 0; i < ids.size(); ++i) {
        PhaseSwap& swap = swaps[i];
        std::unordered_map<const Chain*, Chain*> rebuilt_of;
        for (auto& [chain, rebuilt] : swap.chains) {
            Chain& placed = rebuilt_chains.emplace_back(std::move(rebuilt));
            chain_lengths.emplace(&placed, chain_length_(placed));
            rebuilt_of.emplace(chain, &placed);
        }
        std::unordered_map<uint32_t, uint32_t> phase_block_ids;  // phase block of the component -> its id
        for (uint8_t hap = 0; hap < 2; ++hap) {
            for (const Chain*& chain : components.at(ids[i])[hap]) {
                const auto found = rebuilt_of.find(chain);
                if (found == rebuilt_of.end()) continue;
                chain = found->second;
                for (Chain::PhaseBlock& block : found->second->phase_blocks) {
                    const auto [id, added] = phase_block_ids.emplace(block.id, phase_blocks + 1);
                    phase_blocks += added;
                    block.id = id->second;
                }
            }
        }
        own_block_bp.insert(own_block_bp.end(), swap.own_block_bp.begin(), swap.own_block_bp.end());
        phase_block_bp.insert(phase_block_bp.end(), swap.phase_block_bp.begin(), swap.phase_block_bp.end());
        stretches += swap.stretches;
        swapped_bp += swap.swapped_bp;
    }

    const auto n50 = [&](std::vector<uint64_t> spans) {
        const uint64_t total = std::accumulate(spans.begin(), spans.end(), uint64_t{0});
        return format_decimal(ng50_(std::move(spans), total) / 1e6, 2);
    };
    log_stream() << "  - Phase blocks: " << own_block_bp.size() << " -> " << phase_block_bp.size() << " (N50 " << n50(own_block_bp) << " -> " << n50(phase_block_bp) << " Mb)\n";
    log_stream() << "  - Stretches swapped between hap1 and hap2: " << stretches << " (" << format_decimal(swapped_bp / 1e6, 2) << " Mb)\n\n";
}

// The anchor pairs of a component's hap1 and hap2 chains, and the sites between their anchors, in runs between obstacles and in own blocks of the sample's unitigs
GfaGapfill::PhaseSites GfaGapfill::find_phase_sites_(
    const ChainRefs& chains,
    const std::vector<const Chain*>& all_chains
) const {
    PhaseSites phase_sites;
    auto& [pairs, sites, own_block_starts] = phase_sites;
    // ------------------------------------------------ Occurrences of each node on the sample's chains in the component ------------------------------------------------
    std::unordered_map<NodeId, uint32_t> occurrences;
    for (const Chain* chain : all_chains) {
        for (Vertex vertex : chain->vertices) ++occurrences[vertex.node()];
    }

    // ------------------------------------------------ Chain bp where each vertex and each part starts ------------------------------------------------
    std::array<std::vector<std::vector<uint64_t>>, 2> vertex_bp, part_bp;
    for (uint8_t hap = 0; hap < 2; ++hap) {
        for (const Chain* chain : chains[hap]) {
            std::vector<uint64_t>& vertices = vertex_bp[hap].emplace_back(1, 0);
            for (Vertex vertex : chain->vertices) vertices.push_back(vertices.back() + nodes_[vertex.node()].length);
            std::vector<uint64_t>& parts = part_bp[hap].emplace_back(1, 0);
            for (const Chain::Part& part : chain->parts) parts.push_back(parts.back() + part.end - part.begin);
        }
    }

    // The sample's unitig holding chain bp [begin, end) (empty: the bases on both sides); NO_UTG on a fill or over two parts
    const auto find_chain_utg = [&](uint8_t hap, uint32_t c, uint64_t begin, uint64_t end) {
        const Chain& chain = *chains[hap][c];
        const std::vector<uint64_t>& starts = part_bp[hap][c];
        const bool empty = begin == end;
        const size_t k = std::upper_bound(starts.begin(), starts.end(), begin - empty) - starts.begin() - 1;
        const Chain::Part& part = chain.parts[k];
        if (part.fragment == UINT32_MAX || end + empty > starts[k + 1]) return NO_UTG;
        return find_fragment_utg_(part.fragment, part.begin + begin - starts[k], part.begin + end - starts[k]);
    };

    // ------------------------------------------------ Pair each hap1 chain with the hap2 chains sharing anchors ------------------------------------------------
    std::unordered_map<NodeId, std::pair<uint32_t, uint32_t>> on_hap2;  // node the sample walks twice -> hap2 chain and vertex index
    for (uint32_t c = 0; c < chains[1].size(); ++c) {
        const std::vector<Vertex>& vertices = chains[1][c]->vertices;
        for (uint32_t i = 0; i < vertices.size(); ++i) {
            if (occurrences.at(vertices[i].node()) == 2) on_hap2.emplace(vertices[i].node(), std::make_pair(c, i));
        }
    }
    uint32_t run = 0;
    std::array<uint32_t, 2> last_utg{NO_UTG, NO_UTG};  // the sample's unitigs holding the sides of the last site
    for (uint32_t a = 0; a < chains[0].size(); ++a) {
        std::map<uint32_t, std::vector<std::pair<uint32_t, uint32_t>>> shared;  // hap2 chain -> vertex index of each node both walk the same way, on hap1 and hap2
        const std::vector<Vertex>& vertices = chains[0][a]->vertices;
        for (uint32_t i = 0; i < vertices.size(); ++i) {
            const auto found = on_hap2.find(vertices[i].node());
            if (found == on_hap2.end()) continue;
            const auto [b, j] = found->second;
            if (chains[1][b]->vertices[j] == vertices[i]) shared[b].emplace_back(i, j);
        }
        for (const auto& [b, indices] : shared) {
            const std::vector<std::pair<uint32_t, uint32_t>> anchors = find_rising_pairs(indices);
            if (anchors.size() < 2) continue;
            PhasePair& pair = pairs.emplace_back();
            pair.chains = {chains[0][a], chains[1][b]};
            for (const auto& [i, j] : anchors) {
                pair.anchors.push_back({i, j});
                pair.ends.push_back({vertex_bp[0][a][i + 1], vertex_bp[1][b][j + 1]});
            }

            // ------------------------------------------------ Sites between the anchors; obstacles end a run ------------------------------------------------
            const size_t pair_sites = sites.size();
            const std::array<uint32_t, 2> c{a, b};
            ++run;
            for (uint32_t k = 0; k + 1 < anchors.size(); ++k) {
                const std::array<std::span<const Vertex>, 2> sides{pair.side(0, k), pair.side(1, k)};
                uint64_t begin[2], end[2];
                for (uint8_t hap = 0; hap < 2; ++hap) {
                    begin[hap] = pair.ends[k][hap];
                    end[hap] = vertex_bp[hap][c[hap]][pair.anchors[k + 1][hap]];
                }
                if (std::equal(sides[0].begin(), sides[0].end(), sides[1].begin(), sides[1].end())) continue;
                bool obstacle = false;  // a node of either side the sample walks elsewhere, equally long sides with a missing sequence ("*"), or no unitig on either side
                for (const std::span<const Vertex>& side : sides) {
                    for (Vertex vertex : side) obstacle |= occurrences.at(vertex.node()) > 1;
                }
                if (!obstacle && end[0] - begin[0] == end[1] - begin[1]) {
                    std::array<std::string, 2> spelled;
                    for (uint8_t hap = 0; hap < 2; ++hap) spelled[hap] = get_path_sequence(std::vector<Vertex>(sides[hap].begin(), sides[hap].end()));
                    if (spelled[0] == spelled[1] && spelled[0] != "*") continue;
                    obstacle = spelled[0] == "*" || spelled[1] == "*";
                }
                std::array<uint32_t, 2> utg{NO_UTG, NO_UTG};
                if (!obstacle) {
                    for (uint8_t hap = 0; hap < 2; ++hap) utg[hap] = find_chain_utg(hap, c[hap], begin[hap], end[hap]);
                    obstacle = utg[0] == NO_UTG && utg[1] == NO_UTG;
                }
                if (obstacle) {
                    ++run;
                    continue;
                }
                const bool linked = !sites.empty() && sites.back().run == run &&
                    ((utg[0] != NO_UTG && utg[0] == last_utg[0]) || (utg[1] != NO_UTG && utg[1] == last_utg[1]));
                if (!linked) own_block_starts.push_back(static_cast<uint32_t>(sites.size()));
                sites.push_back({static_cast<uint32_t>(pairs.size() - 1), k, {begin[0], begin[1]}, {end[0], end[1]}, run, static_cast<uint32_t>(own_block_starts.size() - 1)});
                last_utg = utg;
            }
            if (sites.size() == pair_sites) pairs.pop_back();
        }
    }
    own_block_starts.push_back(static_cast<uint32_t>(sites.size()));
    return phase_sites;
}

// The same and opposite votes on each own-block junction: a unitig of another sample gives one where its contigs walk sites of two adjacent own blocks, by its majority side in each
std::vector<std::array<uint32_t, 2>> GfaGapfill::count_utg_votes_(
    const std::vector<uint32_t>& voters,
    const PhaseSites& phase_sites
) const {
    const auto& [pairs, sites, own_block_starts] = phase_sites;
    std::vector<std::array<uint32_t, 2>> votes(own_block_starts.size() - 1, {0, 0});

    // ------------------------------------------------ Anchors: node -> pair, anchor and vertex on hap1 ------------------------------------------------
    struct Anchor {
        uint32_t pair, anchor;
        Vertex vertex;
    };
    std::unordered_map<NodeId, Anchor> anchors;
    for (uint32_t p = 0; p < pairs.size(); ++p) {
        for (uint32_t k = 0; k < pairs[p].anchors.size(); ++k) {
            const Vertex vertex = pairs[p].chains[0]->vertices[pairs[p].anchors[k][0]];
            anchors.emplace(vertex.node(), Anchor{p, k, vertex});
        }
    }

    // The side (1 hap1, 2 hap2, 0 none) whose nodes, or else whose sequence, a voter's inside of a site spells; a missing sequence ("*") matches none
    std::vector<std::array<std::string, 2>> spelled(sites.size());  // each side's sequence, spelled once when needed
    const auto find_side = [&](size_t s, const std::vector<Vertex>& inside, uint64_t length) -> uint8_t {
        const PhaseSite& site = sites[s];
        const PhasePair& pair = pairs[site.pair];
        const std::array<std::span<const Vertex>, 2> sides{pair.side(0, site.anchor), pair.side(1, site.anchor)};
        for (uint8_t hap = 0; hap < 2; ++hap) {
            if (std::equal(sides[hap].begin(), sides[hap].end(), inside.begin(), inside.end())) return hap + 1;
        }
        std::string sequence;
        for (uint8_t hap = 0; hap < 2; ++hap) {
            if (length != site.end[hap] - site.begin[hap]) continue;
            if (sequence.empty()) sequence = get_path_sequence(inside);
            if (spelled[s][hap].empty()) spelled[s][hap] = get_path_sequence(std::vector<Vertex>(sides[hap].begin(), sides[hap].end()));
            if (sequence == spelled[s][hap] && sequence != "*") return hap + 1;
        }
        return 0;
    };

    // ------------------------------------------------ Labels: the side each voter spells between two anchors it walks in a row, in its unitig ------------------------------------------------
    struct Label {
        uint64_t utg;  // voter sample << 32 | unitig number
        uint32_t own_block;
        uint8_t side;
    };
    std::vector<Label> labels;
    std::unordered_map<std::string, uint32_t> sample_index;  // voter sample -> its number
    std::vector<const std::string*> samples;  // number -> voter sample
    for (uint32_t v : voters) {
        const Fragment& voter = fragments_[v];
        const auto [sample, added] = sample_index.emplace(voter.sample, static_cast<uint32_t>(samples.size()));
        if (added) samples.push_back(&voter.sample);
        const Anchor* previous = nullptr;
        uint32_t previous_index = 0;
        bool previous_forward = false;
        for (uint32_t i = 0; i < voter.vertices.size(); ++i) {
            const auto found = anchors.find(voter.vertices[i].node());
            if (found == anchors.end()) continue;
            const Anchor& anchor = found->second;
            const bool forward = voter.vertices[i] == anchor.vertex;
            if (previous && previous->pair == anchor.pair && previous_forward == forward && (forward ? anchor.anchor == previous->anchor + 1 : anchor.anchor + 1 == previous->anchor)) {
                const uint32_t k = forward ? previous->anchor : anchor.anchor;
                const auto site = std::lower_bound(sites.begin(), sites.end(), std::make_pair(anchor.pair, k), [](const PhaseSite& s, const std::pair<uint32_t, uint32_t>& key) {
                    return std::tie(s.pair, s.anchor) < std::tie(key.first, key.second);
                });
                const uint32_t utg = site != sites.end() && site->pair == anchor.pair && site->anchor == k ? find_fragment_utg_(v, voter.path_bp[previous_index + 1], voter.path_bp[i]) : NO_UTG;
                if (utg != NO_UTG) {
                    std::vector<Vertex> inside(voter.vertices.begin() + previous_index + 1, voter.vertices.begin() + i);
                    if (!forward) reverse_walk(inside);
                    const uint8_t side = find_side(site - sites.begin(), inside, voter.path_bp[i] - voter.path_bp[previous_index + 1]);
                    if (side) labels.push_back({uint64_t{sample->second} << 32 | utg, site->own_block, side});
                }
            }
            previous = &anchor;
            previous_index = i;
            previous_forward = forward;
        }
    }

    // ------------------------------------------------ Votes: each voter unitig's majority sides in two adjacent own blocks of a run ------------------------------------------------
    const auto run = [&](size_t own_block) { return sites[own_block_starts[own_block]].run; };
    std::sort(labels.begin(), labels.end(), [](const Label& a, const Label& b) { return std::tie(a.utg, a.own_block) < std::tie(b.utg, b.own_block); });
    uint64_t utg = UINT64_MAX;  // the last own block a voter unitig labels, and its side
    uint32_t own_block = 0;
    uint8_t side = 0;
    for (size_t i = 0, j; i < labels.size(); i = j) {
        uint32_t count[3]{0, 0, 0};
        for (j = i; j < labels.size() && labels[j].utg == labels[i].utg && labels[j].own_block == labels[i].own_block; ++j) ++count[labels[j].side];
        if (count[1] == count[2]) continue;
        const uint8_t majority = count[1] > count[2] ? 1 : 2;
        if (labels[i].utg == utg && labels[i].own_block == own_block + 1 && run(own_block) == run(own_block + 1)) {
            ++votes[own_block][majority != side];
            const PhaseSite& right = sites[own_block_starts[own_block + 1]];
            const Chain& hap1 = *pairs[right.pair].chains[0];
            if (DEBUG_ENABLED) GfaGapfillDebugger::utg_vote(hap1.component, format_chain_bp_(hap1, right.begin[0]), *samples[utg >> 32], static_cast<uint32_t>(utg), majority != side);
        }
        utg = labels[i].utg;
        own_block = labels[i].own_block;
        side = majority;
    }
    return votes;
}

// Decide each own-block junction of a run by its votes, swap the joined own blocks to change the fewest sites (the first and last of a run stay), and give each site its side and phase block
void GfaGapfill::choose_swap_points_(
    const std::vector<std::array<uint32_t, 2>>& votes,
    PhaseSites& phase_sites
) const {
    auto& [pairs, sites, own_block_starts] = phase_sites;
    // ------------------------------------------------ Decided junctions of the own blocks ------------------------------------------------
    const size_t own_block_count = own_block_starts.size() - 1;
    const auto run = [&](size_t own_block) { return sites[own_block_starts[own_block]].run; };
    std::vector<uint8_t> decision(own_block_count, 0);  // junction to the next own block: 0 undecided, 1 same, 2 opposite
    for (size_t j = 0; j + 1 < own_block_count; ++j) {
        if (run(j) != run(j + 1)) continue;
        if (votes[j][1] == 0 && votes[j][0] >= params_.utg_votes) decision[j] = 1;
        else if (votes[j][0] == 0 && votes[j][1] >= params_.utg_votes) decision[j] = 2;
    }

    // ------------------------------------------------ Swap the joined own blocks of each run ------------------------------------------------
    std::vector<uint8_t> relative(own_block_count, 0), swapped(own_block_count, 0);  // relative: to the first own block of its joined block
    for (size_t begin = 0, end; begin < own_block_count; begin = end) {
        for (end = begin + 1; end < own_block_count && run(end) == run(begin); ++end) {
            relative[end] = decision[end - 1] ? relative[end - 1] ^ (decision[end - 1] == 2) : 0;
        }
        for (size_t g = begin, h; g < end; g = h) {
            for (h = g + 1; h < end && decision[h - 1]; ++h) {}
            if (g == begin && h == end && relative[end - 1]) break;  // one joined block whose ends disagree: the run stays
            uint8_t swap = h == end ? relative[h - 1] : 0;  // the first joined block keeps its first own block, the last its last
            if (g > begin && h < end) {
                size_t changed[2]{0, 0};  // sites each swap changes
                for (size_t k = g; k < h; ++k) changed[relative[k] ^ 1] += own_block_starts[k + 1] - own_block_starts[k];
                swap = changed[1] < changed[0];
            }
            for (size_t k = g; k < h; ++k) swapped[k] = relative[k] ^ swap;
        }
    }

    // ------------------------------------------------ Phase blocks: own blocks joined where the swaps keep the decision ------------------------------------------------
    uint32_t phase_block = 0;
    for (size_t j = 0; j < own_block_count; ++j) {
        if (j > 0 && !(decision[j - 1] && (swapped[j - 1] == swapped[j]) == (decision[j - 1] == 1))) ++phase_block;
        for (uint32_t i = own_block_starts[j]; i < own_block_starts[j + 1]; ++i) {
            sites[i].swapped = swapped[j];
            sites[i].phase_block = phase_block;
        }
        if (!DEBUG_ENABLED || j == 0 || run(j - 1) != run(j) || votes[j - 1][0] + votes[j - 1][1] == 0) continue;
        const PhaseSite& left = sites[own_block_starts[j] - 1];
        const PhaseSite& right = sites[own_block_starts[j]];
        const PhasePair& pair = pairs[right.pair];
        GfaGapfillDebugger::phase_junction(
            pair.chains[0]->component,
            format_chain_bp_(*pair.chains[0], left.end[0]) + ',' + format_chain_bp_(*pair.chains[0], right.begin[0]),
            format_chain_bp_(*pair.chains[1], left.end[1]) + ',' + format_chain_bp_(*pair.chains[1], right.begin[1]),
            votes[j - 1][0], votes[j - 1][1], decision[j - 1] == 1 ? "same" : decision[j - 1] == 2 ? "opposite" : "none", swapped[j - 1] != swapped[j]
        );
    }
}

// The chains of a component's pairs rebuilt, each stretch of swapped own blocks taken from the other chain between the anchors around it, with the phase blocks of both
GfaGapfill::PhaseSwap GfaGapfill::swap_phase_stretches_(const PhaseSites& phase_sites) const {
    const auto& [pairs, sites, own_block_starts] = phase_sites;
    struct Piece {  // vertices [first, last) and chain bp [from, to) of chains[chain], from offset on a rebuilt chain
        uint32_t chain, first, last;
        uint64_t from, to, offset;
    };
    PhaseSwap swap;

    // ------------------------------------------------ Stretches of swapped own blocks ------------------------------------------------
    std::vector<const Chain*> chains;  // the chains of the pairs
    std::unordered_map<const Chain*, uint32_t> chain_index;
    std::vector<std::vector<std::array<Piece, 2>>> stretches;  // of each chain: its piece a stretch replaces, and the other chain's piece put there
    for (const PhasePair& pair : pairs) {
        for (const Chain* chain : pair.chains) {
            if (!chain_index.emplace(chain, static_cast<uint32_t>(chains.size())).second) continue;
            chains.push_back(chain);
            stretches.emplace_back();
        }
    }
    uint32_t start = 0;
    for (size_t i = 1; i < sites.size(); ++i) {
        if (sites[i].swapped == sites[i - 1].swapped) continue;
        const uint32_t anchor = sites[i - 1].anchor + 1;
        if (sites[i].swapped) {
            start = anchor;
            continue;
        }
        const PhasePair& pair = pairs[sites[i].pair];
        const std::array<uint32_t, 2> c{chain_index.at(pair.chains[0]), chain_index.at(pair.chains[1])};
        const auto piece = [&](uint8_t hap) { return Piece{c[hap], pair.anchors[start][hap] + 1, pair.anchors[anchor][hap] + 1, pair.ends[start][hap], pair.ends[anchor][hap], 0}; };
        stretches[c[0]].push_back({piece(0), piece(1)});
        stretches[c[1]].push_back({piece(1), piece(0)});
        ++swap.stretches;
        swap.swapped_bp += pair.ends[anchor][0] - pair.ends[start][0];
    }

    // ------------------------------------------------ Chain bp where each part starts, with its contig; then the chain end ------------------------------------------------
    struct PartStart {
        uint64_t bp, slot;  // where the part starts, and where its contig does
        uint32_t contig;    // its contig in source_fragments: the fills before it
    };
    std::vector<std::vector<PartStart>> part_starts(chains.size());
    for (uint32_t c = 0; c < chains.size(); ++c) {
        PartStart at{0, 0, 0};
        for (const Chain::Part& part : chains[c]->parts) {
            part_starts[c].push_back(at);
            at.bp += part.end - part.begin;
            if (part.fragment != UINT32_MAX) continue;
            ++at.contig;
            at.slot = at.bp;
        }
        part_starts[c].push_back(at);
    }

    // Copy the vertices and parts of a piece, with the gaps of its fills and the contigs it holds of
    const auto append_piece = [&](Chain& rebuilt, const Piece& piece) {
        const Chain& chain = *chains[piece.chain];
        const std::vector<PartStart>& starts = part_starts[piece.chain];
        rebuilt.vertices.insert(rebuilt.vertices.end(), chain.vertices.begin() + piece.first, chain.vertices.begin() + piece.last);
        const auto holds = [&](uint64_t begin, uint64_t end) { return begin < end ? begin < piece.to && end > piece.from : begin >= piece.from && begin < piece.to; };
        size_t k = std::partition_point(starts.begin() + 1, starts.end(), [&](const PartStart& next) { return next.bp < piece.from; }) - starts.begin() - 1;  // the first part to end at or after from
        uint64_t begin = starts[k].bp, slot = starts[k].slot;  // slot: where the current contig of the chain starts
        size_t contig = starts[k].contig;
        const auto add_contig = [&](uint64_t end) {
            if (holds(slot, end) && (rebuilt.source_fragments.empty() || rebuilt.source_fragments.back() != chain.source_fragments[contig])) rebuilt.source_fragments.push_back(chain.source_fragments[contig]);
        };
        for (; k < chain.parts.size() && begin < piece.to; ++k) {
            const Chain::Part& part = chain.parts[k];
            const uint64_t end = begin + part.end - part.begin;
            if (part.fragment == UINT32_MAX) {  // a fill ends the contig before it
                add_contig(begin);
                ++contig;
                slot = end;
            }
            if (holds(begin, end)) {
                Chain::Part& copy = rebuilt.parts.emplace_back(part);
                copy.begin += std::max(begin, piece.from) - begin;
                copy.end -= end - std::min(end, piece.to);
                if (part.gap != UINT32_MAX) {
                    copy.gap = static_cast<uint32_t>(rebuilt.gaps.size());
                    rebuilt.gaps.push_back(chain.gaps[part.gap]);
                }
            }
            begin = end;
        }
        add_contig(begin);
    };

    // ------------------------------------------------ Rebuild each chain from its pieces ------------------------------------------------
    std::vector<std::vector<Piece>> pieces(chains.size());
    swap.chains.reserve(chains.size());
    for (uint32_t c = 0; c < chains.size(); ++c) {
        std::sort(stretches[c].begin(), stretches[c].end(), [](const std::array<Piece, 2>& a, const std::array<Piece, 2>& b) { return a[0].from < b[0].from; });
        uint32_t first = 0;
        uint64_t from = 0;
        for (const auto& [own, other] : stretches[c]) {
            pieces[c].push_back({c, first, own.first, from, own.from, 0});
            pieces[c].push_back(other);
            first = own.last;
            from = own.to;
        }
        pieces[c].push_back({c, first, static_cast<uint32_t>(chains[c]->vertices.size()), from, UINT64_MAX, 0});
        Chain& rebuilt = swap.chains.emplace_back(chains[c], Chain{chains[c]->sample, chains[c]->hap, chains[c]->component}).second;
        uint64_t offset = 0;
        for (Piece& piece : pieces[c]) {
            piece.offset = offset;
            offset += piece.to - piece.from;
            append_piece(rebuilt, piece);
        }
    }

    // ------------------------------------------------ Own blocks and phase blocks on the rebuilt chains ------------------------------------------------
    for (std::vector<Piece>& chain_pieces : pieces) {  // by source chain and bp: the pieces of one source chain do not overlap
        std::sort(chain_pieces.begin(), chain_pieces.end(), [](const Piece& a, const Piece& b) { return std::tie(a.chain, a.from) < std::tie(b.chain, b.from); });
    }
    const auto rebuilt_bp = [&](uint32_t c, uint32_t source, uint64_t bp) {  // chain bp of chains[source] on rebuilt chain c
        const Piece& piece = *std::prev(std::partition_point(pieces[c].begin(), pieces[c].end(), [&](const Piece& p) { return std::tie(p.chain, p.from) <= std::tie(source, bp); }));
        return piece.offset + bp - piece.from;
    };
    for (size_t b = 0; b + 1 < own_block_starts.size(); ++b) {  // an own block lies on one side of each chain
        const PhaseSite& first = sites[own_block_starts[b]];
        swap.own_block_bp.push_back(sites[own_block_starts[b + 1] - 1].end[first.swapped] - first.begin[first.swapped]);
    }
    for (size_t i = 0, j; i < sites.size(); i = j) {
        for (j = i + 1; j < sites.size() && sites[j].phase_block == sites[i].phase_block; ++j) {}
        const PhaseSite& first = sites[i];
        const PhaseSite& last = sites[j - 1];
        const PhasePair& pair = pairs[first.pair];
        for (uint8_t hap = 0; hap < 2; ++hap) {
            const uint32_t c = chain_index.at(pair.chains[hap]);
            const uint8_t first_side = hap ^ first.swapped, last_side = hap ^ last.swapped;
            const uint64_t begin = rebuilt_bp(c, chain_index.at(pair.chains[first_side]), first.begin[first_side]);
            const uint64_t end = rebuilt_bp(c, chain_index.at(pair.chains[last_side]), last.end[last_side]);
            swap.chains[c].second.phase_blocks.push_back({begin, end, first.phase_block});
            if (hap == 0) swap.phase_block_bp.push_back(end - begin);
        }
    }
    for (auto& [chain, rebuilt] : swap.chains) {
        std::sort(rebuilt.phase_blocks.begin(), rebuilt.phase_blocks.end(), [](const Chain::PhaseBlock& a, const Chain::PhaseBlock& b) { return a.begin < b.begin; });
    }
    return swap;
}

// The unitig of a contig's sample holding layout bp [begin, end) of it, or the bases on both sides of an empty stretch; NO_UTG when none does
uint32_t GfaGapfill::find_fragment_utg_(uint32_t fragment_id, uint64_t begin, uint64_t end) const {
    const Fragment& fragment = fragments_[fragment_id];
    const GfaPath& path = paths_[fragment.path_id];
    return find_utg_number(path, begin < end ? fragment.layout_to_contig_range(path, begin, end) : fragment.layout_to_contig_range(path, begin - 1, end + 1));
}

// A chain bp as contig:bp on its original contig, or as fill_walk:sample.hapN:bp on the filling walk inside a fill (for the debug lines)
std::string GfaGapfill::format_chain_bp_(const Chain& chain, uint64_t bp) const {
    size_t k = 0;
    for (; bp >= chain.parts[k].end - chain.parts[k].begin; ++k) bp -= chain.parts[k].end - chain.parts[k].begin;
    const Chain::Part& part = chain.parts[k];
    if (part.fragment == UINT32_MAX) {
        const Fragment& bridge = fragments_[chain.gaps[part.gap].bridge];
        return "fill_walk:" + bridge.sample + ".hap" + std::to_string(bridge.hap) + ':' + std::to_string(part.begin + bp);
    }
    const Fragment& fragment = fragments_[part.fragment];
    const GfaPath& path = paths_[fragment.path_id];
    return original_contig(path) + ':' + std::to_string(fragment.layout_to_contig_range(path, part.begin + bp, part.begin + bp).begin);
}
