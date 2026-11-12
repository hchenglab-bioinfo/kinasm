#include <array>
#include <iostream>
#include <string>
#include <iomanip>
#include <filesystem>
#include <memory>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "../include/OptionParser.hpp"
#include "../include/OptionParser_helper.hpp"
#include "../include/options.hpp"
#include "../include/gfa_parser.hpp"
#include "../include/gfa_depth.hpp"
#include "../include/gfa_seq.hpp"
#include "../include/gfa_deoverlapper.hpp"
#include "../include/gfa_collapser.hpp"
#include "../include/gfa_ctg_collapser.hpp"
#include "../include/gfa_bubble.hpp"
#include "../include/gfa_gfa2fa.hpp"
#include "../include/file2map.hpp"
#include "../include/liftover.hpp"
#include "../include/coordmap.hpp"
#include "../include/MapqBoost.hpp"
#include "../include/restriction_sites.hpp"
#include "../include/gfa_split.hpp"
#include "../include/gfa_augment.hpp"
#include "../include/gfa_clean.hpp"
#include "../include/gfa_gapfill.hpp"
#include "../include/gfa_gapfill_mosaic.hpp"
#include "../include/gfa_msreads.hpp"
#include "../include/gfa_msfix.hpp"
#include "../include/aligner.hpp"
#include "../include/sexchr_kmers.hpp"
#include "../include/CommandRunner.hpp"

using namespace wfa;

namespace {

// Complete options shared with the global thread setting.
BubbleOpts build_bubble_options(const AppConfig& cfg)
{
    BubbleOpts options = cfg.bubble;
    options.threads = static_cast<uint32_t>(cfg.global.threads);
    return options;
}

opt::AlignmentOptions build_read_alignment_options(const AppConfig& cfg)
{
    opt::InitParams params;
    params.k = cfg.global.kmerLen;
    params.w = cfg.global.minimizerW;
    params.sec_pri_ratio = cfg.map.sec_pri_ratio;
    params.sec_pri_num = cfg.map.sec_pri_num;
    params.out_paf = cfg.map.outPAF;
    params.threads = cfg.global.threads;
    return opt::init_opts(params);
}

opt::AlignmentOptions build_graph_alignment_options(const AppConfig& cfg)
{
    opt::AlignmentOptions options;
    options.chain = cfg.map.chainOpts;
    options.anchor = cfg.map.anchorOpts;
    options.extend = cfg.map.extendOpts;
    options.align = cfg.map.alignOpts;
    options.use_wfa = cfg.map.use_wfa;
    return options;
}

// Select the values used by one collapse round.
CollapseOpts build_collapse_options(
    const AppConfig& cfg,
    double min_cov,
    int min_eq,
    double min_match,
    double min_ali_ratio
) {
    CollapseOpts options = cfg.collapse;
    options.min_eq = min_eq;
    options.min_match = min_match;
    options.min_ali_ratio = min_ali_ratio;
    options.min_cov = min_cov;
    options.homo_k = cfg.bubble.homo_k;
    options.homo_w = cfg.bubble.homo_w;
    return options;
}

void run_collapse(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_collapse(argc, argv);
    const bool ctg_mode = cfg.collapse.input.ctg_mode();
    std::vector<std::string> cur_gfa_files;
    std::vector<std::string> cur_gfa_names;

    if (ctg_mode) {
        CollapseOpts options = build_collapse_options(
            cfg,
            cfg.collapse.min_covs.front(),
            cfg.collapse.min_eqs.front(),
            cfg.collapse.min_matches.front(),
            cfg.collapse.min_ali_ratios.front()
        );
        options.command_line = command_line;
        GfaCtgCollapser G(options);
        G.disable_repeat_mask();
        G.set_opts(build_graph_alignment_options(cfg));
        G.set_threads(cfg.global.threads);
        cur_gfa_files = G.build_ctg_graph(options);
    } else {
        cur_gfa_files = std::move(cfg.collapse.input.utgFiles);
        cur_gfa_names = std::move(cfg.collapse.input.sampleNames);
    }

    auto iter_value = [](const auto& xs, size_t iter) {
        return xs[std::min(iter, xs.size() - 1)];
    };

    for (size_t iter = 0; iter < cfg.collapse.iterations; ++iter) {
        const std::string iter_prefix = cfg.collapse.prefix + ".iter" + std::to_string(iter + 1);
        const std::string iter_gfa = iter_prefix + ".collapse.gfa.gz";
        stage_stream() << "Running collapse iteration " << (iter + 1) << "/" << cfg.collapse.iterations << " ...\n";
        if (cfg.collapse.resume && GfaCtgCollapser::step_done(iter_prefix, cur_gfa_files.front())) {
            log_stream() << "  - Reused from an earlier run (--resume): " << iter_gfa << "\n";
            cur_gfa_files.assign(1, iter_gfa);
            cur_gfa_names.assign(1, "");
            continue;
        }

        const int min_eq = iter_value(cfg.collapse.min_eqs, iter);
        const double min_cov = iter_value(cfg.collapse.min_covs, iter);
        const double min_match = iter_value(cfg.collapse.min_matches, iter);
        const double min_ali_ratio = iter_value(cfg.collapse.min_ali_ratios, iter);
        const double same_sim = iter_value(cfg.collapse.same_sims, iter);
        const uint32_t same_len = iter_value(cfg.collapse.same_lens, iter);
        const uint32_t diff_src_len = iter_value(cfg.collapse.diff_src_lens, iter);
        const double diff_sim = iter_value(cfg.collapse.diff_sims, iter);
        const uint32_t diff_len = iter_value(cfg.collapse.diff_lens, iter);

        log_stream() << "  - Alignment: --min_eq " << format_size_arg_(min_eq) << ", --min_cov " << format_double_(min_cov)
                     << ", --min_match " << format_double_(min_match) << ", --min_ali_ratio " << format_double_(min_ali_ratio) << "\n";
        log_stream() << "  - Homologous paths: --same_sim " << format_double_(same_sim) << ", --same_len " << format_size_arg_(same_len)
                     << ", --diff_src_len " << format_size_arg_(diff_src_len) << ", --diff_sim " << format_double_(diff_sim)
                     << ", --diff_len " << format_size_arg_(diff_len) << "\n";

        CollapseOpts round_options = build_collapse_options(
            cfg, min_cov, min_eq, min_match, min_ali_ratio
        );
        GfaCtgCollapser G(std::move(round_options));
        if (ctg_mode) G.disable_repeat_mask();

        G.set_opts(build_graph_alignment_options(cfg));
        G.set_threads(cfg.global.threads);
        G.load_from_GFA(cur_gfa_files, cur_gfa_names);
        G.build_component_index();
        G.build_topo_index();
        if (!ctg_mode && iter == 0 && cfg.bubble.check_complex) {
            G.detect_complex_regions(
                cfg.bubble.cx_branch_deg,
                cfg.bubble.cx_hub_deg,
                cfg.bubble.cx_min_nodes,
                cfg.bubble.cx_min_branches,
                /*skip_complement=*/false
            );
        }

        BubbleOpts finder_params = build_bubble_options(cfg);
        finder_params.keep_nested = true;
        finder_params.same_sim = same_sim;
        finder_params.same_len = same_len;
        finder_params.diff_src_len = diff_src_len;
        finder_params.diff_sim = diff_sim;
        finder_params.diff_len = diff_len;
        GfaBubble::GfaBubbleFinder finder(G, std::move(finder_params));

        finder.find_bubbles();
        const auto& bubbles = finder.get_bubbles();
        if (DEBUG_ENABLED) finder.print_bubbles();

        finder.find_homologous_paths();
        const auto& homologous_paths = finder.get_homologous_paths();
        if (DEBUG_ENABLED) finder.print_homologous_paths();

        // Mark complex
        if (!ctg_mode && cfg.bubble.check_complex) {
            G.mark_nodes_complex(finder.collect_orientation_conflict_nodes());
        }

        // Repeat normalization
        const bool is_last_iter = (iter + 1 == cfg.collapse.iterations);
        if (!ctg_mode && is_last_iter && cfg.collapse.repeat_norm_len > 0) {
            G.normalize_homopolymer_bubbles(
                bubbles,
                cfg.collapse.repeat_norm_len
            );

            G.disable_repeat_mask();
        }

        const std::string tmp_prefix = GfaCtgCollapser::start_step(iter_prefix);
        G.collapse_homologous_seq(bubbles, homologous_paths, tmp_prefix);
        if (!G.paths().empty()) G.rebuild_component_paths();

        if (ctg_mode && is_last_iter) {
            BubbleOpts repeat_bubble_options = build_bubble_options(cfg);
            repeat_bubble_options.keep_nested = false;
            G.normalize_repeat_paths(cfg.collapse, std::move(repeat_bubble_options));
            if (!cfg.collapse.keep_ends) G.trim_unshared_ends();
        }

        const bool write_paths = !G.paths().empty();
        G.save_to_disk(tmp_prefix + ".collapse.gfa.gz", /*write_paths=*/write_paths, /*write_align=*/false, /*write_seq=*/true, command_line);
        G.save_to_disk(tmp_prefix + ".collapse.noseq.gfa.gz", /*write_paths=*/write_paths, /*write_align=*/false, /*write_seq=*/false, command_line);
        finder.save_bubble_as_gfa(tmp_prefix + ".bubbles.noseq.gfa.gz", cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/false, command_line);
        GfaCtgCollapser::finish_step(iter_prefix);

        cur_gfa_files.assign(1, iter_gfa);

        cur_gfa_names.assign(1, "");
    }
}

void run_msreads(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_msreads(argc, argv);
    MsReadsOpts params = cfg.msreads;
    params.threads = static_cast<uint32_t>(cfg.global.threads);

    GfaMsReads G(params);
    G.set_threads(cfg.global.threads);
    G.load_from_GFA({params.gfa_file});
    G.build_component_index(false);
    G.build_topo_index(false);
    G.run();
}

void run_msfix(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_msfix(argc, argv);
    MsFixOpts params = cfg.msfix;

    // One collapse round with the settings of the later collapse iterations
    CollapseOpts collapse = build_collapse_options(
        cfg,
        cfg.collapse.min_covs.back(),
        cfg.collapse.min_eqs.back(),
        cfg.collapse.min_matches.back(),
        cfg.collapse.min_ali_ratios.back()
    );
    GfaMsFix G(std::move(collapse), std::move(params));
    G.disable_repeat_mask();
    G.set_opts(build_graph_alignment_options(cfg));
    G.set_threads(cfg.global.threads);
    G.load_from_GFA({cfg.msfix.gfa_file});
    G.build_component_index(false);
    G.build_topo_index(false);
    G.run(command_line);
}

void run_gapfill(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_gapfill(argc, argv);
    GapfillOpts params = cfg.gapfill;
    params.alignment_options = build_graph_alignment_options(cfg);
    params.threads = static_cast<uint32_t>(cfg.global.threads);
    params.html_file = cfg.gapfill.prefix + ".gapfill.html";

    auto find_gapfill_bubbles = [&cfg](const GfaGraph& graph) {
        BubbleOpts params = build_bubble_options(cfg);
        params.max_depth = cfg.gapfill.max_depth;
        params.max_paths = cfg.gapfill.max_paths;
        params.max_states = cfg.gapfill.max_states;
        params.path_sim = cfg.gapfill.path_sim;
        params.stall_rounds = cfg.gapfill.stall_rounds;
        params.mosaic_freq = cfg.gapfill.mosaic_freq;
        params.repeat_mask_min_len = cfg.gapfill.repeat_mask_min_len;
        params.repeat_mask_max_period = cfg.gapfill.repeat_mask_max_period;
        params.repeat_mask_max_mismatch = cfg.gapfill.repeat_mask_max_mismatch;
        params.keep_nested = true;

        const bool debug = DEBUG_ENABLED;
        DEBUG_ENABLED = false;
        auto finder = std::make_unique<GfaBubble::GfaBubbleFinder>(graph, std::move(params));
        finder->find_bubbles();
        DEBUG_ENABLED = debug;
        return finder;
    };
    auto save_vcf_outputs = [&cfg, &command_line](
        const GfaGraph& graph,
        const GfaBubble::GfaBubbleFinder& finder,
        const std::vector<GfaGapfill::VcfOutput>& outputs
    ) {
        for (const GfaGapfill::VcfOutput& output : outputs) {
            const std::vector<GfaBubble::MosaicSite> sites = finder.save_bubble_as_vcf(output.prefix, output.reference_paths, output.child_parents);
            if (cfg.gapfill.mosaic_freq == 0) continue;
            GfaGapfillMosaic(
                graph, finder.get_bubbles(), output.reference_paths, sites, cfg.gapfill.mosaic_flank
            ).save(output.prefix, command_line);
        }
    };
    std::vector<std::string> intermediate_gfas;
    auto protect_gapfill_input = [&cfg](const std::string& file) {
        std::error_code error;
        if (!std::filesystem::equivalent(file, cfg.gapfill.gfa_file, error)) return;
        error_stream() << "Refusing to overwrite the input GFA with the intermediate file '" << file << "'\n";
        std::exit(1);
    };
    auto cleanup_gapfill_intermediates = [&intermediate_gfas]() {
        for (const std::string& file : intermediate_gfas) {
            std::error_code error;
            std::filesystem::remove(file, error);
            if (error) warning_stream() << "  ! Cannot remove intermediate GFA " << file << ": " << error.message() << '\n';
        }
    };

    std::string input = cfg.gapfill.gfa_file;
    std::vector<GfaGapfill::MisassemblyContig> misassemblies;
    std::unordered_set<std::string> relocated;
    bool gapfill_complete = false;
    {
        GfaGapfill preliminary(params);
        preliminary.set_threads(cfg.global.threads);
        preliminary.load_from_GFA({input});
        preliminary.build_component_index(false);
        preliminary.build_topo_index(false);
        misassemblies = preliminary.prepare_misassemblies();

        if (misassemblies.empty()) {
            auto finder = find_gapfill_bubbles(preliminary);
            const size_t filled = preliminary.gapfill(finder->get_bubbles());
            const std::vector<GfaGapfill::VcfOutput> vcf_outputs = preliminary.save_samples(
                cfg.gapfill.prefix, command_line
            );
            save_vcf_outputs(preliminary, *finder, vcf_outputs);
            preliminary.print_summary(filled);
            gapfill_complete = true;
        } else {
            const std::string ms_file = cfg.gapfill.prefix + ".gapfill.ms.gfa.gz";
            protect_gapfill_input(ms_file);
            preliminary.save_to_disk(ms_file, true, false, true, command_line);
            intermediate_gfas.push_back(ms_file);
        }
    }

    if (!misassemblies.empty()) {
        CollapseOpts collapse_params = build_collapse_options(
            cfg,
            cfg.gapfill.min_cov,  // a contig end goes to the one other component that covers this much of it
            cfg.collapse.min_eqs.front(),
            cfg.gapfill.min_match,
            cfg.gapfill.min_ali_ratio
        );
        collapse_params.min_mapq = cfg.gapfill.min_mapq;
        collapse_params.min_ali_len = 0;
        GfaCtgCollapser collapser(std::move(collapse_params));
        collapser.set_opts(build_graph_alignment_options(cfg));
        collapser.set_threads(cfg.global.threads);
        stage_stream() << "Reloading the graph with the misassembled ends cut off (temporary) ...\n";
        collapser.load_from_GFA({cfg.gapfill.prefix + ".gapfill.ms.gfa.gz"});
        collapser.build_component_index(false);
        // The component each misassembled end leaves, by its source contig: the reload renumbers the components
        std::unordered_map<std::string, NodeId> first_node;  // P line -> its first node
        for (const GfaPath& path : collapser.paths()) {
            if (!path.vertices.empty()) first_node.emplace(path.name, path.vertices.front().node());
        }
        std::unordered_map<std::string, uint32_t> source_components;
        for (const GfaGapfill::MisassemblyContig& ms : misassemblies) {
            const auto node = first_node.find(ms.source);
            source_components.emplace(ms.name, node != first_node.end() ? collapser.node_components()[node->second] : UINT32_MAX);  // a whole contig leaves none
        }
        collapser.build_topo_index(false);
        collapser.rebuild_component_paths();
        const std::string collapse_prefix = cfg.gapfill.prefix + ".gapfill.recollapse";
        protect_gapfill_input(collapse_prefix + ".gfa.gz");
        relocated = collapser.place_contigs(source_components, GfaCtgCollapser::ContigTarget::away_from, collapse_prefix);
        input = collapse_prefix + ".gfa.gz";
        collapser.save_to_disk(input, true, false, true, command_line);
        intermediate_gfas.push_back(input);
    }

    if (!gapfill_complete) {
        GfaGapfill G(params);
        stage_stream() << "Loading the graph with the cut-off ends placed (temporary) ...\n";
        G.set_misassemblies(misassemblies, relocated);
        G.set_threads(cfg.global.threads);
        G.load_from_GFA({input});
        G.build_component_index(false);
        G.build_topo_index(false);
        auto finder = find_gapfill_bubbles(G);
        const size_t filled = G.gapfill(finder->get_bubbles());
        const std::vector<GfaGapfill::VcfOutput> vcf_outputs = G.save_samples(
            cfg.gapfill.prefix, command_line
        );
        save_vcf_outputs(G, *finder, vcf_outputs);
        G.print_summary(filled);
    }
    cleanup_gapfill_intermediates();
}

void run_file2map(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_file2map(argc, argv);
    cfg.file2map.threads = cfg.global.threads;
    mapconv::file_to_map_auto(cfg.file2map);
}

void run_mapq_boost(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_mapq_boost(argc, argv);
    coordmap::CoordMap coormap_idx;
    coormap_idx.load(cfg.mapq_boost.mapFiles, cfg.global.threads);

    // Restriction-site index (optional)
    rsite::Index rsite_idx;
    if (!cfg.ressit.genome_file.empty() || cfg.ressit.enzymes.size() > 0) {
        cfg.ressit.threads = cfg.global.threads;
        rsite_idx.build(cfg.ressit);
    }

    cfg.mapq_boost.threads = cfg.global.threads;
    cfg.mapq_boost.io_threads = cfg.global.IOthreads;
    mapqboost::MapqBooster booster(coormap_idx, rsite_idx, cfg.mapq_boost);

    booster.run(cfg.mapq_boost.input_file, cfg.mapq_boost.output_file);
}

void run_liftover(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_liftover(argc, argv);
    cfg.liftover.threads = cfg.global.threads;
    std::vector<std::string> blocks = liftover::liftover(cfg.liftover);
    liftover::save_liftover_results(cfg.liftover.outFile, blocks);
}

void run_clean(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_clean(argc, argv);
    GfaCleaner G(cfg.clean);
    G.set_threads(cfg.global.threads);
    G.load_from_GFA({cfg.clean.utg_file});
    G.clean(cfg.clean.ctg_files);
    G.save_read_placements(cfg.clean.prefix + ".clean.reads.tsv");
    G.save_to_disk(cfg.clean.prefix + ".clean.gfa.gz", /*write_paths=*/true, /*write_align=*/true, /*write_seq=*/true, command_line);
    G.save_to_disk(cfg.clean.prefix + ".clean.noseq.gfa.gz", /*write_paths=*/true, /*write_align=*/true, /*write_seq=*/false, command_line);
}

void run_stat(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_stat(argc, argv);
    GfaGraph G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.stat.gfaFiles);
}

void run_seq(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_seq(argc, argv);
    GfaSeq G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.seq.gfaFiles);
    std::vector<std::string> paths, seqs;
    G.extract_from_file(cfg.seq.pathFile, paths, seqs);
    G.save_to_file(cfg.seq.outFile, paths, seqs);
}

void run_bubble(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_bubble(argc, argv);
    GfaGraph G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.bubble.gfaFiles, cfg.bubble.gfaNames);
    G.build_component_index();
    G.build_topo_index();
    std::array<std::vector<GfaBubble::ReferencePath>, 2> reference_paths;
    if (!cfg.bubble.vcf_sample.empty()) {
        for (uint8_t hap = 1; hap <= 2; ++hap) reference_paths[hap - 1] = GfaBubble::collect_reference_paths(G, cfg.bubble.vcf_sample, hap);
        if (reference_paths[0].empty() && reference_paths[1].empty()) {
            error_stream() << "--vcf_sample sample " << cfg.bubble.vcf_sample << " has no P lines in the graph: check the name, without .hap1 or .hap2\n";
            std::exit(1);
        }
    }
    if (cfg.bubble.check_complex) {
        G.detect_complex_regions(
            cfg.bubble.cx_branch_deg, cfg.bubble.cx_hub_deg,
            cfg.bubble.cx_min_nodes, cfg.bubble.cx_min_branches, /*skip_complement=*/false
        );
    }

    GfaBubble::GfaBubbleFinder finder(G, build_bubble_options(cfg));

    finder.find_bubbles();
    finder.find_homologous_paths();

    if (DEBUG_ENABLED) finder.print_bubbles();
    if (DEBUG_ENABLED) finder.print_homologous_paths();

    finder.save_bubble_as_gfa(cfg.bubble.prefix + ".bubbles.gfa.gz", cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/true, command_line);
    finder.save_bubble_as_gfa(cfg.bubble.prefix + ".bubbles.noseq.gfa.gz", cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/false, command_line);
    if (!cfg.bubble.vcf_sample.empty()) {
        for (uint8_t hap = 1; hap <= 2; ++hap) {
            finder.save_bubble_as_vcf(cfg.bubble.prefix + "." + cfg.bubble.vcf_sample + ".hap" + std::to_string(hap), reference_paths[hap - 1]);
        }
    }
}

void run_augment(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_augment(argc, argv);
    GfaAugmenter G(cfg.collapse);
    G.set_opts(build_graph_alignment_options(cfg));
    G.set_threads(cfg.global.threads);
    G.load_from_GFA({cfg.augment.gfa_file});
    G.augment(cfg.augment.vcf_file, cfg.augment.prefix);
    G.save_to_disk(cfg.augment.prefix + ".augment.gfa.gz", /*write_paths=*/false, /*write_align=*/false, /*write_seq=*/true, command_line);
    G.save_to_disk(cfg.augment.prefix + ".augment.noseq.gfa.gz", /*write_paths=*/false, /*write_align=*/false, /*write_seq=*/false, command_line);
}

void run_deoverlap(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_deoverlap(argc, argv);

    GfaDeoverlapper G(cfg.collapse);

    G.set_opts(build_graph_alignment_options(cfg));
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.collapse.gfaFiles, cfg.collapse.gfaNames);

    G.deoverlap(cfg.collapse.prefix);

    G.save_to_disk(cfg.collapse.prefix + ".deoverlap.gfa.gz", /*write_paths=*/false, /*write_align=*/false, /*write_seq=*/true, command_line);
    G.save_to_disk(cfg.collapse.prefix + ".deoverlap.noseq.gfa.gz", /*write_paths=*/false, /*write_align=*/false, /*write_seq=*/false, command_line);
}

void run_gfa2fa(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_gfa2fa(argc, argv);
    Gfa2fa G(cfg.gfa2fa);
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.gfa2fa.gfaFiles);
    G.dump_to_file(cfg.gfa2fa.outFile);
}

void run_depth(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_depth(argc, argv);
    opt::AlignmentOptions options = build_read_alignment_options(cfg);

    // Load graph
    DepthOpts params = cfg.depth;
    params.forbid_overlap = !cfg.depth.reads.empty() || !cfg.depth.gafFile.empty();
    GfaDepth G(std::move(params));
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.depth.gfaFiles);

    if (cfg.depth.reads.size() > 0) {
        auto name_seqs = mmidx::collect_node_sequences(G, cfg.global.kmerLen);
        mmidx::MinimizerIndex GIndex(name_seqs, options);
        GIndex.build_mm(true);
        GIndex.print_index_stats();
        GIndex.count_depth(cfg.depth.reads);
        G.count_from_kmer(GIndex, cfg.depth.outFile);
    } else if (cfg.depth.gafFile.size() > 0) {
        G.count_from_gaf(cfg.depth.gafFile, cfg.depth.outFile);
    } else {
        G.count_from_A(cfg.depth.outFile);
    }
}

void run_align(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_align(argc, argv);
    opt::AlignmentOptions options = build_read_alignment_options(cfg);

    // Preset
    if      (cfg.map.preset == "ont")      opt::Preset::map_ont(options.chain, options.anchor, options.extend, options.align);
    else if (cfg.map.preset == "hifi")     opt::Preset::map_hifi(options.chain, options.anchor, options.extend, options.align);
    else if (cfg.map.preset == "illumina") opt::Preset::map_illumina(options.chain, options.anchor, options.extend, options.align);
    else if (cfg.map.preset == "asm5")     opt::Preset::map_asm_5(options.chain, options.anchor, options.extend, options.align);
    else                                   opt::Preset::map_other(options.chain, options.anchor, options.extend, options.align);

    // Build index
    GfaGraph G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.map.gfaFiles);
    G.build_component_index();
    auto name_seqs = mmidx::collect_node_sequences(G);
    mmidx::MinimizerIndex GIndex(name_seqs, options);
    GIndex.build_mm();
    GIndex.print_index_stats();

    // Align
    aligner::Alignmenter A(GIndex, name_seqs, options);
    A.align(cfg.map.reads, cfg.map.outFile, command_line);
}

void run_ressit(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_res_cut(argc, argv);

    rsite::Index idx;
    cfg.ressit.threads = cfg.global.threads;
    idx.build(cfg.ressit);

    if (!cfg.ressit.out_bed.empty()) {
        idx.save_bed(cfg.ressit.out_bed);
    }
}

void run_split(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_split(argc, argv);

    GfaSplitter G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.split.gfaFiles, cfg.split.gfaNames);

    G.split_by_components(
        cfg.split.prefix,
        /*write_paths=*/true,
        /*write_align=*/true,
        /*skip_complement=*/true
    );
}

void run_sexkmers(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_sexkmers(argc, argv);
    cfg.sexkmers.threads = static_cast<uint32_t>(cfg.global.threads);
    write_sexchr_kmers(cfg.sexkmers, command_line);
}

}  // namespace

int run_command(
    const std::string& subcommand,
    int argc,
    char** argv,
    const std::string& command_line
) {
    if (subcommand == "collapse") {
        run_collapse(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "msreads") {
        run_msreads(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "msfix") {
        run_msfix(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "gapfill") {
        run_gapfill(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "file2map") {
        run_file2map(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "mapq_boost") {
        run_mapq_boost(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "liftover") {
        run_liftover(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "clean") {
        run_clean(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "stat") {
        run_stat(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "seq") {
        run_seq(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "bubble") {
        run_bubble(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "augment") {
        run_augment(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "deoverlap") {
        run_deoverlap(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "gfa2fa") {
        run_gfa2fa(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "depth") {
        run_depth(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "align") {
        run_align(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "ressit") {
        run_ressit(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "split") {
        run_split(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "sexkmers") {
        run_sexkmers(argc, argv, command_line);
        return 0;
    }

    error_stream() << "Unknown subcommand: " << subcommand << "\n";
    help(diagnostic_stream(), argv);
    return 1;
}
