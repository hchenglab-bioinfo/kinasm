#include <getopt.h>

#include <array>
#include <iostream>
#include <string>
#include <filesystem>
#include <memory>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "OptionParser.hpp"
#include "OptionParser_helper.hpp"
#include "options.hpp"
#include "gfa_parser.hpp"
#include "gfa_depth.hpp"
#include "gfa_seq.hpp"
#include "gfa_deoverlapper.hpp"
#include "gfa_collapser.hpp"
#include "gfa_ctg_collapser.hpp"
#include "gfa_bubble.hpp"
#include "gfa_gfa2fa.hpp"
#include "file2map.hpp"
#include "liftover.hpp"
#include "coordmap.hpp"
#include "MapqBoost.hpp"
#include "restriction_sites.hpp"
#include "gfa_split.hpp"
#include "gfa_augment.hpp"
#include "gfa_clean.hpp"
#include "gfa_gapfill.hpp"
#include "gfa_gapfill_mosaic.hpp"
#include "denovo.hpp"
#include "gfa_msreads.hpp"
#include "gfa_msfix.hpp"
#include "coasm.hpp"
#include "pipeline.hpp"
#include "aligner.hpp"
#include "resume.hpp"
#include "table_reader.hpp"
#include "input_check.hpp"
#include "CommandRunner.hpp"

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

constexpr std::string_view COLLAPSE_GFA = ".collapse.gfa.gz";

std::pair<AppConfig, resume::Stages> parse_step(int argc, char** argv, AppConfig (*parse)(int, char**))
{
    std::vector<char*> args(argv, argv + argc);
    AppConfig cfg = parse(argc, argv);
    resume::Stages stages(argc, args.data(), cfg.global.resume, cfg.global.table_args);
    return {std::move(cfg), std::move(stages)};
}

std::vector<std::string> add_graph_samples(std::vector<std::string> args, const std::vector<std::string>& gfas)
{
    for (const std::string& gfa : gfas) args.push_back("graph sample " + infer_graph_sample(gfa));
    return args;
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
    auto [cfg, stages] = parse_step(argc, argv, main_collapse);
    const bool ctg_mode = cfg.collapse.table.has_column("ctg1");
    if (cfg.collapse.table.family.has_roles() && cfg.collapse.repeat_mask_max_period == 0) log_stream() << "  - pat and mat roles in -i: --repeat_mask 0,0,0\n";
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
        cur_gfa_files = G.build_ctg_graph(options, stages);
    } else {
        for (const table_reader::Row& row : cfg.collapse.table.rows) {
            cur_gfa_files.push_back(row.utg);
            cur_gfa_names.push_back(row.sample);
        }
    }

    auto iter_value = [](const auto& xs, size_t iter) {
        return xs[std::min(iter, xs.size() - 1)];
    };

    for (size_t iter = 0; iter < cfg.collapse.iterations; ++iter) {
        const std::string iter_prefix = cfg.collapse.prefix + ".iter" + std::to_string(iter + 1);
        const std::string iter_gfa = iter_prefix + ".collapse.gfa.gz";
        std::vector<std::string> inputs = cur_gfa_files;
        if (ctg_mode || iter > 0) inputs.push_back(resume::Stages::find_record(cur_gfa_files.front().substr(0, cur_gfa_files.front().size() - COLLAPSE_GFA.size())));
        stage_stream() << "Running collapse iteration " << (iter + 1) << "/" << cfg.collapse.iterations << " ...\n";
        const resume::Stage stage = stages.check(iter_prefix, inputs, stages.args());
        if (stage.reused) {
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

        const std::vector<std::string> outputs{iter_prefix + ".collapse.map.gz", iter_gfa, iter_prefix + ".collapse.noseq.gfa.gz", iter_prefix + ".bubbles.noseq.gfa.gz"};
        stages.start(stage, outputs);
        G.collapse_homologous_seq(bubbles, homologous_paths, iter_prefix);
        if (!G.paths().empty()) G.rebuild_component_paths();

        if (ctg_mode && is_last_iter) {
            if (cfg.collapse.repeat_mask_max_period > 0) G.normalize_repeat_paths(cfg.collapse, build_bubble_options(cfg));
            if (!cfg.collapse.keep_ends) G.trim_unshared_ends();
        }

        const bool write_paths = !G.paths().empty();
        G.save_to_disk(outputs[1], /*write_paths=*/write_paths, /*write_align=*/false, /*write_seq=*/true, command_line);
        G.save_to_disk(outputs[2], /*write_paths=*/write_paths, /*write_align=*/false, /*write_seq=*/false, command_line);
        finder.save_bubble_as_gfa(outputs[3], cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/false, command_line);
        stages.finish(stage, outputs);

        cur_gfa_files.assign(1, iter_gfa);

        cur_gfa_names.assign(1, "");
    }
}

void run_msreads(int argc, char** argv, const std::string& command_line)
{
    auto [cfg, stages] = parse_step(argc, argv, main_msreads);
    MsReadsOpts params = cfg.msreads;
    params.threads = static_cast<uint32_t>(cfg.global.threads);

    const std::string key = params.prefix + ".msreads";
    std::vector<std::string> inputs{params.gfa_file};
    for (const table_reader::Row& row : params.table.rows) inputs.push_back(row.utg);
    for (const std::string& file : inputs) input_check::check_input_file(file);
    std::vector<std::string> args = add_graph_samples(stages.args(), inputs);
    for (const std::string& map : params.map_files) {
        input_check::check_input_file(map);
        args.push_back((MsReadsOpts::is_reads_map(map) ? "reads map " : "coordinate map ") + resume::Stages::make_canonical(map));
    }
    inputs.insert(inputs.end(), params.map_files.begin(), params.map_files.end());
    const resume::Stage stage = stages.check(key, inputs, args);
    if (stage.reused) return;

    const std::vector<std::string> outputs{key + ".regions.tsv", key + ".samples.tsv", key + ".unitigs.tsv", key + ".reads.tsv"};
    stages.start(stage, outputs);
    GfaMsReads G(params);
    G.set_threads(cfg.global.threads);
    G.load_from_GFA({params.gfa_file});
    G.build_component_index(false);
    G.build_topo_index(false);
    G.run();
    stages.finish(stage, outputs);
}

void run_coasm(int argc, char** argv)
{
    auto [cfg, stages] = parse_step(argc, argv, main_coasm);
    cfg.coasm.threads = cfg.global.threads;
    input_check::check_input_file(cfg.coasm.msreads + ".msreads.reads.tsv");
    input_check::check_input_file(cfg.coasm.msreads + ".msreads.samples.tsv");
    Coasm(cfg.coasm, stages).run();
}

void run_msfix(int argc, char** argv, const std::string& command_line)
{
    auto [cfg, stages] = parse_step(argc, argv, main_msfix);
    MsFixOpts params = cfg.msfix;

    const std::string key = params.prefix + ".msfix";
    std::vector<std::string> inputs{params.gfa_file, params.regions_file, params.asm_file};
    for (const std::string& file : inputs) input_check::check_input_file(file);
    table_reader::read_table(params.asm_file, {"region", "ctg1", "ctg2"}, [&](const auto& field) {
        for (const std::string& file : {field("ctg1"), field("ctg2")}) {
            if (file == ".") exit_error(params.asm_file + ": region " + field("region") + " needs ctg1 and ctg2", Exit::input);
            input_check::check_input_file(file);
            inputs.push_back(file);
        }
    });
    const std::vector<std::string> args = add_graph_samples(stages.args(), {params.gfa_file});
    const resume::Stage stage = stages.check(key, inputs, args);
    if (stage.reused) return;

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
    const std::vector<std::string> outputs{key + ".gfa.gz", key + ".noseq.gfa.gz", key + ".tsv", key + ".collapse.map.gz", key + ".paf.gz", key + ".all.paf.gz"};
    stages.start(stage, outputs);
    G.run(command_line);
    stages.finish(stage, outputs);
}

void run_gapfill(int argc, char** argv, const std::string& command_line)
{
    auto [cfg, stages] = parse_step(argc, argv, main_gapfill);
    input_check::check_input_file(cfg.gapfill.gfa_file);
    GapfillOpts params = cfg.gapfill;
    params.alignment_options = build_graph_alignment_options(cfg);
    params.threads = static_cast<uint32_t>(cfg.global.threads);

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
    auto fill_and_save = [&cfg, &command_line, &find_gapfill_bubbles](GfaGapfill& G) {
        G.prepare_haplotypes();
        auto finder = find_gapfill_bubbles(G);
        const size_t filled = G.gapfill(finder->get_bubbles());
        for (const GfaGapfill::VcfOutput& output : G.save_samples(command_line)) {
            const std::vector<GfaBubble::MosaicSite> sites = finder->save_bubble_as_vcf(output.vcf, output.reference_paths, output.child_parents);
            if (output.mosaic.empty()) continue;
            GfaGapfillMosaic(
                G, finder->get_bubbles(), output.reference_paths, sites, cfg.gapfill.mosaic_flank
            ).save(output.mosaic, command_line);
        }
        G.print_summary(filled);
    };

    // ------ Fill, after the misassembled ends are cut off and placed elsewhere ------
    const std::string& prefix = cfg.gapfill.prefix;
    const std::string fill_key = prefix + ".gapfill", relocate_key = fill_key + ".relocate", recollapse = fill_key + ".recollapse", recollapse_gfa = recollapse + ".gfa.gz", relocated_tsv = fill_key + ".relocated.tsv";
    std::error_code error;
    if (std::filesystem::equivalent(recollapse_gfa, cfg.gapfill.gfa_file, error)) exit_error("Refusing to overwrite the input GFA with the intermediate file '" + recollapse_gfa + "'", Exit::usage);
    const std::vector<std::string> relocate_inputs{cfg.gapfill.gfa_file};
    const std::vector<std::string> args = add_graph_samples(stages.args(), relocate_inputs);
    std::vector<std::string> fill_inputs{cfg.gapfill.gfa_file};
    if (!params.haploid_ref.empty()) fill_inputs.push_back(params.haploid_ref);
    const resume::Stage fill = stages.check(fill_key, fill_inputs, args);
    if (!fill.reused) {
        params.html_file = fill_key + ".html";
        std::vector<std::string> outputs = GfaGapfill::list_outputs(params);
        const std::vector<std::string> recollapse_outputs{recollapse + ".collapse.map.gz", recollapse + ".paf.gz", recollapse + ".all.paf.gz"};
        stages.start(fill, outputs);
        std::vector<GfaGapfill::MisassemblyContig> misassemblies;
        std::unordered_set<std::string> relocated;
        bool complete = false;
        const resume::Stage relocate = stages.check(relocate_key, relocate_inputs, args);
        if (relocate.reused) {
            GfaGapfill::load_misassemblies(relocated_tsv, misassemblies, relocated);
        } else {
            const std::string ms_gfa = relocate_key + ".tmp/ms.gfa.gz";
            std::vector<std::string> relocate_outputs{recollapse_gfa, relocated_tsv};
            relocate_outputs.insert(relocate_outputs.end(), recollapse_outputs.begin(), recollapse_outputs.end());
            {
                GfaGapfill preliminary(params);
                preliminary.set_threads(cfg.global.threads);
                preliminary.load_from_GFA({cfg.gapfill.gfa_file});
                preliminary.build_component_index(false);
                preliminary.build_topo_index(false);
                misassemblies = preliminary.prepare_misassemblies();
                if (misassemblies.empty()) {
                    fill_and_save(preliminary);
                    complete = true;
                } else {
                    stages.start(relocate, relocate_outputs);
                    preliminary.save_to_disk(ms_gfa, true, false, true, command_line);
                }
            }
            if (!complete) {
                CollapseOpts collapse_params = build_collapse_options(
                    cfg,
                    cfg.gapfill.min_cov,  // a contig end goes to the one other component that covers this much of it
                    cfg.collapse.min_eqs.front(),
                    cfg.gapfill.min_match,
                    cfg.gapfill.min_ali_ratio
                );
                collapse_params.mm2_preset = cfg.gapfill.mm2_preset;
                collapse_params.min_mapq = cfg.gapfill.min_mapq;
                collapse_params.min_ali_len = 0;
                GfaCtgCollapser collapser(std::move(collapse_params));
                collapser.set_opts(build_graph_alignment_options(cfg));
                collapser.set_threads(cfg.global.threads);
                stage_stream() << "Reloading the graph with the misassembled ends cut off (temporary) ...\n";
                collapser.load_from_GFA({ms_gfa});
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
                relocated = collapser.place_contigs(source_components, GfaCtgCollapser::ContigTarget::away_from, recollapse);
                collapser.save_to_disk(recollapse_gfa, true, false, true, command_line);
                GfaGapfill::save_misassemblies(relocated_tsv, misassemblies, relocated);
                stages.finish(relocate, relocate_outputs);
            }
        }
        if (!complete) {
            GfaGapfill G(params);
            stage_stream() << "Loading the graph with the cut-off ends placed (temporary) ...\n";
            G.set_misassemblies(misassemblies, relocated);
            G.set_threads(cfg.global.threads);
            G.load_from_GFA({recollapse_gfa});
            G.build_component_index(false);
            G.build_topo_index(false);
            fill_and_save(G);
            outputs.insert(outputs.end(), recollapse_outputs.begin(), recollapse_outputs.end());
        }
        stages.finish(fill, outputs);
    }
    resume::Stages::remove_stage(relocate_key, resume::Stages::read_outputs(fill_key));
}

void run_denovo(int argc, char** argv, const std::string& command_line)
{
    auto [cfg, stages] = parse_step(argc, argv, main_denovo);
    DenovoOpts& opts = cfg.denovo;
    opts.threads = static_cast<uint32_t>(cfg.global.threads);
    DenovoFilter(opts, stages).run(command_line);
}

void run_file2map(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_file2map(argc, argv);
    input_check::check_output_file(cfg.file2map.output_file, cfg.file2map.input_files);
    cfg.file2map.threads = cfg.global.threads;
    mapconv::file_to_map_auto(cfg.file2map);
}

void run_mapq_boost(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_mapq_boost(argc, argv);
    std::vector<std::string> mapq_inputs(cfg.mapq_boost.mapFiles);
    mapq_inputs.insert(mapq_inputs.end(), {cfg.mapq_boost.input_file, cfg.ressit.genome_file});
    input_check::check_output_file(cfg.mapq_boost.output_file, mapq_inputs);
    coordmap::CoordMap coormap_idx;
    coormap_idx.load(cfg.mapq_boost.mapFiles, cfg.global.threads);

    // Restriction-site index (optional)
    rsite::Index rsite_idx;
    if (!cfg.ressit.genome_file.empty() || cfg.ressit.enzymes.size() > 0) {
        cfg.ressit.threads = cfg.global.threads;
        rsite_idx.build(cfg.ressit);
    }

    cfg.mapq_boost.threads = cfg.global.threads;
    mapqboost::MapqBooster booster(coormap_idx, rsite_idx, cfg.mapq_boost);

    booster.run(cfg.mapq_boost.input_file, cfg.mapq_boost.output_file);
}

void run_liftover(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_liftover(argc, argv);
    cfg.liftover.threads = cfg.global.threads;
    if (cfg.liftover.check) return liftover::check_maps(cfg.liftover);
    std::vector<std::string> liftover_inputs(cfg.liftover.mapFiles);
    liftover_inputs.insert(liftover_inputs.end(), {cfg.liftover.pafFile, cfg.liftover.bedFile, cfg.liftover.referenceFile});
    input_check::check_output_file(cfg.liftover.outFile, liftover_inputs);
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
    std::vector<std::string> seq_inputs(cfg.seq.gfaFiles);
    seq_inputs.push_back(cfg.seq.pathFile);
    input_check::check_output_file(cfg.seq.outFile, seq_inputs);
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
    const std::string gfa = cfg.bubble.prefix + ".bubbles.gfa.gz", noseq_gfa = cfg.bubble.prefix + ".bubbles.noseq.gfa.gz";
    std::vector<std::string> vcfs;
    for (uint8_t hap = 1; !cfg.bubble.vcf_sample.empty() && hap <= 2; ++hap) vcfs.push_back(cfg.bubble.prefix + "." + cfg.bubble.vcf_sample + ".hap" + std::to_string(hap) + ".bubbles.vcf.gz");
    for (const std::string& output : {gfa, noseq_gfa}) input_check::check_output_file(output, cfg.bubble.gfaFiles);
    for (const std::string& output : vcfs) input_check::check_output_file(output, cfg.bubble.gfaFiles);
    GfaGraph G;
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.bubble.gfaFiles, cfg.bubble.gfaNames);
    G.build_component_index();
    G.build_topo_index();
    std::array<std::vector<GfaBubble::ReferencePath>, 2> reference_paths;
    if (!cfg.bubble.vcf_sample.empty()) {
        for (uint8_t hap = 1; hap <= 2; ++hap) reference_paths[hap - 1] = GfaBubble::collect_reference_paths(G, cfg.bubble.vcf_sample, hap);
        if (reference_paths[0].empty() && reference_paths[1].empty()) exit_error("--vcf_sample sample " + cfg.bubble.vcf_sample + " has no P lines in the graph: check the name, without .hap1 or .hap2", Exit::usage);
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

    finder.save_bubble_as_gfa(gfa, cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/true, command_line);
    finder.save_bubble_as_gfa(noseq_gfa, cfg.bubble.min_bubble_len, cfg.bubble.min_bubble_nodes, /*write_seq=*/false, command_line);
    for (size_t k = 0; k < vcfs.size(); ++k) finder.save_bubble_as_vcf(vcfs[k], reference_paths[k]);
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
    input_check::check_output_file(cfg.gfa2fa.outFile, cfg.gfa2fa.gfaFiles);
    Gfa2fa G(cfg.gfa2fa);
    G.set_threads(cfg.global.threads);
    G.load_from_GFA(cfg.gfa2fa.gfaFiles);
    G.dump_to_file(cfg.gfa2fa.outFile);
}

void run_depth(int argc, char** argv, const std::string& command_line)
{
    AppConfig cfg = main_depth(argc, argv);
    std::vector<std::string> depth_inputs(cfg.depth.gfaFiles);
    depth_inputs.insert(depth_inputs.end(), cfg.depth.reads.begin(), cfg.depth.reads.end());
    depth_inputs.push_back(cfg.depth.gafFile);
    input_check::check_output_file(cfg.depth.outFile, depth_inputs);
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
    std::vector<std::string> align_inputs(cfg.map.gfaFiles);
    align_inputs.insert(align_inputs.end(), cfg.map.reads.begin(), cfg.map.reads.end());
    input_check::check_output_file(cfg.map.outFile, align_inputs);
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
    input_check::check_output_file(cfg.ressit.out_bed, {cfg.ressit.genome_file});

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

}  // namespace

int run_command(
    const std::string& subcommand,
    int argc,
    char** argv,
    const std::string& command_line
) {
    opterr = 0;
    if (subcommand == "trio" || subcommand == "samples") {
        return run_pipeline(subcommand == "trio" ? PipelineMode::trio : PipelineMode::samples, argc, argv);
    }
    if (subcommand == "collapse") {
        run_collapse(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "msreads") {
        run_msreads(argc, argv, command_line);
        return 0;
    }
    if (subcommand == "coasm") {
        run_coasm(argc, argv);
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
    if (subcommand == "denovo") {
        run_denovo(argc, argv, command_line);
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

    error_stream() << "Unknown subcommand: " << subcommand << "\n";
    help(diagnostic_stream(), argv);
    return 1;
}
