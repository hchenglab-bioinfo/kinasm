#include "../include/OptionParser.hpp"
#include "../include/OptionParser_helper.hpp"
#include "../include/CollapseConfig.hpp"
#include "../include/ProgramMetadata.hpp"
#include "../include/logger.hpp"
#include "../include/get_time.hpp"

#include <getopt.h>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>

static void validate_and_print(int argc, char** argv, AppConfig& cfg) {
    using std::left;
    using std::setw;

    auto die    = [&](const std::string& msg){ error_stream() << msg << "\n"; std::exit(1); };
    auto ensure = [&](bool ok, const std::string& msg){ if (!ok) die(msg); };
    auto onoff  = [](bool b){ return b ? "ON" : "OFF"; };
    if (optind + 1 < argc) die(std::string("unexpected argument: ") + argv[optind + 1]);

    const int KEYW = 25;

    auto kv = [&](const std::string& key, const auto& val) {
        std::ostringstream oss;
        oss << left << setw(KEYW) << key << ": " << val;
        log_stream() << oss.str() << "\n";
    };

    if (cfg.global.debug) { cfg.global.threads = 1; set_debug(true); }
    ensure(cfg.global.threads >= 1, "threads must be >= 1");
    if (cfg.map.use_wfa) {
        ensure(cfg.global.kmerLen >= 1 && cfg.global.kmerLen <= 61, "k-mer length must be in [1,61] when using WFA");
    } else {
        ensure(cfg.global.kmerLen > 0 && cfg.global.kmerLen <= 28, "k-mer length must be in [1,28] when using minimap2");
    }
    ensure(cfg.global.minimizerW >= 1 && cfg.global.minimizerW < 256, "minimizer window must be in (0,256)");
    if (cfg.mode == ToolMode::collapse || cfg.mode == ToolMode::msfix || cfg.mode == ToolMode::gapfill || cfg.mode == ToolMode::deoverlap) {
        ensure(cfg.map.min_freq >= 0.0 && cfg.map.min_freq < 1.0, "--min_freq must be in [0,1)");
        ensure(cfg.map.max_occ >= 1, "--max_occ must be >= 1");
    }

    const char* mode =
        cfg.mode == ToolMode::collapse   ? "collapse" :
        cfg.mode == ToolMode::msreads    ? "msreads" :
        cfg.mode == ToolMode::msfix      ? "msfix" :
        cfg.mode == ToolMode::gapfill    ? "gapfill" :
        cfg.mode == ToolMode::file2map   ? "file2map" :
        cfg.mode == ToolMode::mapq_boost ? "mapq_boost" :
        cfg.mode == ToolMode::liftover   ? "liftover" :
        cfg.mode == ToolMode::clean      ? "clean" :
        cfg.mode == ToolMode::stat       ? "stat" :
        cfg.mode == ToolMode::seq        ? "seq" :
        cfg.mode == ToolMode::bubble     ? "bubble" :
        cfg.mode == ToolMode::augment    ? "augment" :
        cfg.mode == ToolMode::deoverlap  ? "deoverlap" :
        cfg.mode == ToolMode::gfa2fa     ? "gfa2fa" :
        cfg.mode == ToolMode::depth      ? "depth" :
        cfg.mode == ToolMode::align      ? "align" :
        cfg.mode == ToolMode::ressit     ? "ressit" :
        cfg.mode == ToolMode::split      ? "split" :
        cfg.mode == ToolMode::sexkmers   ? "sexkmers" :
        "unknown";

    switch (cfg.mode) {
        case ToolMode::collapse:
            ensure(
                !cfg.collapse.configFile.empty(),
                "-i/--input is required"
            );
            ensure(
                cfg.collapse.input.sampleNames.size() == cfg.collapse.input.utgFiles.size(),
                "invalid collapse input: sample and utg counts differ"
            );
            ensure(
                !cfg.collapse.input.ctg_mode() ||
                    (cfg.collapse.input.ctg1Files.size() == cfg.collapse.input.utgFiles.size() &&
                     cfg.collapse.input.ctg2Files.size() == cfg.collapse.input.utgFiles.size()),
                "invalid CTG input: utg, ctg1, and ctg2 counts differ"
            );
            ensure(
                cfg.collapse.input.vcfFiles.empty() || cfg.collapse.input.ctg_mode(),
                "VCF input is only supported in CTG mode"
            );
            ensure(
                cfg.collapse.input.vcfFiles.empty() || cfg.collapse.input.vcfFiles.size() == cfg.collapse.input.ctg1Files.size(),
                "invalid CTG input: VCF and sample counts differ"
            );
            ensure(
                cfg.collapse.ctg_anchor_cov >= 0.0 && cfg.collapse.ctg_anchor_cov <= 1.0,
                "--ctg_anchor_cov must be in [0,1]"
            );
            ensure(
                cfg.collapse.ctg_cov >= 0.0 && cfg.collapse.ctg_cov <= 1.0,
                "--ctg_cov must be in [0,1]"
            );
            ensure(
                cfg.collapse.ctg_end >= 0.0 && cfg.collapse.ctg_end <= 1.0,
                "--ctg_end must be in [0,1]"
            );
            ensure(
                !cfg.collapse.anchor_only || cfg.collapse.input.ctg_mode(),
                "--anchor_only is only supported in CTG mode"
            );
            ensure(
                !cfg.collapse.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.collapse.iterations >= 1 || cfg.collapse.input.ctg_mode(),
                "--iterations must be >= 1 (0 only in CTG mode)"
            );
            ensure(
                !cfg.collapse.min_covs.empty(),
                "--min_cov must contain at least one value"
            );
            for (double x : cfg.collapse.min_covs) {
                ensure(
                    x >= 0.0 && x <= 1.0,
                    "--min_cov values must be in [0,1]"
                );
            }
            ensure(
                !cfg.collapse.min_eqs.empty(),
                "--min_eq must contain at least one value"
            );
            for (int x : cfg.collapse.min_eqs) {
                ensure(
                    x > 0,
                    "--min_eq values must be positive"
                );
            }
            ensure(
                cfg.collapse.max_cut_rounds >= 1,
                "--max_cut_rounds must be >= 1"
            );
            ensure(
                cfg.collapse.repeat_norm_len >= 0,
                "--repeat_norm_len must be >= 0"
            );
            ensure(
                cfg.collapse.abnormal_cut_count >= 0,
                "--abnormal_cut COUNT should be >= 0"
            );
            ensure(
                cfg.collapse.abnormal_cut_len >= 0,
                "--abnormal_cut LEN should be >= 0"
            );
            ensure(
                cfg.collapse.min_trans_len >= 0,
                "--min_trans_len must be >= 0"
            );
            ensure(
                cfg.bubble.max_depth >= 1,
                "--max_depth must be >= 1"
            );
            ensure(
                cfg.bubble.max_states >= 1,
                "--max_states must be >= 1"
            );
            ensure(
                cfg.bubble.cx_branch_deg >= 3,
                "--cx_branch_deg must be >= 3"
            );
            ensure(
                cfg.bubble.cx_hub_deg >= cfg.bubble.cx_branch_deg,
                "--cx_hub_deg must be >= --cx_branch_deg"
            );
            ensure(
                cfg.bubble.cx_min_nodes >= 1,
                "--cx_min_nodes must be >= 1"
            );
            ensure(
                cfg.bubble.cx_min_branches >= 1,
                "--cx_min_branches must be >= 1"
            );
            ensure(
                cfg.bubble.path_sim >= 0.0 && cfg.bubble.path_sim <= 1.0,
                "--path_sim must be in [0,1]"
            );
            ensure(
                cfg.bubble.stall_rounds >= 0,
                "--stall_rounds must be >= 0"
            );
            ensure(
                !cfg.collapse.same_sims.empty(),
                "--same_sim must contain at least one value"
            );
            for (double x : cfg.collapse.same_sims) {
                ensure(
                    x >= 0.0 && x <= 1.0,
                    "--same_sim values must be in [0,1]"
                );
            }
            ensure(
                !cfg.collapse.same_lens.empty(),
                "--same_len must contain at least one value"
            );
            ensure(
                !cfg.collapse.diff_src_lens.empty(),
                "--diff_src_len must contain at least one value"
            );
            ensure(
                cfg.bubble.homo_paths >= 1,
                "--homo_paths must be >= 1"
            );
            ensure(
                !cfg.collapse.diff_sims.empty(),
                "--diff_sim must contain at least one value"
            );
            for (double x : cfg.collapse.diff_sims) {
                ensure(
                    x >= 0.0 && x <= 1.0,
                    "--diff_sim values must be in [0,1]"
                );
            }
            ensure(
                !cfg.collapse.diff_lens.empty(),
                "--diff_len must contain at least one value"
            );
            ensure(
                cfg.bubble.homo_k >= 1 && cfg.bubble.homo_k <= 28,
                "--homo_k must be in [1,28]"
            );
            ensure(
                cfg.bubble.homo_w > 0,
                "--homo_w must be > 0"
            );
            ensure(
                cfg.bubble.homo_extend > 0,
                "--homo_extend must be > 0"
            );
            ensure(
                cfg.bubble.homo_bits > 0,
                "--homo_bits must be > 0"
            );
            ensure(
                cfg.bubble.homo_hashes > 0,
                "--homo_hashes must be > 0"
            );
            ensure(
                cfg.map.zdrop >= 0,
                "--zdrop must be >= 0"
            );
            ensure(
                !cfg.collapse.min_matches.empty(),
                "--min_match must contain at least one value"
            );
            for (double x : cfg.collapse.min_matches) {
                ensure(
                    x >= 0.0 && x <= 1.0,
                    "--min_match values must be in [0,1]"
                );
            }
            ensure(
                !cfg.collapse.min_ali_ratios.empty(),
                "--min_ali_ratio must contain at least one value"
            );
            for (double x : cfg.collapse.min_ali_ratios) {
                ensure(
                    x >= 0.0 && x <= 1.0,
                    "--min_ali_ratio values must be in [0,1]"
                );
            }
            ensure(
                cfg.collapse.min_mapq <= 60,
                "--min_mapq must be <= 60"
            );
            ensure(
                cfg.collapse.trim_len > 0,
                "--trim_len must be > 0"
            );
            ensure(
                cfg.collapse.trim_ovlp >= 0.0 && cfg.collapse.trim_ovlp <= 1.0,
                "--trim_ovlp must be in [0,1]"
            );
            ensure(
                cfg.collapse.mm2_preset == "asm5" || cfg.collapse.mm2_preset == "asm10" || cfg.collapse.mm2_preset == "asm20" || cfg.collapse.mm2_preset == "sr" || cfg.collapse.mm2_preset == "lr:hq",
                "-x/--preset must be one of: asm5, asm10, asm20, sr, lr:hq"
            );
            break;

        case ToolMode::msreads:
            ensure(
                !cfg.msreads.gfa_file.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.msreads.config_file.empty(),
                "-i/--input is required"
            );
            ensure(
                std::any_of(cfg.msreads.map_files.begin(), cfg.msreads.map_files.end(), MsReadsOpts::is_reads_map) &&
                    !std::all_of(cfg.msreads.map_files.begin(), cfg.msreads.map_files.end(), MsReadsOpts::is_reads_map),
                "-m/--map needs the collapse coordinate maps and the <prefix>.<sample>.reads.map.gz files"
            );
            ensure(
                !cfg.msreads.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.msreads.win > 0 && cfg.msreads.step > 0,
                "--win and --step must be > 0"
            );
            ensure(
                cfg.msreads.min_node > 0 && cfg.msreads.flank > 0,
                "--min_node and --flank must be > 0"
            );
            ensure(
                cfg.msreads.frac > 0.0 && cfg.msreads.frac <= 1.0,
                "--frac must be in (0,1]"
            );
            ensure(
                cfg.msreads.min_reads >= 1,
                "--min_reads must be >= 1"
            );
            ensure(
                cfg.msreads.lift.hops >= 1 && cfg.msreads.lift.branch >= 1 && cfg.msreads.lift.max_steps >= 1,
                "--lift_hops, --lift_branch and --lift_max_steps must be >= 1"
            );
            ensure(
                cfg.msreads.haploid_overlap >= 0.0 && cfg.msreads.haploid_overlap <= 1.0 && cfg.msreads.haploid_dup >= 0.0 && cfg.msreads.haploid_dup <= 1.0,
                "--haploid_overlap and --haploid_dup must be in [0,1]"
            );
            ensure(
                cfg.msreads.misplaced_overlap == 0.0 || (cfg.msreads.misplaced_overlap > 0.5 && cfg.msreads.misplaced_overlap <= 1.0),
                "--misplaced_overlap must be 0 or in (0.5,1]"
            );
            break;

        case ToolMode::msfix:
            ensure(!cfg.msfix.gfa_file.empty(), "-g/--gfa is required");
            ensure(!cfg.msfix.regions_file.empty(), "-r/--regions is required");
            ensure(!cfg.msfix.asm_file.empty(), "-a/--asm is required");
            ensure(!cfg.msfix.prefix.empty(), "-p/--prefix is required");
            ensure(cfg.collapse.min_covs.back() >= 0.0 && cfg.collapse.min_covs.back() <= 1.0, "--min_cov must be in [0,1]");
            ensure(cfg.collapse.min_matches.back() >= 0.0 && cfg.collapse.min_matches.back() <= 1.0, "--min_match must be in [0,1]");
            ensure(cfg.collapse.min_ali_ratios.back() >= 0.0 && cfg.collapse.min_ali_ratios.back() <= 1.0, "--min_ali_ratio must be in [0,1]");
            ensure(cfg.collapse.trim_ovlp >= 0.0 && cfg.collapse.trim_ovlp <= 1.0, "--trim_ovlp must be in [0,1]");
            ensure(cfg.collapse.min_eqs.back() >= 1, "--min_eq must be >= 1");
            ensure(cfg.msfix.haploid_overlap >= 0.0 && cfg.msfix.haploid_overlap <= 1.0 && cfg.msfix.haploid_dup >= 0.0 && cfg.msfix.haploid_dup <= 1.0, "--haploid_overlap and --haploid_dup must be in [0,1]");
            ensure(cfg.msfix.misplaced_overlap == 0.0 || (cfg.msfix.misplaced_overlap > 0.5 && cfg.msfix.misplaced_overlap <= 1.0), "--misplaced_overlap must be 0 or in (0.5,1]");
            break;

        case ToolMode::gapfill:
            ensure(
                !cfg.gapfill.gfa_file.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.gapfill.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.gapfill.max_depth >= 1,
                "--max_depth must be >= 1"
            );
            ensure(
                cfg.gapfill.max_states >= 1,
                "--max_states must be >= 1"
            );
            ensure(
                cfg.gapfill.path_sim >= 0.0 && cfg.gapfill.path_sim <= 1.0,
                "--path_sim must be in [0,1]"
            );
            ensure(
                cfg.gapfill.mosaic_freq >= 0.0 && cfg.gapfill.mosaic_freq < 0.5,
                "--mosaic_freq must be in [0,0.5)"
            );
            ensure(
                cfg.gapfill.phase_len > 0,
                "--phase_len must be > 0"
            );
            ensure(
                cfg.gapfill.phase_win > 0,
                "--phase_win must be > 0"
            );
            ensure(
                cfg.gapfill.phase_sites > 0,
                "--phase_sites must be > 0"
            );
            ensure(
                cfg.gapfill.phase_prob >= 0.0 && cfg.gapfill.phase_prob <= 1.0,
                "--phase_prob must be in [0,1]"
            );
            ensure(
                cfg.gapfill.trio.empty() || (cfg.gapfill.trio.size() == 2 && cfg.gapfill.trio[0] != cfg.gapfill.trio[1]),
                "--trio takes two different samples, the father then the mother: PAT,MAT"
            );
            ensure(
                cfg.gapfill.full_phase.empty() == cfg.gapfill.trio.empty(),
                cfg.gapfill.trio.empty() ? "--full_phase needs --trio; give Hi-C or Pore-C samples to --part_phase" : "--trio needs --full_phase"
            );
            ensure(
                cfg.gapfill.trio.empty() || std::any_of(cfg.gapfill.full_phase.begin(), cfg.gapfill.full_phase.end(),
                    [&](const std::string& sample) { return sample != cfg.gapfill.trio[0] && sample != cfg.gapfill.trio[1]; }),
                "--full_phase needs a child, a sample not in --trio"
            );
            ensure(
                cfg.gapfill.vcf_coord == "gapfill" || cfg.gapfill.vcf_coord == "original",
                "--vcf_coord must be gapfill or original"
            );
            ensure(
                cfg.gapfill.vcf_coord == "gapfill" || cfg.gapfill.vcf_sample != "primary" || !cfg.gapfill.trio.empty(),
                "--vcf_coord original is not for the primary, which exists only after gap filling: give --vcf_sample"
            );
            ensure(
                std::none_of(cfg.gapfill.part_phase.begin(), cfg.gapfill.part_phase.end(), [&](const std::string& sample) {
                    return std::binary_search(cfg.gapfill.full_phase.begin(), cfg.gapfill.full_phase.end(), sample) || std::count(cfg.gapfill.trio.begin(), cfg.gapfill.trio.end(), sample);
                }),
                "a --trio or --full_phase sample cannot also be in --part_phase"
            );
            ensure(
                cfg.gapfill.trio.empty() || cfg.gapfill.part_phase != std::vector<std::string>{"all"},
                "--part_phase all takes every sample and co-assembly: with --trio and --full_phase, list the --part_phase samples"
            );
            ensure(
                cfg.gapfill.trio.empty() || cfg.gapfill.mosaic_freq == 0,
                "--mosaic_freq compares the samples of one individual: leave it at 0 with --trio, which marks de novo alleles"
            );
            ensure(
                cfg.gapfill.trio.empty() || (cfg.gapfill.haploid_overlap <= 0.0 && cfg.gapfill.misplaced_overlap <= 0.0),
                "--trio moves no contig to the other haplotype: leave --haploid_overlap and --misplaced_overlap at 0"
            );
            ensure(
                cfg.gapfill.min_shared > 0,
                "--min_shared must be > 0"
            );
            ensure(
                cfg.gapfill.min_contig > 0,
                "--min_contig must be > 0"
            );
            ensure(
                cfg.gapfill.max_gap > 0,
                "--max_gap must be > 0"
            );
            ensure(
                cfg.gapfill.max_discard > 0,
                "--max_discard must be > 0"
            );
            ensure(
                cfg.gapfill.span_sim >= 0.0 && cfg.gapfill.span_sim <= 1.0,
                "--span_sim must be in [0,1]"
            );
            ensure(
                cfg.gapfill.max_overlap >= 0.0 && cfg.gapfill.max_overlap <= 1.0,
                "--max_overlap must be in [0,1]"
            );
            ensure(
                cfg.gapfill.min_cov >= 0.0 && cfg.gapfill.min_cov <= 1.0,
                "--min_cov must be in [0,1]"
            );
            ensure(
                cfg.gapfill.dedup_sim >= 0.0 && cfg.gapfill.dedup_sim <= 1.0,
                "--dedup_sim must be in [0,1]"
            );
            ensure(
                cfg.gapfill.dedup_len > 0,
                "--dedup_len must be > 0"
            );
            ensure(
                cfg.gapfill.haploid_overlap >= 0.0 && cfg.gapfill.haploid_overlap <= 1.0 && cfg.gapfill.haploid_dup >= 0.0 && cfg.gapfill.haploid_dup <= 1.0,
                "--haploid_overlap and --haploid_dup must be in [0,1]"
            );
            ensure(
                cfg.gapfill.misplaced_overlap == 0.0 || (cfg.gapfill.misplaced_overlap > 0.5 && cfg.gapfill.misplaced_overlap <= 1.0),
                "--misplaced_overlap must be 0 or in (0.5,1]"
            );
            ensure(
                cfg.gapfill.min_match >= 0.0 && cfg.gapfill.min_match <= 1.0,
                "--min_match must be in [0,1]"
            );
            ensure(
                cfg.gapfill.min_ali_ratio >= 0.0 && cfg.gapfill.min_ali_ratio <= 1.0,
                "--min_ali_ratio must be in [0,1]"
            );
            ensure(
                cfg.gapfill.mm2_preset == "asm5" || cfg.gapfill.mm2_preset == "asm10" || cfg.gapfill.mm2_preset == "asm20" || cfg.gapfill.mm2_preset == "sr" || cfg.gapfill.mm2_preset == "lr:hq",
                "--preset must be asm5, asm10, asm20, sr, or lr:hq"
            );
            break;

        case ToolMode::file2map:
            ensure(
                !cfg.file2map.input_files.empty(),
                "-i/--input is required"
            );
            ensure(
                cfg.file2map.min_ali_len >= 0,
                "--min_ali_len must be >= 0"
            );
            ensure(
                cfg.file2map.min_mapq >= 0 && cfg.file2map.min_mapq <= 60,
                "--min_mapq must be in [0,60]"
            );
            break;

        case ToolMode::mapq_boost:
            ensure(
                !cfg.mapq_boost.mapFiles.empty(),
                "-m/--map is required"
            );
            ensure(
                !cfg.mapq_boost.input_file.empty(),
                "-i/--input is required"
            );
            ensure(
                !cfg.mapq_boost.output_file.empty(),
                "-o/--output is required"
            );
            ensure(
                cfg.mapq_boost.batch >= 1,
                "--batch must be >= 1"
            );
            ensure(
                cfg.mapq_boost.mapq_low >= 0 && cfg.mapq_boost.mapq_low <= 255,
                "--mapq_low must be in [0,255]"
            );
            ensure(
                cfg.mapq_boost.mapq_cap >= 0 && cfg.mapq_boost.mapq_cap <= 255,
                "--mapq_cap must be in [0,255]"
            );
            ensure(
                cfg.mapq_boost.lift.hops >= 1,
                "--lift_hops must be >= 1"
            );
            ensure(
                cfg.mapq_boost.lift.branch >= 1,
                "--lift_branch must be >= 1"
            );
            ensure(
                cfg.mapq_boost.lift.min_len >= 1,
                "--lift_min_len must be >= 1"
            );
            ensure(
                cfg.mapq_boost.lift.min_frac >= 0.0 && cfg.mapq_boost.lift.min_frac <= 1.0,
                "--lift_min_frac must be in [0,1]"
            );
            ensure(
                cfg.mapq_boost.lift.max_steps >= 1,
                "--lift_max_steps must be >= 1"
            );
            ensure(
                cfg.mapq_boost.sub_ovlp_frac >= 0.0 && cfg.mapq_boost.sub_ovlp_frac <= 1.0,
                "--sub_ovlp_frac must be in [0,1]"
            );
            ensure(
                cfg.mapq_boost.close_as_eps > 0.0 && cfg.mapq_boost.close_as_eps <= 1.0,
                "--close_as_eps must be in (0,1]"
            );
            ensure(
                cfg.global.threads >= 1,
                "-t/--threads must be >= 1"
            );
            ensure(
                cfg.global.IOthreads >= 1,
                "--io_threads must be >= 1"
            );
            if ((!cfg.ressit.genome_file.empty() || cfg.ressit.enzymes.size() > 0)) {
                ensure(!cfg.ressit.genome_file.empty(), "-g/--genome is required");
                ensure(!cfg.ressit.enzymes.empty(), "-e/--enzyme is required");
                for (size_t i = 0; i < cfg.ressit.enzymes.size(); ++i) {
                    const auto& ez = cfg.ressit.enzymes[i];
                    ensure(
                        !ez.empty(),
                        "empty enzyme site found"
                    );
                    ensure(
                        (std::count(ez.begin(), ez.end(), '^') == 1),
                        "enzyme site must contain exactly one '^': " + ez
                    );
                }
            }
            break;

        case ToolMode::liftover:
            ensure(
                !cfg.liftover.mapFiles.empty(),
                "-m/--map is required"
            );
            if (cfg.liftover.check) {
                ensure(
                    !cfg.liftover.referenceFile.empty(),
                    "-r/--ref is required when using --check"
                );
            } else {
                ensure(
                    !cfg.liftover.bedFile.empty(),
                    "-b/--bed is required when not using --check"
                );
            }
            ensure(
                cfg.liftover.min_frac >= 0.0 && cfg.liftover.min_frac <= 1.0,
                "--min_frac must be in [0,1]"
            );
            ensure(
                cfg.liftover.flank_win >= 1,
                "--flank_win must be >= 1"
            );
            ensure(
                cfg.liftover.max_flank >= 1,
                "--max_flank must be >= 1"
            );
            ensure(
                cfg.liftover.max_gap_diff >= 0,
                "--max_gap_diff must be >= 0"
            );
            ensure(
                cfg.liftover.max_hits >= 1,
                "--max_hits must be >= 1"
            );
            ensure(
                cfg.liftover.min_ali_len >= 0,
                "--min_ali_len must be >= 0"
            );
            ensure(
                cfg.liftover.min_mapq >= 0 && cfg.liftover.min_mapq <= 60,
                "--min_mapq must be in [0,60]"
            );
            ensure(
                cfg.liftover.check_win >= 1,
                "--check_win must be >= 1"
            );
            ensure(
                cfg.liftover.check_step >= 1,
                "--check_step must be >= 1"
            );
            ensure(
                cfg.liftover.max_examples >= 1,
                "--max_examples must be >= 1"
            );
            ensure(
                cfg.liftover.lift.hops >= 1,
                "--lift_hops must be >= 1"
            );
            ensure(
                cfg.liftover.lift.branch >= 1,
                "--lift_branch must be >= 1"
            );
            ensure(
                cfg.liftover.lift.min_len >= 1,
                "--lift_min_len must be >= 1"
            );
            ensure(
                cfg.liftover.lift.min_frac >= 0.0 && cfg.liftover.lift.min_frac <= 1.0,
                "--lift_min_frac must be in [0,1]"
            );
            ensure(
                cfg.liftover.lift.max_steps >= 1,
                "--lift_max_steps must be >= 1"
            );
            break;

        case ToolMode::clean:
            ensure(
                !cfg.clean.utg_file.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.clean.ctg_files.empty(),
                "-c/--ctg is required"
            );
            ensure(
                !cfg.clean.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.clean.min_reads >= 1,
                "--min_reads must be >= 1"
            );
            ensure(
                cfg.clean.min_purity >= 0.0 && cfg.clean.min_purity <= 1.0,
                "--min_purity must be in [0,1]"
            );
            ensure(
                cfg.clean.min_comp_overlap >= 0.0 && cfg.clean.min_comp_overlap <= 1.0,
                "--min_comp_overlap must be in [0,1]"
            );
            break;

        case ToolMode::stat:
            ensure(
                !cfg.stat.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            break;

        case ToolMode::seq:
            ensure(
                !cfg.seq.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.seq.pathFile.empty(),
                "-p/--path is required"
            );
            break;

        case ToolMode::bubble:
            ensure(
                !cfg.bubble.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.bubble.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.bubble.max_depth >= 1,
                "--max_depth must be >= 1"
            );
            ensure(
                cfg.bubble.max_states >= 1,
                "--max_states must be >= 1"
            );
            ensure(
                cfg.bubble.cx_branch_deg >= 3,
                "--cx_branch_deg must be >= 3"
            );
            ensure(
                cfg.bubble.cx_hub_deg >= cfg.bubble.cx_branch_deg,
                "--cx_hub_deg must be >= --cx_branch_deg"
            );
            ensure(
                cfg.bubble.cx_min_nodes >= 1,
                "--cx_min_nodes must be >= 1"
            );
            ensure(
                cfg.bubble.cx_min_branches >= 1,
                "--cx_min_branches must be >= 1"
            );
            ensure(
                cfg.bubble.path_sim >= 0.0 && cfg.bubble.path_sim <= 1.0,
                "--path_sim must be in [0,1]"
            );
            ensure(
                cfg.bubble.stall_rounds >= 0,
                "--stall_rounds must be >= 0"
            );
            ensure(
                cfg.bubble.mosaic_freq >= 0.0 && cfg.bubble.mosaic_freq < 0.5,
                "--mosaic_freq must be in [0,0.5)"
            );
            ensure(
                cfg.bubble.min_bubble_len >= 0,
                "--min_bubble_len must be >= 0"
            );
            ensure(
                cfg.bubble.min_bubble_nodes >= 0,
                "--min_bubble_nodes must be >= 0"
            );
            ensure(
                cfg.bubble.same_sim >= 0.0 && cfg.bubble.same_sim <= 1.0,
                "--same_sim must be in [0,1]"
            );
            ensure(
                cfg.bubble.same_len >= 0,
                "--same_len must be >= 0"
            );
            ensure(
                cfg.bubble.diff_src_len >= 0,
                "--diff_src_len must be >= 0"
            );
            ensure(
                cfg.bubble.homo_paths >= 1,
                "--homo_paths must be >= 1"
            );
            ensure(
                cfg.bubble.diff_sim >= 0.0 && cfg.bubble.diff_sim <= 1.0,
                "--diff_sim must be in [0,1]"
            );
            ensure(
                cfg.bubble.diff_len >= 0,
                "--diff_len must be >= 0"
            );
            ensure(
                cfg.bubble.homo_k >= 1 && cfg.bubble.homo_k <= 28,
                "--homo_k must be in [1,28]"
            );
            ensure(
                cfg.bubble.homo_w > 0,
                "--homo_w must be > 0"
            );
            ensure(
                cfg.bubble.homo_extend > 0,
                "--homo_extend must be > 0"
            );
            ensure(
                cfg.bubble.homo_bits > 0,
                "--homo_bits must be > 0"
            );
            ensure(
                cfg.bubble.homo_hashes > 0,
                "--homo_hashes must be > 0"
            );

            break;

        case ToolMode::augment:
            ensure(
                !cfg.augment.gfa_file.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.augment.vcf_file.empty(),
                "-v/--vcf is required"
            );
            ensure(
                !cfg.augment.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.collapse.min_match >= 0.0 && cfg.collapse.min_match <= 1.0,
                "--min_match must be in [0,1]"
            );
            ensure(
                cfg.collapse.min_ali_ratio >= 0.0 && cfg.collapse.min_ali_ratio <= 1.0,
                "--min_ali_ratio must be in [0,1]"
            );
            ensure(
                cfg.collapse.min_eq >= 1,
                "--min_eq must be >= 1"
            );
            ensure(
                cfg.collapse.max_cut_rounds >= 1,
                "--max_cut_rounds must be >= 1"
            );
            ensure(
                cfg.collapse.mm2_preset == "asm5" || cfg.collapse.mm2_preset == "asm10" || cfg.collapse.mm2_preset == "asm20" || cfg.collapse.mm2_preset == "sr" || cfg.collapse.mm2_preset == "lr:hq",
                "-x/--preset must be one of: asm5, asm10, asm20, sr, lr:hq"
            );
            break;

        case ToolMode::deoverlap:
            ensure(
                !cfg.collapse.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.collapse.prefix.empty(),
                "-p/--prefix is required"
            );
            ensure(
                cfg.collapse.min_eq >= 1,
                "--min_eq must be >= 1"
            );
            ensure(
                cfg.collapse.max_cut_rounds >= 1,
                "--max_cut_rounds must be >= 1"
            );
            ensure(
                cfg.collapse.abnormal_cut_count >= 0,
                "--abnormal_cut COUNT should be >= 0"
            );
            ensure(
                cfg.collapse.abnormal_cut_len >= 0,
                "--abnormal_cut LEN should be >= 0"
            );
            ensure(
                cfg.collapse.min_trans_len >= 0,
                "--min_trans_len must be >= 0"
            );
            ensure(
                cfg.map.zdrop >= 0,
                "--zdrop must be >= 0"
            );
            ensure(
                cfg.collapse.min_match >= 0.0 && cfg.collapse.min_match <= 1.0,
                "--min_match must be in [0,1]"
            );
            ensure(
                cfg.collapse.min_ali_ratio >= 0.0 && cfg.collapse.min_ali_ratio <= 1.0,
                "--min_ali_ratio must be in [0,1]"
            );
            ensure(
                cfg.collapse.min_mapq <= 60,
                "--min_mapq must be <= 60"
            );
            ensure(
                cfg.collapse.trim_len > 0,
                "--trim_len must be > 0"
            );
            ensure(
                cfg.collapse.trim_ovlp >= 0.0 && cfg.collapse.trim_ovlp <= 1.0,
                "--trim_ovlp must be in [0,1]"
            );
            ensure(
                cfg.collapse.mm2_preset == "asm5" || cfg.collapse.mm2_preset == "asm10" || cfg.collapse.mm2_preset == "asm20" || cfg.collapse.mm2_preset == "sr" || cfg.collapse.mm2_preset == "lr:hq",
                "-x/--preset must be one of: asm5, asm10, asm20, sr, lr:hq"
            );
            break;

        case ToolMode::gfa2fa:
            ensure(
                !cfg.gfa2fa.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                cfg.gfa2fa.min_len_xbp >= 0,
                "--min_len must be >= 0"
            );
            ensure(
                cfg.gfa2fa.extend_ybp >= 0,
                "--extend must be >= 0"
            );
            ensure(
                cfg.gfa2fa.wrap_width >= 0,
                "--wrap must be >= 0"
            );
            break;

        case ToolMode::depth:
            ensure(
                !cfg.depth.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !(!cfg.depth.gafFile.empty() && !cfg.depth.reads.empty()),
                "Options --gaf and -r/--read are mutually exclusive"
            );
            ensure(
                cfg.depth.min_frac >= 0.0 && cfg.depth.min_frac <= 1.0,
                "--min_frac must be in [0,1]"
            );
            ensure(
                cfg.depth.min_mapq >= 0 && cfg.depth.min_mapq <= 60,
                "--min_mapq must be in [0,60]"
            );
            break;

        case ToolMode::align:
            ensure(
                !cfg.map.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                !cfg.map.reads.empty(),
                "-r/--read is required"
            );
            ensure(
                cfg.map.sec_pri_ratio > 0.0 && cfg.map.sec_pri_ratio <= 1.0,
                "--secondary must be in (0,1]"
            );
            ensure(
                cfg.map.sec_pri_num >= 0,
                "-N must be >= 0"
            );
            break;

        case ToolMode::ressit:
            ensure(
                !cfg.ressit.genome_file.empty(),
                "-g/--genome is required"
            );
            ensure(
                !cfg.ressit.enzymes.empty(),
                "-e/--enzyme is required"
            );
            for (size_t i = 0; i < cfg.ressit.enzymes.size(); ++i) {
                const auto& ez = cfg.ressit.enzymes[i];
                ensure(
                    !ez.empty(),
                    "empty enzyme site found"
                );
                ensure(
                    (std::count(ez.begin(), ez.end(), '^') == 1),
                    "enzyme site must contain exactly one '^': " + ez
                );
            }
            break;

        case ToolMode::split:
            ensure(
                !cfg.split.gfaFiles.empty(),
                "-g/--gfa is required"
            );
            ensure(
                cfg.split.gfaNames.empty() || cfg.split.gfaNames.size() == cfg.split.gfaFiles.size(),
                "-n/--name must have the same number of values as -g/--gfa"
            );
            break;

        case ToolMode::sexkmers:
            ensure(!cfg.sexkmers.ref.empty(), "-r/--ref is required");
            ensure(!cfg.sexkmers.library.empty(), "-l/--library is required");
            ensure(!cfg.sexkmers.output.empty(), "-o/--output is required");
            ensure(cfg.sexkmers.step >= 1 && cfg.sexkmers.spacing >= 1, "--step and --spacing must be >= 1");
            break;
    }
}

void help(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " <subcommand> [options]\n\n"
        << program::description << "\n"
        << "Typical run: collapse -> msreads -> (co-assemble the listed reads) -> msfix -> gapfill\n\n"
        << "Version: " << program::version << "\n"
        << "Date:    " << program::build_date << "\n";

    if (advanced) {
        out << "Note:    " << program::version_note << "\n";
    }

    hp.blank();

    hp.section("Main pipeline (run in this order)");
    hp.line("collapse", "", "merge the input graphs into one, with the shared sequence as shared nodes");
    hp.line("msreads", "", "find low-confidence and gap regions and list their reads for re-assembly");
    hp.line("msfix", "", "add the co-assemblies to the graph and patch the low-confidence stretches");
    hp.line("gapfill", "", "fill each sample's contig gaps and write the final haplotypes");

    hp.blank();

    hp.section("Coordinate maps");
    hp.line("file2map", "", "convert PAF or GFA files to .map files for liftover and mapq_boost");
    hp.line("mapq_boost", "", "raise MAPQ that is low only because the haplotypes share the sequence");
    hp.line("liftover", "", "lift BED intervals through .map files, e.g. from contigs to the graph");

    hp.blank();

    hp.section("Graph tools");
    hp.line("clean", "", "remove UTG links joining unitigs whose reads lie on different contigs (beta)");
    hp.line("stat", "", "print the node, link, path and read placement counts of GFA files");
    hp.line("seq", "", "extract sequences along paths from a GFA");
    hp.line("bubble", "", "find bubbles in a GFA and write them as GFA (and VCF)");
    hp.line("augment", "", "add the ALT alleles of a VCF to a GFA as bubbles");

    if (advanced) {
        hp.blank();
        hp.section("Advanced");
        hp.line("deoverlap", "", "remove the overlaps between linked nodes, e.g. of hifiasm p_utg");
        hp.line("gfa2fa", "", "write GFA nodes to FASTA, padding short nodes with linked-node sequence");
        hp.line("depth", "", "compute the read depth of each GFA node");
        hp.line("align", "", "align reads to the node sequences of a GFA (beta)");
        hp.line("ressit", "", "find restriction sites in a genome");
        hp.line("split", "", "write each connected component of a graph to its own GFA");
        hp.line("sexkmers", "", "write a chrX/chrY k-mer library to build into liftasm (gapfill --haploid_xy)");
    }

    hp.blank();

    hp.section("General options");
    hp.line("-h, --help", "", "show the main commands");
    hp.line("-H, --advanced", "", "also show the advanced commands");
    hp.line("-v, --version", "", "show version");

    hp.blank();
}

// Map search options of the commands that lift coordinates through .map files; filters adds the length filters
// for indirect matches.
static void help_lift_options_(HelpPrinter& hp, const LiftOpts& defaults, bool advanced, bool filters) {
    hp.line("--lift_hops", "INT", "chain at most INT map records to reach a contig; 1: direct matches only [" + std::to_string(defaults.hops) + "]");
    if (!advanced) return;
    hp.line("--lift_branch", "INT", "at each hop, go on only from the INT longest matches [" + std::to_string(defaults.branch) + "]");
    if (filters) {
        hp.line("--lift_min_len", "INT", "ignore matches shorter than INT bp found through other contigs [" + format_size_arg_(defaults.min_len) + "]");
        hp.line("--lift_min_frac", "FLOAT", "ignore matches shorter than FLOAT of the interval they come from, found through other contigs [" + format_double_(defaults.min_frac) + "]");
    }
    hp.line("--lift_max_steps", "INT", "look up at most INT intervals in one search, a cap for repeats [" + std::to_string(defaults.max_steps) + "]");
}

void help_collapse(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);

    out
        << "Usage: " << argv[0] << " collapse -i FILE [options]\n\n"
        << "Merge the input GFAs into one graph, where the sequence they share becomes shared nodes\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-i, --input", "FILE", "sample table: a header line, then one sample per line, whitespace-separated");
    hp.note(" * UTG mode: sample  utg");
    hp.note(" * CTG mode: sample  utg  ctg1  ctg2  [vcf]");
    hp.line("-p, --prefix", "STR", "output prefix [" + CollapseOpts().prefix + "]");
    hp.note(" * <prefix>.iterN.collapse.{gfa,noseq.gfa,map}.gz");
    hp.note(" * CTG: also <prefix>.<sample>.collapse.{gfa,noseq.gfa,map}.gz");
    hp.note(" * CTG: <prefix>.<sample>.reads.map.gz: the sample's reads on its contigs and unitigs");
    hp.note(" * CTG: *.paf.gz, *.all.paf.gz: the kept and all contig alignments");
    hp.line("--resume", "", "continue a stopped run from the step it stopped in");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");
        hp.blank();
    }

    hp.section("Align options");
    if (advanced) {
        hp.line("-x, --preset", "STR", "minimap2 preset: asm5/asm10/asm20/sr/lr:hq; -k, -w and -z override it [" + CollapseOpts().mm2_preset + "]");
        hp.line("--use_wfa", "", "align with WFA instead of minimap2 (not implemented yet)");
        hp.line("--min_freq", "FLOAT", "ignore the most repetitive FLOAT fraction of minimizers [" + format_double_(MapOpts().min_freq) + "]");
        hp.line("--max_occ", "INT", "ignore minimizers seen more than INT times [" + std::to_string(MapOpts().max_occ) + "]");
        hp.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [" + std::to_string(MapOpts().extendOpts.dyn_zdrop) + "]");
    }
    hp.line("--min_match", "FLOAT[,..]", "keep alignments where at least FLOAT of the aligned bases match [" + join_doubles_(CollapseOpts().min_matches) + "]");
    hp.line("--min_ali_ratio", "FLOAT[,..]", "keep alignments spanning at least FLOAT of the shorter sequence [" + join_doubles_(CollapseOpts().min_ali_ratios) + "]");
    hp.line("--min_ali_len", "INT", "keep alignments of at least INT bp, or covering --min_cov of a sequence up to INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_ali_len) + "]");
    hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT (at most 60) [" + std::to_string(int(CollapseOpts().min_mapq)) + "]");
    if (advanced) {
        hp.line("--all_pair_len", "INT", "align every pair of bubble paths when all are shorter than INT bp [" + format_size_arg_(CollapseOpts().all_pair_len) + "]");
        hp.line("--trim_len", "INT", "trim, not drop, the shorter of two overlapping alignments of at least INT bp each [" + format_size_arg_(CollapseOpts().trim_len) + "]");
        hp.line("--trim_ovlp", "FLOAT", "and they overlap by at most FLOAT of the shorter one [" + format_double_(CollapseOpts().trim_ovlp) + "]");
        hp.line("--anchor_only", "", "CTG: align paired hap1 and hap2 contigs only where they share reads");
    }

    hp.blank();

    hp.section("Collapse options");
    hp.line("--iterations", "INT", "number of collapse iterations; CTG: 0 stops after merging the samples [" + std::to_string(CollapseOpts().iterations) + "]");
    hp.note(" * [,..] options: one value per iteration, the last repeats; the CTG contig merge uses the first");
    hp.line("--min_cov", "FLOAT[,..]", "align or merge two sequences only when they share FLOAT of the shorter one [" + join_doubles_(CollapseOpts().min_covs) + "]");
    hp.line("--min_eq", "INT[,..]", "merge aligned sequences only along exact matches of at least INT bp [" + join_ints_(CollapseOpts().min_eqs) + "]");
    if (advanced) hp.line("--max_cut_rounds", "INT", "spread cut points between aligned sequences for at most INT rounds [" + std::to_string(CollapseOpts().max_cut_rounds) + "]");
    hp.line("--ctg_min_len", "INT", "CTG: drop unmerged contigs under INT bp and trim the unshared ends of merged ones; 0 disables [" + format_size_arg_(CollapseOpts().ctg_min_len) + "]");
    hp.line("--ctg_side", "INT", "CTG: also align divergent contig stretches over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().ctg_side) + "]");
    if (advanced) {
        hp.line("--keep_ends", "", "CTG: keep the unshared ends of contigs under --ctg_min_len, trimmed by default");
        hp.line("--ctg_anchor_cov", "FLOAT", "CTG: pair hap1 and hap2 contigs only when their shared reads span FLOAT of either one [" + format_double_(CollapseOpts().ctg_anchor_cov) + "]");
        hp.line("--ctg_short", "INT", "CTG: contigs of at most INT bp join only their best partner, with --min_cov of them aligned, not --ctg_cov; 0 disables [" + format_size_arg_(CollapseOpts().ctg_short) + "]");
        hp.line("--ctg_cov", "FLOAT", "CTG: merge two contigs when their alignments span FLOAT of the shorter one [" + format_double_(CollapseOpts().ctg_cov) + "]");
        hp.line("--ctg_end", "FLOAT", "CTG: also merge contigs overlapping end to end, missing at most FLOAT of a contig, or 10 kb if more, at its end; 0 disables [" + format_double_(CollapseOpts().ctg_end) + "]");
    }
    hp.line("--repeat_mask", "INT,INT,INT", "find tandem repeats: min length, max unit length, max mismatches; 0,0,0 disables, for families [" + std::to_string(CollapseOpts().repeat_mask_min_len) + "," + std::to_string(CollapseOpts().repeat_mask_max_period) + "," + std::to_string(CollapseOpts().repeat_mask_max_mismatch) + "]");
    hp.note(" * UTG: repeats stay unmerged; CTG: a bubble alone in a repeat keeps only its longest path");
    if (advanced) {
        hp.line("--repeat_norm_len", "INT", "UTG: even out tandem repeat lengths in bubbles of one-node paths up to INT bp; 0 disables [" + format_size_arg_(CollapseOpts().repeat_norm_len) + "]");
        hp.line("--abnormal_cut", "LEN,COUNT", "drop the cut points between COUNT or more pieces of at most LEN bp in a row [" + std::to_string(CollapseOpts().abnormal_cut_len) + "," + std::to_string(CollapseOpts().abnormal_cut_count) + "]");
        hp.line("--min_trans_len", "INT", "pass a merge on to further aligned sequences only for pieces over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_trans_len) + "]");
    }

    hp.blank();

    hp.section("Bubble options");
    if (advanced) hp.line("--max_depth", "INT", "walk at most INT nodes inside one bubble [" + std::to_string(BubbleOpts().max_depth) + "]");
    hp.line("--max_paths", "INT|auto", "keep at most INT paths per bubble; auto: two per sample, at least 20 [auto]");
    if (advanced) hp.line("--max_states", "INT", "stop searching a bubble after INT search steps [" + std::to_string(BubbleOpts().max_states) + "]");
    if (advanced) hp.line("--path_sim", "FLOAT", "group paths at least FLOAT similar into one allele [" + format_double_(BubbleOpts().path_sim) + "]");
    if (advanced) {
        hp.line("--stall_rounds", "INT", "stop searching a bubble after INT rounds find no new path [" + std::to_string(BubbleOpts().stall_rounds) + "]");
        hp.line("--no_cx", "", "UTG: also merge complex regions, which are left unmerged by default");
        hp.line("--cx_branch_deg", "INT", "nodes with at least INT links count as branches [" + std::to_string(BubbleOpts().cx_branch_deg) + "]");
        hp.line("--cx_hub_deg", "INT", "nodes with at least INT links count as hubs [" + std::to_string(BubbleOpts().cx_hub_deg) + "]");
        hp.line("--cx_min_nodes", "INT", "a complex region has at least INT nodes, or a hub [" + std::to_string(BubbleOpts().cx_min_nodes) + "]");
        hp.line("--cx_min_branches", "INT", "a complex region has at least INT branches [" + std::to_string(BubbleOpts().cx_min_branches) + "]");
    }

    if (advanced) {
        hp.blank();
        hp.section("Homologous path options");
        hp.line("--same_sim", "FLOAT[,..]", "align two paths leaving one node when they are at least FLOAT similar [" + join_doubles_(CollapseOpts().same_sims) + "]");
        hp.line("--same_len", "INT[,..]", "and when each is at least INT bp [" + join_sizes_(CollapseOpts().same_lens) + "]");
        hp.line("--diff_src_len", "INT[,..]", "compare paths from two start nodes only when both nodes are at least INT bp [" + join_sizes_(CollapseOpts().diff_src_lens) + "]");
        hp.line("--diff_sim", "FLOAT[,..]", "align two paths from two start nodes when they are at least FLOAT similar [" + join_doubles_(CollapseOpts().diff_sims) + "]");
        hp.line("--diff_len", "INT[,..]", "and when each is at least INT bp [" + join_sizes_(CollapseOpts().diff_lens) + "]");
        hp.line("--homo_paths", "INT", "search at most INT paths from each start node [" + std::to_string(BubbleOpts().homo_paths) + "]");
        hp.line("--homo_k", "INT", "k-mer length of the minimizers for comparing paths [" + std::to_string(BubbleOpts().homo_k) + "]");
        hp.line("--homo_w", "INT", "minimizer window for comparing paths [" + std::to_string(BubbleOpts().homo_w) + "]");
        hp.line("--homo_extend", "INT", "extend paths by INT bp per round [" + format_size_arg_(BubbleOpts().homo_extend) + "]");
        hp.line("--homo_bits", "INT", "Bloom filter size per compared path in bits; more bits, fewer false matches [" + std::to_string(BubbleOpts().homo_bits) + "]");
        hp.line("--homo_hashes", "INT", "hash functions per Bloom filter [" + std::to_string(BubbleOpts().homo_hashes) + "]");
    }

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads (~5GB RAM per thread) [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_collapse(int argc, char** argv) {
    if (argc < 3) { help_collapse(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::collapse;

    const struct option long_opts[] = {
        {"input",           required_argument, nullptr, 'i'},
        {"prefix",          required_argument, nullptr, 'p'},
        {"resume",          no_argument,       nullptr, 1001},

        {"kmer",            required_argument, nullptr, 'k'},
        {"window",          required_argument, nullptr, 'w'},

        {"preset",          required_argument, nullptr, 'x'},
        {"use_wfa",         no_argument,       nullptr, 2001},
        {"min_freq",        required_argument, nullptr, 2002},
        {"max_occ",         required_argument, nullptr, 2003},
        {"zdrop",           required_argument, nullptr, 'z'},
        {"min_match",       required_argument, nullptr, 2004},
        {"min_ali_ratio",   required_argument, nullptr, 2005},
        {"min_ali_len",     required_argument, nullptr, 2006},
        {"min_mapq",        required_argument, nullptr, 2007},
        {"all_pair_len",    required_argument, nullptr, 2008},
        {"trim_len",        required_argument, nullptr, 2009},
        {"trim_ovlp",       required_argument, nullptr, 2010},
        {"anchor_only",     no_argument,       nullptr, 2011},

        {"iterations",      required_argument, nullptr, 3001},
        {"min_cov",         required_argument, nullptr, 3002},
        {"min_eq",          required_argument, nullptr, 3003},
        {"max_cut_rounds",  required_argument, nullptr, 3004},
        {"ctg_min_len",     required_argument, nullptr, 3005},
        {"ctg_side",        required_argument, nullptr, 3006},
        {"keep_ends",       no_argument,       nullptr, 3007},
        {"ctg_anchor_cov",  required_argument, nullptr, 3008},
        {"ctg_short",       required_argument, nullptr, 3009},
        {"ctg_cov",         required_argument, nullptr, 3010},
        {"ctg_end",         required_argument, nullptr, 3011},
        {"repeat_mask",     required_argument, nullptr, 3012},
        {"repeat_norm_len", required_argument, nullptr, 3013},
        {"abnormal_cut",    required_argument, nullptr, 3014},
        {"min_trans_len",   required_argument, nullptr, 3015},

        {"max_depth",       required_argument, nullptr, 4001},
        {"max_paths",       required_argument, nullptr, 4002},
        {"max_states",      required_argument, nullptr, 4003},
        {"path_sim",        required_argument, nullptr, 4004},
        {"stall_rounds",    required_argument, nullptr, 4005},
        {"no_cx",           no_argument,       nullptr, 4006},
        {"cx_branch_deg",   required_argument, nullptr, 4007},
        {"cx_hub_deg",      required_argument, nullptr, 4008},
        {"cx_min_nodes",    required_argument, nullptr, 4009},
        {"cx_min_branches", required_argument, nullptr, 4010},

        {"same_sim",        required_argument, nullptr, 5001},
        {"same_len",        required_argument, nullptr, 5002},
        {"diff_src_len",    required_argument, nullptr, 5003},
        {"diff_sim",        required_argument, nullptr, 5004},
        {"diff_len",        required_argument, nullptr, 5005},
        {"homo_paths",      required_argument, nullptr, 5006},
        {"homo_k",          required_argument, nullptr, 5007},
        {"homo_w",          required_argument, nullptr, 5008},
        {"homo_extend",     required_argument, nullptr, 5009},
        {"homo_bits",       required_argument, nullptr, 5010},
        {"homo_hashes",     required_argument, nullptr, 5011},

        {"threads",         required_argument, nullptr, 't'},
        {"debug",           no_argument,       nullptr, 'd'},
        {"help",            no_argument,       nullptr, 'h'},
        {"advanced",        no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "i:p:k:w:x:z:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'i': {
                if (!cfg.collapse.configFile.empty()) {
                    error_stream() << "-i/--input may be specified only once\n";
                    std::exit(1);
                }
                cfg.collapse.configFile = optarg;
                break;
            }
            case 'p': {
                cfg.collapse.prefix = optarg;
                break;
            }
            case 1001: {
                cfg.collapse.resume = true;
                break;
            }
            case 'k': {
                cfg.global.kmerLen = std::max(1, parse_int_arg_(optarg, "--kmer"));
                break;
            }
            case 'w': {
                cfg.global.minimizerW = std::max(1, parse_int_arg_(optarg, "--window"));
                break;
            }

            case 'x': {
                cfg.collapse.mm2_preset = optarg;
                break;
            }
            case 2001: {
                cfg.map.use_wfa = true;
                break;
            }
            case 2002: {
                cfg.map.min_freq = parse_double_arg_(optarg, "--min_freq");
                break;
            }
            case 2003: {
                cfg.map.max_occ = parse_int_arg_(optarg, "--max_occ");
                break;
            }
            case 'z': {
                cfg.map.zdrop = std::max(1, parse_int_arg_(optarg, "--zdrop"));
                cfg.map.zdrop_set = true;
                break;
            }
            case 2004: {
                cfg.collapse.min_matches = parse_double_list_(read_list_arg_(optarg, argc, argv, optind), "--min_match");
                if (!cfg.collapse.min_matches.empty()) {
                    cfg.collapse.min_match = cfg.collapse.min_matches.front();
                }
                break;
            }
            case 2005: {
                cfg.collapse.min_ali_ratios = parse_double_list_(read_list_arg_(optarg, argc, argv, optind), "--min_ali_ratio");
                if (!cfg.collapse.min_ali_ratios.empty()) cfg.collapse.min_ali_ratio = cfg.collapse.min_ali_ratios.front();
                break;
            }
            case 2006: {
                cfg.collapse.min_ali_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_ali_len");
                break;
            }
            case 2007: {
                const uint32_t v = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                if (v > 60) {
                    error_stream() << "--min_mapq must be <= 60\n";
                    std::exit(1);
                }
                cfg.collapse.min_mapq = static_cast<uint8_t>(v);
                break;
            }
            case 2008: {
                cfg.collapse.all_pair_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--all_pair_len");
                break;
            }
            case 2009: {
                cfg.collapse.trim_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--trim_len");
                break;
            }
            case 2010: {
                cfg.collapse.trim_ovlp = parse_double_arg_(optarg, "--trim_ovlp");
                break;
            }
            case 2011: {
                cfg.collapse.anchor_only = true;
                break;
            }

            case 3001: {
                cfg.collapse.iterations = parse_size_arg_u32_(optarg, argc, argv, optind, "--iterations");
                break;
            }
            case 3002: {
                cfg.collapse.min_covs = parse_double_list_(read_list_arg_(optarg, argc, argv, optind), "--min_cov");
                break;
            }
            case 3003: {
                const std::vector<uint32_t> min_eqs = parse_size_list_u32_(read_list_arg_(optarg, argc, argv, optind), "--min_eq");
                cfg.collapse.min_eqs.assign(min_eqs.begin(), min_eqs.end());
                if (!cfg.collapse.min_eqs.empty()) cfg.collapse.min_eq = cfg.collapse.min_eqs.front();

                break;
            }
            case 3004: {
                cfg.collapse.max_cut_rounds = parse_size_arg_u16_(optarg, argc, argv, optind, "--max_cut_rounds");
                break;
            }
            case 3005: {
                cfg.collapse.ctg_min_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--ctg_min_len");
                break;
            }
            case 3006: {
                cfg.collapse.ctg_side = parse_size_arg_u32_(optarg, argc, argv, optind, "--ctg_side");
                break;
            }
            case 3007: {
                cfg.collapse.keep_ends = true;
                break;
            }
            case 3008: {
                cfg.collapse.ctg_anchor_cov = parse_double_arg_(optarg, "--ctg_anchor_cov");
                break;
            }
            case 3009: {
                cfg.collapse.ctg_short = parse_size_arg_u32_(optarg, argc, argv, optind, "--ctg_short");
                break;
            }
            case 3010: {
                cfg.collapse.ctg_cov = parse_double_arg_(optarg, "--ctg_cov");
                break;
            }
            case 3011: {
                cfg.collapse.ctg_end = parse_double_arg_(optarg, "--ctg_end");
                break;
            }
            case 3012: {
                parse_repeat_mask_(read_list_arg_(optarg, argc, argv, optind), cfg.collapse);
                break;
            }
            case 3013: {
                cfg.collapse.repeat_norm_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--repeat_norm_len");
                break;
            }
            case 3014: {
                parse_abnormal_cut_(read_list_arg_(optarg, argc, argv, optind), cfg.collapse);
                break;
            }
            case 3015: {
                cfg.collapse.min_trans_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_trans_len");
                break;
            }

            case 4001: {
                cfg.bubble.max_depth = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_depth");
                break;
            }
            case 4002: {
                cfg.bubble.max_paths = std::string(optarg) == "auto" ? 0 : parse_size_arg_u16_(optarg, argc, argv, optind, "--max_paths");
                break;
            }
            case 4003: {
                cfg.bubble.max_states = parse_size_arg_u64_(optarg, argc, argv, optind, "--max_states");
                break;
            }
            case 4004: {
                cfg.bubble.path_sim = parse_double_arg_(optarg, "--path_sim");
                break;
            }
            case 4005: {
                cfg.bubble.stall_rounds = parse_size_arg_u32_(optarg, argc, argv, optind, "--stall_rounds");
                break;
            }
            case 4006: {
                cfg.bubble.check_complex = false;
                break;
            }
            case 4007: {
                cfg.bubble.cx_branch_deg = parse_size_arg_u16_(optarg, argc, argv, optind, "--cx_branch_deg");
                break;
            }
            case 4008: {
                cfg.bubble.cx_hub_deg = parse_size_arg_u16_(optarg, argc, argv, optind, "--cx_hub_deg");
                break;
            }
            case 4009: {
                cfg.bubble.cx_min_nodes = parse_size_arg_u32_(optarg, argc, argv, optind, "--cx_min_nodes");
                break;
            }
            case 4010: {
                cfg.bubble.cx_min_branches = parse_size_arg_u32_(optarg, argc, argv, optind, "--cx_min_branches");
                break;
            }

            case 5001: {
                cfg.collapse.same_sims = parse_double_list_(read_list_arg_(optarg, argc, argv, optind), "--same_sim");
                break;
            }
            case 5002: {
                cfg.collapse.same_lens = parse_size_list_u32_(read_list_arg_(optarg, argc, argv, optind), "--same_len");
                break;
            }
            case 5003: {
                cfg.collapse.diff_src_lens = parse_size_list_u32_(read_list_arg_(optarg, argc, argv, optind), "--diff_src_len");
                break;
            }
            case 5004: {
                cfg.collapse.diff_sims = parse_double_list_(read_list_arg_(optarg, argc, argv, optind), "--diff_sim");
                break;
            }
            case 5005: {
                cfg.collapse.diff_lens = parse_size_list_u32_(read_list_arg_(optarg, argc, argv, optind), "--diff_len");
                break;
            }
            case 5006: {
                cfg.bubble.homo_paths = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_paths");
                break;
            }
            case 5007: {
                cfg.bubble.homo_k = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_k");
                break;
            }
            case 5008: {
                cfg.bubble.homo_w = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_w");
                break;
            }
            case 5009: {
                cfg.bubble.homo_extend = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_extend");
                break;
            }
            case 5010: {
                cfg.bubble.homo_bits = parse_size_arg_u64_(optarg, argc, argv, optind, "--homo_bits");
                break;
            }
            case 5011: {
                cfg.bubble.homo_hashes = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_hashes");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_collapse(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_collapse(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_collapse(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    if (!cfg.collapse.configFile.empty()) {
        cfg.collapse.input = parse_collapse_config(cfg.collapse.configFile);
    }

    validate_and_print(argc, argv, cfg);

    finalize_opt_cfg(cfg);

    return cfg;
}

void help_msreads(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " msreads -g FILE -i FILE -m FILE ... [options]\n\n"
        << "Find the low-confidence and gap regions and list every sample's reads of them for co-assembly\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE", "final graph from CTG-mode collapse");
    hp.line("-i, --input", "FILE", "collapse input table, to find the p_utg GFA of each sample");
    hp.line("-m, --map", "FILE ...", "all .map.gz files from collapse, including the <prefix>.<sample>.reads.map.gz files");
    hp.line("-p, --prefix", "STR", "output prefix [" + MsReadsOpts().prefix + "]");
    hp.note(" * <prefix>.msreads.regions.tsv: the regions and their boundaries");
    hp.note(" * <prefix>.msreads.samples.tsv: where each sample and haplotype gets the reads of each region needing them");
    hp.note(" * <prefix>.msreads.unitigs.tsv: the unitigs used for each such region");
    hp.note(" * <prefix>.msreads.reads.tsv: the read names of each such region, per sample");

    hp.blank();

    hp.section("Low-confidence search options");
    hp.line("--min_haps", "INT|auto", "a node or link has low support when fewer than INT haplotypes pass through it; auto: 2, or 3 above 4 haplotypes, off below 3 [auto]");
    hp.line("--win", "INT", "each contig is checked in windows of INT bp [" + format_size_arg_(MsReadsOpts().win) + "]");
    hp.line("--step", "INT", "each window starts INT bp after the one before [" + format_size_arg_(MsReadsOpts().step) + "]");
    hp.line("--frac", "FLOAT", "a window is low-confidence when its low-support nodes and links add up to at least FLOAT of its length [" + format_double_(MsReadsOpts().frac) + "]");

    hp.blank();

    hp.section("Region options");
    hp.line("--min_contig", "INT", "leave out contigs shorter than INT bp; give msfix and gapfill the same value [" + format_size_arg_(MsReadsOpts().min_contig) + "]");
    hp.line("--flank", "INT", "widen a region needing reads by up to INT bp of sequence all haplotypes share, on each side [" + format_size_arg_(MsReadsOpts().flank) + "]");
    if (advanced) hp.line("--min_node", "INT", "a node shorter than INT bp never marks the edge of a region [" + std::to_string(MsReadsOpts().min_node) + "]");

    hp.blank();

    if (advanced) {
        hp.section("Read collection options");
        hp.line("--min_reads", "INT", "place a region edge on unitigs that hold at least INT of the edge's reads, else the top ones [" + std::to_string(MsReadsOpts().min_reads) + "]");
        hp.line("--slack", "INT", "also take reads from unitig walks up to INT bp longer than the shortest one [" + format_size_arg_(MsReadsOpts().slack) + "]");
        hp.blank();
    }

    if (advanced) {
        hp.section("Liftover options");
        help_lift_options_(hp, MsReadsOpts().lift, true, false);
        hp.blank();
    }

    hp.section("Misplaced contig options");
    hp.line("--haploid_overlap", "FLOAT", "move a component's shorter haplotype into the longer when under FLOAT of it overlaps; 0 disables [" + format_double_(MsReadsOpts().haploid_overlap) + "]");
    hp.line("--haploid_dup", "FLOAT", "then remove or trim the shorter of two overlapping contigs at least FLOAT similar; 0 disables [" + format_double_(MsReadsOpts().haploid_dup) + "]");
    hp.line("--misplaced_overlap", "FLOAT", "move a contig FLOAT covered by other contigs of its haplotype, and FLOAT free of the other, into a gap of the other; 0 disables [" + format_double_(MsReadsOpts().misplaced_overlap) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_msreads(int argc, char** argv) {
    if (argc < 3) { help_msreads(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::msreads;

    const struct option long_opts[] = {
        {"gfa",        required_argument, nullptr, 'g'},
        {"input",      required_argument, nullptr, 'i'},
        {"map",        required_argument, nullptr, 'm'},
        {"prefix",     required_argument, nullptr, 'p'},

        {"min_haps",   required_argument, nullptr, 1001},
        {"win",        required_argument, nullptr, 1002},
        {"step",       required_argument, nullptr, 1003},
        {"frac",       required_argument, nullptr, 1004},

        {"min_contig", required_argument, nullptr, 2001},
        {"flank",      required_argument, nullptr, 2002},
        {"min_node",   required_argument, nullptr, 2003},

        {"min_reads",  required_argument, nullptr, 3001},
        {"slack",      required_argument, nullptr, 3002},

        {"lift_hops",      required_argument, nullptr, 4001},
        {"lift_branch",    required_argument, nullptr, 4002},
        {"lift_max_steps", required_argument, nullptr, 4003},

        {"haploid_overlap",   required_argument, nullptr, 5001},
        {"haploid_dup",       required_argument, nullptr, 5002},
        {"misplaced_overlap", required_argument, nullptr, 5003},

        {"threads",    required_argument, nullptr, 't'},
        {"help",       no_argument,       nullptr, 'h'},
        {"advanced",   no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:i:m:p:t:hH";

    int idx = 0;
    int c = 0;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.msreads.gfa_file = optarg;
                break;
            }
            case 'i': {
                cfg.msreads.config_file = optarg;
                break;
            }
            case 'm': {
                cfg.msreads.map_files.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.msreads.map_files.emplace_back(argv[optind++]);
                }
                break;
            }
            case 'p': {
                cfg.msreads.prefix = optarg;
                break;
            }
            case 1001: {
                cfg.msreads.min_haps = std::string(optarg) == "auto" ? 0 :
                    parse_size_arg_u32_(optarg, argc, argv, optind, "--min_haps");
                break;
            }
            case 1002: {
                cfg.msreads.win = parse_size_arg_u64_(optarg, argc, argv, optind, "--win");
                break;
            }
            case 1003: {
                cfg.msreads.step = parse_size_arg_u64_(optarg, argc, argv, optind, "--step");
                break;
            }
            case 1004: {
                cfg.msreads.frac = parse_double_arg_(optarg, "--frac");
                break;
            }
            case 2001: {
                cfg.msreads.min_contig = parse_size_arg_u64_(optarg, argc, argv, optind, "--min_contig");
                break;
            }
            case 2002: {
                cfg.msreads.flank = parse_size_arg_u64_(optarg, argc, argv, optind, "--flank");
                break;
            }
            case 2003: {
                cfg.msreads.min_node = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_node");
                break;
            }
            case 3001: {
                cfg.msreads.min_reads = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_reads");
                break;
            }
            case 3002: {
                cfg.msreads.slack = parse_size_arg_u64_(optarg, argc, argv, optind, "--slack");
                break;
            }
            case 4001: {
                cfg.msreads.lift.hops = static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_hops"));
                break;
            }
            case 4002: {
                cfg.msreads.lift.branch = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_branch");
                break;
            }
            case 4003: {
                cfg.msreads.lift.max_steps = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_max_steps");
                break;
            }
            case 5001: {
                cfg.msreads.haploid_overlap = parse_double_arg_(optarg, "--haploid_overlap");
                break;
            }
            case 5002: {
                cfg.msreads.haploid_dup = parse_double_arg_(optarg, "--haploid_dup");
                break;
            }
            case 5003: {
                cfg.msreads.misplaced_overlap = parse_double_arg_(optarg, "--misplaced_overlap");
                break;
            }
            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h': {
                help_msreads(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_msreads(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_msreads(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    if (!cfg.msreads.config_file.empty()) {
        cfg.msreads.input = parse_collapse_config(cfg.msreads.config_file);
    }

    validate_and_print(argc, argv, cfg);
    return cfg;
}

void help_msfix(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " msfix -g FILE -r FILE -a FILE [options]\n\n"
        << "Patch low-confidence stretches with complete-sample haplotypes, else co-assemblies, and add the co-assemblies to the graph\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE", "final graph from CTG-mode collapse, the one given to msreads");
    hp.line("-r, --regions", "FILE", "<prefix>.msreads.regions.tsv from msreads");
    hp.line("-a, --asm", "FILE", "co-assembly table with the columns region, ctg1 and ctg2 (the region's hap1/hap2 p_ctg GFAs)");
    hp.line("-p, --prefix", "STR", "output prefix [" + MsFixOpts().prefix + "]");
    hp.note(" * <prefix>.msfix.{gfa,noseq.gfa}.gz: the patched graph, with co-assemblies as coasm<region>.* P lines");
    hp.note(" * <prefix>.msfix.{collapse.map,paf,all.paf}.gz: the map and alignments of the merged co-assemblies");
    hp.note(" * <prefix>.msfix.tsv: each low-confidence stretch, its replacement and status");

    hp.blank();

    hp.section("Contig options");
    hp.line("--min_contig", "INT", "leave out contigs shorter than INT bp; use the value given to msreads [" + format_size_arg_(MsFixOpts().min_contig) + "]");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");
        hp.blank();
    }

    hp.section("Align options");
    if (advanced) {
        hp.line("-x, --preset", "STR", "minimap2 preset: asm5/asm10/asm20; -k, -w and -z override it [" + CollapseOpts().mm2_preset + "]");
        hp.line("--min_freq", "FLOAT", "ignore the most repetitive FLOAT fraction of minimizers [" + format_double_(MapOpts().min_freq) + "]");
        hp.line("--max_occ", "INT", "ignore minimizers seen more than INT times [" + std::to_string(MapOpts().max_occ) + "]");
    }
    hp.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [" + std::to_string(MsFixOpts().zdrop) + "]");
    hp.line("--min_match", "FLOAT", "keep alignments where at least FLOAT of the aligned bases match [" + format_double_(CollapseOpts().min_matches.back()) + "]");
    hp.line("--min_ali_ratio", "FLOAT", "keep alignments spanning at least FLOAT of the shorter sequence [" + format_double_(CollapseOpts().min_ali_ratios.back()) + "]");
    hp.line("--min_ali_len", "INT", "keep alignments of at least INT bp, or covering --min_cov of a sequence up to INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_ali_len) + "]");
    hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT (at most 60) [" + std::to_string(int(CollapseOpts().min_mapq)) + "]");
    if (advanced) {
        hp.line("--trim_len", "INT", "trim, not drop, the shorter of two overlapping alignments of at least INT bp each [" + format_size_arg_(CollapseOpts().trim_len) + "]");
        hp.line("--trim_ovlp", "FLOAT", "and they overlap by at most FLOAT of the shorter one [" + format_double_(CollapseOpts().trim_ovlp) + "]");
    }

    hp.blank();

    hp.section("Co-assembly options");
    hp.line("--min_cov", "FLOAT", "merge a co-assembled contig only when its alignments near its region cover FLOAT of it [" + format_double_(CollapseOpts().min_covs.back()) + "]");
    hp.line("--ali_flank", "INT", "align a region's co-assembled contigs only to the graph within INT bp of the region [" + format_size_arg_(MsFixOpts().ali_flank) + "]");
    hp.line("--ctg_side", "INT", "also align to divergent contig stretches over INT bp; 0 disables [" + format_size_arg_(MsFixOpts().ctg_side) + "]");
    hp.line("--min_eq", "INT", "merge aligned sequences only along exact matches of at least INT bp [" + std::to_string(CollapseOpts().min_eqs.back()) + "]");
    if (advanced) {
        hp.line("--max_cut_rounds", "INT", "spread cut points between aligned sequences for at most INT rounds [" + std::to_string(CollapseOpts().max_cut_rounds) + "]");
        hp.line("--abnormal_cut", "LEN,COUNT", "drop the cut points between COUNT or more pieces of at most LEN bp in a row [" + std::to_string(CollapseOpts().abnormal_cut_len) + "," + std::to_string(CollapseOpts().abnormal_cut_count) + "]");
        hp.line("--min_trans_len", "INT", "pass a merge on to further aligned sequences only for pieces over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_trans_len) + "]");
    }

    hp.blank();

    hp.section("Misplaced contig options");
    hp.line("--haploid_overlap", "FLOAT", "move a component's shorter haplotype as msreads did; use the value given to msreads [" + format_double_(MsFixOpts().haploid_overlap) + "]");
    hp.line("--haploid_dup", "FLOAT", "remove the duplicates of the moved contigs as msreads did; use the value given to msreads [" + format_double_(MsFixOpts().haploid_dup) + "]");
    hp.line("--misplaced_overlap", "FLOAT", "move the misplaced contigs as msreads did; use the value given to msreads [" + format_double_(MsFixOpts().misplaced_overlap) + "]");

    hp.blank();

    if (advanced) {
        hp.section("Replacement options");
        hp.line("--pair_flank", "INT", "compare a region and up to INT bp around it to pick the replacing haplotypes [" + format_size_arg_(MsFixOpts().pair_flank) + "]");
        hp.line("--genotype_tol", "INT,FLOAT", "let a low-confidence stretch change its length by up to max(INT, FLOAT x length); more needs support >= 2 [" + format_size_arg_(MsFixOpts().genotype_tol_bp) + "," + format_double_(MsFixOpts().genotype_tol_frac) + "]");
        hp.blank();
    }

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_msfix(int argc, char** argv) {
    if (argc < 3) { help_msfix(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::msfix;
    cfg.collapse.ctg_side = cfg.msfix.ctg_side;
    cfg.map.zdrop = cfg.msfix.zdrop;
    cfg.map.zdrop_set = true;

    const struct option long_opts[] = {
        {"gfa",           required_argument, nullptr, 'g'},
        {"regions",       required_argument, nullptr, 'r'},
        {"asm",           required_argument, nullptr, 'a'},
        {"prefix",        required_argument, nullptr, 'p'},

        {"min_contig",    required_argument, nullptr, 1001},

        {"kmer",          required_argument, nullptr, 'k'},
        {"window",        required_argument, nullptr, 'w'},

        {"preset",        required_argument, nullptr, 'x'},
        {"min_freq",      required_argument, nullptr, 2001},
        {"max_occ",       required_argument, nullptr, 2002},
        {"zdrop",         required_argument, nullptr, 'z'},
        {"min_match",     required_argument, nullptr, 2003},
        {"min_ali_ratio", required_argument, nullptr, 2004},
        {"min_ali_len",   required_argument, nullptr, 2005},
        {"min_mapq",      required_argument, nullptr, 2006},
        {"trim_len",      required_argument, nullptr, 2007},
        {"trim_ovlp",     required_argument, nullptr, 2008},

        {"min_cov",       required_argument, nullptr, 3001},
        {"ali_flank",     required_argument, nullptr, 3002},
        {"ctg_side",      required_argument, nullptr, 3003},
        {"min_eq",        required_argument, nullptr, 3004},
        {"max_cut_rounds", required_argument, nullptr, 3005},
        {"abnormal_cut",  required_argument, nullptr, 3006},
        {"min_trans_len", required_argument, nullptr, 3007},

        {"haploid_overlap",   required_argument, nullptr, 4001},
        {"haploid_dup",       required_argument, nullptr, 4002},
        {"misplaced_overlap", required_argument, nullptr, 4003},

        {"pair_flank",    required_argument, nullptr, 5001},
        {"genotype_tol",  required_argument, nullptr, 5002},

        {"threads",       required_argument, nullptr, 't'},
        {"help",          no_argument,       nullptr, 'h'},
        {"advanced",      no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:r:a:p:k:w:x:z:t:hH";

    int idx = 0;
    int c = 0;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.msfix.gfa_file = optarg;
                break;
            }
            case 'r': {
                cfg.msfix.regions_file = optarg;
                break;
            }
            case 'a': {
                cfg.msfix.asm_file = optarg;
                break;
            }
            case 'p': {
                cfg.msfix.prefix = optarg;
                break;
            }
            case 1001: {
                cfg.msfix.min_contig = parse_size_arg_u64_(optarg, argc, argv, optind, "--min_contig");
                break;
            }
            case 'k': {
                cfg.global.kmerLen = std::max(1, parse_int_arg_(optarg, "--kmer"));
                break;
            }
            case 'w': {
                cfg.global.minimizerW = std::max(1, parse_int_arg_(optarg, "--window"));
                break;
            }
            case 'x': {
                cfg.collapse.mm2_preset = optarg;
                break;
            }
            case 2001: {
                cfg.map.min_freq = parse_double_arg_(optarg, "--min_freq");
                break;
            }
            case 2002: {
                cfg.map.max_occ = parse_int_arg_(optarg, "--max_occ");
                break;
            }
            case 'z': {
                cfg.map.zdrop = std::max(1, parse_int_arg_(optarg, "--zdrop"));
                cfg.map.zdrop_set = true;
                break;
            }
            case 2003: {
                cfg.collapse.min_matches = {parse_double_arg_(optarg, "--min_match")};
                break;
            }
            case 2004: {
                cfg.collapse.min_ali_ratios = {parse_double_arg_(optarg, "--min_ali_ratio")};
                break;
            }
            case 2005: {
                cfg.collapse.min_ali_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_ali_len");
                break;
            }
            case 2006: {
                const uint32_t value = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                if (value > 60) {
                    error_stream() << "--min_mapq must be <= 60\n";
                    std::exit(1);
                }
                cfg.collapse.min_mapq = static_cast<uint8_t>(value);
                break;
            }
            case 2007: {
                cfg.collapse.trim_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--trim_len");
                break;
            }
            case 2008: {
                cfg.collapse.trim_ovlp = parse_double_arg_(optarg, "--trim_ovlp");
                break;
            }
            case 3001: {
                cfg.collapse.min_covs = {parse_double_arg_(optarg, "--min_cov")};
                break;
            }
            case 3002: {
                cfg.msfix.ali_flank = parse_size_arg_u64_(optarg, argc, argv, optind, "--ali_flank");
                break;
            }
            case 3003: {
                cfg.collapse.ctg_side = parse_size_arg_u32_(optarg, argc, argv, optind, "--ctg_side");
                break;
            }
            case 3004: {
                cfg.collapse.min_eqs = {static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--min_eq"))};
                break;
            }
            case 3005: {
                cfg.collapse.max_cut_rounds = parse_size_arg_u16_(optarg, argc, argv, optind, "--max_cut_rounds");
                break;
            }
            case 3006: {
                parse_abnormal_cut_(read_list_arg_(optarg, argc, argv, optind), cfg.collapse);
                break;
            }
            case 3007: {
                cfg.collapse.min_trans_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_trans_len");
                break;
            }
            case 4001: {
                cfg.msfix.haploid_overlap = parse_double_arg_(optarg, "--haploid_overlap");
                break;
            }
            case 4002: {
                cfg.msfix.haploid_dup = parse_double_arg_(optarg, "--haploid_dup");
                break;
            }
            case 4003: {
                cfg.msfix.misplaced_overlap = parse_double_arg_(optarg, "--misplaced_overlap");
                break;
            }
            case 5001: {
                cfg.msfix.pair_flank = parse_size_arg_u64_(optarg, argc, argv, optind, "--pair_flank");
                break;
            }
            case 5002: {
                const std::string list = read_list_arg_(optarg, argc, argv, optind);
                const size_t comma = list.find(',');
                if (comma == std::string::npos || list.find(',', comma + 1) != std::string::npos) {
                    error_stream() << "invalid --genotype_tol, expected INT,FLOAT, got: " << list << "\n";
                    std::exit(1);
                }
                cfg.msfix.genotype_tol_bp = parse_size_arg_(list.substr(0, comma).c_str(), "--genotype_tol");
                cfg.msfix.genotype_tol_frac = parse_double_arg_(list.substr(comma + 1).c_str(), "--genotype_tol");
                break;
            }
            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h': {
                help_msfix(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_msfix(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_msfix(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);
    finalize_opt_cfg(cfg);
    return cfg;
}

void help_gapfill(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " gapfill -g FILE [options]\n\n"
        << "Fill each sample's contig gaps with sequence other samples support, and write the final haplotypes\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE", "graph from CTG-mode collapse or from msfix; with --trio, the whole collapse graph");
    hp.line("-p, --prefix", "STR", "output prefix [" + GapfillOpts().prefix + "]");
    hp.note(" * <prefix>.<sample>.hap{1,2}.gapfill.{gfa,noseq.gfa}.gz: each sample's filled haplotypes");
    hp.note(" * <prefix>.primary.hap{1,2}.gapfill.{gfa,noseq.gfa}.gz: the best sample per component");
    hp.note(" * <prefix>.primary.hap{1,2}.lowQ.gapfill.{gfa,noseq.gfa}.gz: low-quality primary contigs");
    hp.note(" * <prefix>.gapfill.{tsv,relocations.tsv,html}: filled and scaffolded gaps, moved contig ends, report");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");
        hp.blank();

        hp.section("Align options");
        hp.line("-x, --preset", "STR", "minimap2 preset: asm5/asm10/asm20/sr/lr:hq; -k, -w and -z override it [" + CollapseOpts().mm2_preset + "]");
        hp.line("--min_freq", "FLOAT", "ignore the most repetitive FLOAT fraction of minimizers [" + format_double_(MapOpts().min_freq) + "]");
        hp.line("--max_occ", "INT", "ignore minimizers seen more than INT times [" + std::to_string(MapOpts().max_occ) + "]");
        hp.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [" + std::to_string(MapOpts().zdrop) + "]");
        hp.line("--min_match", "FLOAT", "keep alignments where at least FLOAT of the aligned bases match [" + format_double_(GapfillOpts().min_match) + "]");
        hp.line("--min_ali_ratio", "FLOAT", "keep alignments spanning at least FLOAT of the shorter sequence [" + format_double_(GapfillOpts().min_ali_ratio) + "]");
        hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT (at most 60) [" + std::to_string(GapfillOpts().min_mapq) + "]");
        hp.blank();

        hp.section("Bubble options");
        hp.line("--max_depth", "INT", "walk at most INT nodes inside one bubble or a trio haplotype's gap [" + std::to_string(GapfillOpts().max_depth) + "]");
        hp.line("--max_paths", "INT|auto", "keep at most INT paths per bubble; auto: two per sample, at least 20 [auto]");
        hp.line("--max_states", "INT", "stop a bubble search, or drop a trio haplotype's gap walk, after INT search steps [" + std::to_string(GapfillOpts().max_states) + "]");
        hp.line("--path_sim", "FLOAT", "group paths at least FLOAT similar into one allele [" + format_double_(GapfillOpts().path_sim) + "]");
        hp.line("--stall_rounds", "INT", "stop searching a bubble after INT rounds find no new path [" + std::to_string(GapfillOpts().stall_rounds) + "]");
        hp.blank();
    }

    hp.section("Phase options");
    hp.line("--trio", "PAT,MAT", "father and mother of the --full_phase children; needs a graph from collapse --repeat_mask 0,0,0");
    hp.line("--full_phase", "STR ...", "trio-binned children, each haplotype from one parent; needs --trio");
    hp.line("--part_phase", "STR ...", "Hi-C or Pore-C phased samples, coasm for co-assemblies phased the same way, or all: every sample and co-assembly; joins may move contigs between haplotypes");
    hp.line("--phase_prob", "FLOAT", "join --part_phase contigs only where at least FLOAT of the phase sites at each end agree with the bridge; 0 disables [" + format_double_(GapfillOpts().phase_prob) + "]");
    hp.line("--phase_guides", "INT", "join --part_phase contigs only where bridges from at least INT other --part_phase samples pass --phase_prob [" + std::to_string(GapfillOpts().phase_guides) + "]");
    if (advanced) {
        hp.line("--phase_len", "INT", "phase sites and the phase score use bubbles whose paths are all at most INT bp [" + format_size_arg_(GapfillOpts().phase_len) + "]");
        hp.line("--phase_win", "INT", "rank the bridges of a gap by their bubbles within INT bp of each end (phase score) [" + format_size_arg_(GapfillOpts().phase_win) + "]");
        hp.line("--phase_sites", "INT", "judge --phase_prob by the nearest INT phase sites at each gap end [" + std::to_string(GapfillOpts().phase_sites) + "]");
    }
    hp.line("--utg_votes", "INT", "join primary phase blocks linked by at least INT unitigs of other samples, none disagreeing; off on a male's chrX and chrY and where the primary is a --part_phase sample; 0 disables (no PB) [" + std::to_string(GapfillOpts().utg_votes) + "]");

    hp.blank();

    hp.section("Gap options");
    hp.line("--min_contig", "INT", "leave out contigs shorter than INT bp when filling and scaffolding gaps; move primary ones to lowQ [" + format_size_arg_(GapfillOpts().min_contig) + "]");
    hp.line("--max_gap", "INT", "fill gaps of at most INT bp; msfix co-assemblies may bridge larger ones [" + format_size_arg_(GapfillOpts().max_gap) + "]");
    hp.line("--scaffold_n", "INT", "put INT N's between neighbouring contigs that no fill joins and that overlap by at most --max_overlap; not for --part_phase samples; 0 disables [" + format_size_arg_(GapfillOpts().scaffold_n) + "]");
    if (advanced) {
        hp.line("--max_discard", "INT", "cut at most INT bp off either contig of a gap [" + format_size_arg_(GapfillOpts().max_discard) + "]");
        hp.line("--max_overlap", "FLOAT", "join two contigs that overlap by at most FLOAT of the shorter one [" + format_double_(GapfillOpts().max_overlap) + "]");
        hp.line("--min_shared", "INT", "a bridging contig shares at least INT bp with each side [" + format_size_arg_(GapfillOpts().min_shared) + "]");
        hp.line("--span_sim", "FLOAT", "prefer joins spanned by the sample's other haplotype, FLOAT similar to each side [" + format_double_(GapfillOpts().span_sim) + "]");
    }

    hp.blank();

    if (advanced) {
        hp.section("Misassembly options");
        hp.line("--misasm_len", "INT", "check contig ends whose last INT bp or more have low support [" + format_size_arg_(GapfillOpts().misasm_len) + "]");
        hp.line("--min_cov", "FLOAT", "move such an end only to the one other component covering FLOAT of it [" + format_double_(GapfillOpts().min_cov) + "]");
        hp.line("--min_haps", "INT|auto", "a node has low support when fewer than INT haplotypes pass through it; auto: 2, or 3 above 4 haplotypes, off below 3 [auto]");
        hp.line("--ctg_side", "INT", "also let such ends move to divergent contig stretches over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().ctg_side) + "]");
        hp.blank();

        hp.section("Deduplication options");
        hp.line("--dedup_sim", "FLOAT", "treat a contig as a copy when FLOAT of it matches a filled gap or larger contigs [" + format_double_(GapfillOpts().dedup_sim) + "]");
        hp.line("--dedup_len", "INT", "put primary components up to INT bp on the haplotype that lacks them; lowQ if it has them [" + format_size_arg_(GapfillOpts().dedup_len) + "]");
        hp.blank();
    }

    hp.section("Mutation options");
    hp.line("--vcf_sample", "STR", "use the contigs of sample STR as the VCF reference (with --trio: the child) [" + GapfillOpts().vcf_sample + "]");
    hp.line("--vcf_coord", "STR", "VCF positions after gap filling (gapfill) or on the input contigs (original) [" + GapfillOpts().vcf_coord + "]");
    hp.line("--mosaic_freq", "FLOAT", "mark VCF alleles carried by at most FLOAT of the samples as mosaic; 0 disables [" + format_double_(GapfillOpts().mosaic_freq) + "]");
    if (advanced) {
        hp.line("--mosaic_flank", "INT", "in the mosaic GFA, keep only the variants within INT bp of mosaic sites [" + format_size_arg_(GapfillOpts().mosaic_flank) + "]");
        hp.line("--repeat_mask", "INT,INT,INT", "with --trio, a difference from the parent only inside a tandem repeat is not de novo: min length, max unit length, max mismatches; 0,0,0 disables [" + std::to_string(GapfillOpts().repeat_mask_min_len) + "," + std::to_string(GapfillOpts().repeat_mask_max_period) + "," + std::to_string(GapfillOpts().repeat_mask_max_mismatch) + "]");
    }

    hp.blank();

    hp.section("Misplaced contig options");
    hp.line("--haploid_overlap", "FLOAT", "move a component's shorter haplotype into the longer when under FLOAT of it overlaps; 0 disables [" + format_double_(GapfillOpts().haploid_overlap) + "]");
    if (advanced) hp.line("--haploid_dup", "FLOAT", "then (also for --haploid_xy) remove or trim the shorter of two overlapping contigs at least FLOAT similar; 0 disables [" + format_double_(GapfillOpts().haploid_dup) + "]");
    hp.line("--misplaced_overlap", "FLOAT", "move a contig FLOAT covered by other contigs of its haplotype, and FLOAT free of the other, into a gap of the other; 0 disables [" + format_double_(GapfillOpts().misplaced_overlap) + "]");
    hp.line("--haploid_xy", "INT", "a sample with INT bp of chrY is male: put its chrX and chrY each on one haplotype; 0 disables [" + format_size_arg_(GapfillOpts().haploid_xy) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_gapfill(int argc, char** argv) {
    if (argc < 3) { help_gapfill(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::gapfill;

    const struct option long_opts[] = {
        {"gfa",                    required_argument, nullptr, 'g'},
        {"prefix",                 required_argument, nullptr, 'p'},

        {"kmer",                   required_argument, nullptr, 'k'},
        {"window",                 required_argument, nullptr, 'w'},

        {"preset",                 required_argument, nullptr, 'x'},
        {"min_freq",               required_argument, nullptr, 2001},
        {"max_occ",                required_argument, nullptr, 2002},
        {"zdrop",                  required_argument, nullptr, 'z'},
        {"min_match",              required_argument, nullptr, 2003},
        {"min_ali_ratio",          required_argument, nullptr, 2004},
        {"min_mapq",               required_argument, nullptr, 2005},

        {"max_depth",              required_argument, nullptr, 3001},
        {"max_paths",              required_argument, nullptr, 3002},
        {"max_states",             required_argument, nullptr, 3003},
        {"path_sim",               required_argument, nullptr, 3004},
        {"stall_rounds",           required_argument, nullptr, 3005},

        {"trio",                   required_argument, nullptr, 4001},
        {"full_phase",             required_argument, nullptr, 4002},
        {"part_phase",             required_argument, nullptr, 4003},
        {"phase_len",              required_argument, nullptr, 4004},
        {"phase_win",              required_argument, nullptr, 4005},
        {"phase_prob",             required_argument, nullptr, 4006},
        {"phase_guides",           required_argument, nullptr, 4007},
        {"utg_votes",              required_argument, nullptr, 4008},
        {"phase_sites",            required_argument, nullptr, 4009},

        {"min_contig",             required_argument, nullptr, 5001},
        {"max_gap",                required_argument, nullptr, 5002},
        {"max_overlap",            required_argument, nullptr, 5003},
        {"min_shared",             required_argument, nullptr, 5004},
        {"span_sim",               required_argument, nullptr, 5005},
        {"max_discard",            required_argument, nullptr, 5006},
        {"scaffold_n",             required_argument, nullptr, 5007},

        {"misasm_len",             required_argument, nullptr, 6001},
        {"min_cov",                required_argument, nullptr, 6002},
        {"min_haps",               required_argument, nullptr, 6003},
        {"ctg_side",               required_argument, nullptr, 6004},

        {"dedup_sim",              required_argument, nullptr, 7001},
        {"dedup_len",              required_argument, nullptr, 7002},

        {"vcf_sample",             required_argument, nullptr, 8001},
        {"vcf_coord",              required_argument, nullptr, 8002},
        {"mosaic_freq",            required_argument, nullptr, 8003},
        {"mosaic_flank",           required_argument, nullptr, 8004},
        {"repeat_mask",            required_argument, nullptr, 8005},

        {"haploid_overlap",        required_argument, nullptr, 9001},
        {"haploid_dup",            required_argument, nullptr, 9002},
        {"misplaced_overlap",      required_argument, nullptr, 9003},
        {"haploid_xy",             required_argument, nullptr, 9004},

        {"threads",                required_argument, nullptr, 't'},
        {"debug",                  no_argument,       nullptr, 'd'},
        {"help",                   no_argument,       nullptr, 'h'},
        {"advanced",               no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:p:k:w:x:z:t:dhH";

    int idx = 0;
    int c = 0;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.gapfill.gfa_file = optarg;
                break;
            }
            case 'p': {
                cfg.gapfill.prefix = optarg;
                break;
            }
            case 'k': {
                cfg.global.kmerLen = std::max(1, parse_int_arg_(optarg, "--kmer"));
                break;
            }
            case 'w': {
                cfg.global.minimizerW = std::max(1, parse_int_arg_(optarg, "--window"));
                break;
            }
            case 'x': {
                cfg.gapfill.mm2_preset = optarg;
                break;
            }
            case 2001: {
                cfg.map.min_freq = parse_double_arg_(optarg, "--min_freq");
                break;
            }
            case 2002: {
                cfg.map.max_occ = parse_int_arg_(optarg, "--max_occ");
                break;
            }
            case 'z': {
                cfg.map.zdrop = std::max(1, parse_int_arg_(optarg, "--zdrop"));
                cfg.map.zdrop_set = true;
                break;
            }
            case 2003: {
                cfg.gapfill.min_match = parse_double_arg_(optarg, "--min_match");
                break;
            }
            case 2004: {
                cfg.gapfill.min_ali_ratio = parse_double_arg_(optarg, "--min_ali_ratio");
                break;
            }
            case 2005: {
                const uint32_t value = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                if (value > 60) {
                    error_stream() << "--min_mapq must be <= 60\n";
                    std::exit(1);
                }
                cfg.gapfill.min_mapq = static_cast<uint8_t>(value);
                break;
            }
            case 3001: {
                cfg.gapfill.max_depth = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_depth");
                break;
            }
            case 3002: {
                cfg.gapfill.max_paths = std::string(optarg) == "auto" ? 0 : parse_size_arg_u16_(optarg, argc, argv, optind, "--max_paths");
                break;
            }
            case 3003: {
                cfg.gapfill.max_states = parse_size_arg_u64_(optarg, argc, argv, optind, "--max_states");
                break;
            }
            case 3004: {
                cfg.gapfill.path_sim = parse_double_arg_(optarg, "--path_sim");
                break;
            }
            case 3005: {
                cfg.gapfill.stall_rounds = parse_size_arg_u32_(optarg, argc, argv, optind, "--stall_rounds");
                break;
            }

            case 4001: {
                read_name_list_(optarg, argc, argv, optind, cfg.gapfill.trio);
                break;
            }
            case 4002: {
                parse_sample_list_(optarg, argc, argv, optind, cfg.gapfill.full_phase);
                break;
            }
            case 4003: {
                parse_sample_list_(optarg, argc, argv, optind, cfg.gapfill.part_phase);
                break;
            }
            case 4004: {
                cfg.gapfill.phase_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--phase_len");
                break;
            }
            case 4005: {
                cfg.gapfill.phase_win = parse_size_arg_u64_(optarg, argc, argv, optind, "--phase_win");
                break;
            }
            case 4006: {
                cfg.gapfill.phase_prob = parse_double_arg_(optarg, "--phase_prob");
                break;
            }
            case 4007: {
                cfg.gapfill.phase_guides = parse_size_arg_u32_(optarg, argc, argv, optind, "--phase_guides");
                break;
            }
            case 4008: {
                cfg.gapfill.utg_votes = parse_size_arg_u32_(optarg, argc, argv, optind, "--utg_votes");
                break;
            }
            case 4009: {
                cfg.gapfill.phase_sites = parse_size_arg_u32_(optarg, argc, argv, optind, "--phase_sites");
                break;
            }
            case 5001: {
                cfg.gapfill.min_contig = parse_size_arg_u64_(optarg, argc, argv, optind, "--min_contig");
                break;
            }
            case 5002: {
                cfg.gapfill.max_gap = parse_size_arg_u64_(optarg, argc, argv, optind, "--max_gap");
                break;
            }
            case 5003: {
                cfg.gapfill.max_overlap = parse_double_arg_(optarg, "--max_overlap");
                break;
            }
            case 5004: {
                cfg.gapfill.min_shared = parse_size_arg_u64_(optarg, argc, argv, optind, "--min_shared");
                break;
            }
            case 5005: {
                cfg.gapfill.span_sim = parse_double_arg_(optarg, "--span_sim");
                break;
            }
            case 5006: {
                cfg.gapfill.max_discard = parse_size_arg_u64_(optarg, argc, argv, optind, "--max_discard");
                break;
            }
            case 5007: {
                cfg.gapfill.scaffold_n = parse_size_arg_u64_(optarg, argc, argv, optind, "--scaffold_n");
                break;
            }
            case 6001: {
                cfg.gapfill.misasm_len = parse_size_arg_u64_(optarg, argc, argv, optind, "--misasm_len");
                break;
            }
            case 6002: {
                cfg.gapfill.min_cov = parse_double_arg_(optarg, "--min_cov");
                break;
            }
            case 6003: {
                cfg.gapfill.min_haps = std::string(optarg) == "auto" ? 0 :
                    parse_size_arg_u32_(optarg, argc, argv, optind, "--min_haps");
                break;
            }
            case 6004: {
                cfg.collapse.ctg_side = parse_size_arg_u32_(optarg, argc, argv, optind, "--ctg_side");
                break;
            }

            case 7001: {
                cfg.gapfill.dedup_sim = parse_double_arg_(optarg, "--dedup_sim");
                break;
            }
            case 7002: {
                cfg.gapfill.dedup_len = parse_size_arg_u64_(optarg, argc, argv, optind, "--dedup_len");
                break;
            }
            case 8001: {
                cfg.gapfill.vcf_sample = optarg;
                break;
            }
            case 8002: {
                cfg.gapfill.vcf_coord = optarg;
                break;
            }
            case 8003: {
                cfg.gapfill.mosaic_freq = parse_double_arg_(optarg, "--mosaic_freq");
                break;
            }
            case 8004: {
                cfg.gapfill.mosaic_flank = parse_size_arg_u64_(optarg, argc, argv, optind, "--mosaic_flank");
                break;
            }
            case 8005: {
                parse_repeat_mask_(read_list_arg_(optarg, argc, argv, optind), cfg.gapfill);
                break;
            }
            case 9001: {
                cfg.gapfill.haploid_overlap = parse_double_arg_(optarg, "--haploid_overlap");
                break;
            }
            case 9002: {
                cfg.gapfill.haploid_dup = parse_double_arg_(optarg, "--haploid_dup");
                break;
            }
            case 9003: {
                cfg.gapfill.misplaced_overlap = parse_double_arg_(optarg, "--misplaced_overlap");
                break;
            }
            case 9004: {
                cfg.gapfill.haploid_xy = parse_size_arg_u64_(optarg, argc, argv, optind, "--haploid_xy");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_gapfill(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_gapfill(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_gapfill(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);
    finalize_opt_cfg(cfg);
    return cfg;
}

void help_file2map(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " file2map -i FILE ... [options]\n\n"
        << "Convert PAF alignments or GFA read placements (A lines) to .map files for liftover and mapq_boost\n\n"
        << "PAF input notes:\n"
        << "  * Make the PAF with minimap2 -c, one alignment per region, e.g.\n"
        << "    minimap2 -t8 --eqx -cx asm5 --secondary=no reference.fa query.fa -o aln.paf\n"
        << "  * Reference and query names must differ (e.g. chr1_ref and chr1_qry)\n"
        << "    and must not contain ':', '-' or '+', which the .map format uses.\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-i, --input", "FILE ...", "input PAF/GFA file(s)");
    hp.note(" * files ending in .gfa or .gfa.gz are read as GFA, others as PAF");
    hp.line("-o, --output", "FILE", "output .map file [stdout]");

    hp.blank();

    hp.section("PAF options");
    hp.line("--all", "", "use all PAF records, not only primary ones (tp:A:P)");
    hp.line("--min_ali_len", "INT", "use PAF records of at least INT bp [" + format_size_arg_(File2mapOpts().min_ali_len) + "]");
    hp.line("--min_mapq", "INT", "use PAF records with mapping quality at least INT (at most 60) [" + std::to_string(File2mapOpts().min_mapq) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_file2map(int argc, char** argv) {
    if (argc < 3) { help_file2map(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::file2map;

    const struct option long_opts[] = {
        {"input",       required_argument, nullptr, 'i'},
        {"output",      required_argument, nullptr, 'o'},

        {"all",         no_argument,       nullptr, 1001},
        {"min_ali_len", required_argument, nullptr, 1002},
        {"min_mapq",    required_argument, nullptr, 1003},

        {"threads",     required_argument, nullptr, 't'},
        {"help",        no_argument,       nullptr, 'h'},
        {"advanced",    no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "i:o:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'i': {
                cfg.file2map.input_files.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.file2map.input_files.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'o': {
                cfg.file2map.output_file = optarg;
                break;
            }
            case 1001: {
                cfg.file2map.paf_primary_only = false;
                break;
            }
            case 1002: {
                cfg.file2map.min_ali_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_ali_len");
                break;
            }
            case 1003: {
                cfg.file2map.min_mapq = parse_int_arg_(optarg, "--min_mapq");
                break;
            }
            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_file2map(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_file2map(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    if (cfg.file2map.output_file.empty()) cfg.file2map.output_file = "-";

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_mapq_boost(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    static const char* kTail =
        "    | liftasm mapq_boost -m merge.map \\\n"
        "    | samtools view -b -q 10 -o out.boost.bam\n";

    out
        << "Usage: " << argv[0] << " mapq_boost -m FILE ... [options]\n\n"
        << "Raise MAPQ that is low only because the read matches sequence the haplotypes share, per the .map files\n\n"
        << "Input requirements (IMPORTANT):\n"
        << "  * Keep all alignments of each read: secondary records, or alternative hits in tags\n"
        << "    (e.g. BWA's XA). A low MAPQ can only be checked when its competing hits are visible.\n"
        << "  * Keep the records of each read together, as aligners write them; if unsure, run\n"
        << "    `samtools sort -n`. --name_check stops if the input is not sorted by read name.\n\n"
        << "Example pipeline:\n"
        << "  # BWA\n"
        << "  bwa mem HG002.hap1_hap2.fa read.1.fq.gz read.2.fq.gz \\\n"
        << kTail
        << "  # HISAT2\n"
        << "  hisat2 -x INDEX -1 read.1.fq.gz -2 read.2.fq.gz \\\n"
        << kTail
        << "  # STAR\n"
        << "  STAR --genomeDir ./ --readFilesIn read.1.fq.gz read.2.fq.gz --readFilesCommand zcat \\\n"
        << "       --outSAMtype BAM Unsorted --outStd BAM_Unsorted \\\n"
        << kTail
        << "  # minimap2 (Pore-C; large -N required due to many secondary alignments)\n"
        << "  minimap2 -ax map-ont -N 1000 HG002.hap1_hap2.fa pore-c.fq.gz \\\n"
        << kTail;

    hp.blank();

    hp.section("Input/Output");
    hp.line("-m, --map", "FILE ...", "coordinate map file(s) from collapse, file2map or deoverlap");
    hp.line("-i, --input", "FILE", "input SAM/BAM [stdin]");
    hp.line("-o, --output", "FILE", "output SAM/BAM, chosen by file extension; stdout is SAM [stdout]");
    hp.line("-g, --genome", "FILE", "reference FASTA of the alignments, to find cut sites; needs -e");
    hp.note(" * for enzyme-cut data such as Hi-C, Pore-C, CiFi");

    hp.blank();

    hp.section("Boost options");
    if (advanced) hp.line("--batch", "INT", "read about INT alignments per batch; more uses more memory [" + std::to_string(MapqBoostOpts().batch) + "]");
    hp.line("--mapq_low", "INT", "only alignments with MAPQ at most INT get a new MAPQ [" + std::to_string(int(MapqBoostOpts().mapq_low)) + "]");
    hp.line("--mapq_cap", "INT", "cap the new MAPQ at INT [" + std::to_string(int(MapqBoostOpts().mapq_cap)) + "]");
    hp.line("--name_check", "", "stop with an error if the input is not sorted by read name");

    hp.blank();

    hp.section("Liftover options");
    help_lift_options_(hp, MapqBoostOpts().lift, advanced, true);

    hp.blank();

    hp.section("Grouping options");
    hp.line("--sub_ovlp_frac", "FLOAT", "group alignments overlapping by FLOAT of the shorter one on the read [" + format_double_(MapqBoostOpts().sub_ovlp_frac) + "]");
    hp.note(" * the alignments of a group compete for the same part of the read");

    if (advanced) {
        hp.blank();
        hp.section("Ranking options");
        hp.line("--scale_mapq", "FLOAT", "MAPQ that earns half of --weight_mapq [" + format_double_(MapqBoostOpts().scale_mapq) + "]");
        hp.line("--scale_rs", "FLOAT", "cut-site distance (bp) that halves its part of the site score [" + format_double_(MapqBoostOpts().scale_rs) + "]");
        hp.line("--scale_as", "FLOAT", "AS that earns half of --weight_as [" + format_double_(MapqBoostOpts().scale_as) + "]");
        hp.line("--scale_ml", "FLOAT", "match length (bp) that earns half of --weight_ml [" + format_double_(MapqBoostOpts().scale_ml) + "]");
        hp.line("--scale_nm", "FLOAT", "NM that costs half of --weight_nm [" + format_double_(MapqBoostOpts().scale_nm) + "]");
        hp.line("--weight_mapq", "FLOAT", "weight of the MAPQ [" + format_double_(MapqBoostOpts().weight_mapq) + "]");
        hp.line("--weight_rs", "FLOAT", "weight of closeness to cut sites (with -g/-e) [" + format_double_(MapqBoostOpts().weight_rs) + "]");
        hp.line("--weight_as", "FLOAT", "weight of the alignment score (AS) [" + format_double_(MapqBoostOpts().weight_as) + "]");
        hp.line("--weight_ml", "FLOAT", "weight of the match length [" + format_double_(MapqBoostOpts().weight_ml) + "]");
        hp.line("--weight_nm", "FLOAT", "penalty weight of the edit distance (NM) [" + format_double_(MapqBoostOpts().weight_nm) + "]");
        hp.line("--close_as_eps", "FLOAT", "only alignments with AS within FLOAT x the boosted one's AS compete [" + format_double_(MapqBoostOpts().close_as_eps) + "]");
    }

    hp.blank();

    hp.section("Restriction-site options (optional)");
    hp.line("-e, --enzyme", "STR ...", "restriction enzyme sites, with the cut marked '^'; needs -g");
    hp.note(" * e.g. G^AATTC  A^AGCTT  G^ANTC");
    hp.line("--rc", "", "also search the reverse complement of each site");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("--io_threads", "INT", "threads for reading and writing SAM/BAM [" + std::to_string(GlobalOpts().IOthreads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_mapq_boost(int argc, char** argv) {
    if (argc < 3) { help_mapq_boost(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::mapq_boost;

    const struct option long_opts[] = {
        {"map",             required_argument, nullptr, 'm'},
        {"input",           required_argument, nullptr, 'i'},
        {"output",          required_argument, nullptr, 'o'},
        {"genome",          required_argument, nullptr, 'g'},

        {"batch",           required_argument, nullptr, 1001},
        {"mapq_low",        required_argument, nullptr, 1002},
        {"mapq_cap",        required_argument, nullptr, 1003},
        {"name_check",      no_argument,       nullptr, 1004},

        {"lift_hops",       required_argument, nullptr, 2001},
        {"lift_branch",     required_argument, nullptr, 2002},
        {"lift_min_len",    required_argument, nullptr, 2003},
        {"lift_min_frac",   required_argument, nullptr, 2004},
        {"lift_max_steps",  required_argument, nullptr, 2005},

        {"sub_ovlp_frac",   required_argument, nullptr, 3001},
        {"scale_mapq",      required_argument, nullptr, 3002},
        {"scale_rs",        required_argument, nullptr, 3003},
        {"scale_as",        required_argument, nullptr, 3004},
        {"scale_ml",        required_argument, nullptr, 3005},
        {"scale_nm",        required_argument, nullptr, 3006},
        {"weight_mapq",     required_argument, nullptr, 3007},
        {"weight_rs",       required_argument, nullptr, 3008},
        {"weight_as",       required_argument, nullptr, 3009},
        {"weight_ml",       required_argument, nullptr, 3010},
        {"weight_nm",       required_argument, nullptr, 3011},
        {"close_as_eps",    required_argument, nullptr, 3012},

        {"enzyme",          required_argument, nullptr, 'e'},
        {"rc",              no_argument,       nullptr, 4001},

        {"threads",         required_argument, nullptr, 't'},
        {"io_threads",      required_argument, nullptr, 5001},
        {"debug",           no_argument,       nullptr, 'd'},
        {"help",            no_argument,       nullptr, 'h'},
        {"advanced",        no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "m:i:o:g:e:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'm': {
                cfg.mapq_boost.mapFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.mapq_boost.mapFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'i': {
                cfg.mapq_boost.input_file = optarg;
                break;
            }
            case 'o': {
                cfg.mapq_boost.output_file = optarg;
                break;
            }
            case 'g': {
                cfg.ressit.genome_file = optarg;
                break;
            }

            case 1001: {
                cfg.mapq_boost.batch = parse_size_arg_u32_(optarg, argc, argv, optind, "--batch");
                break;
            }
            case 1002: {
                cfg.mapq_boost.mapq_low = (uint8_t)std::clamp(parse_int_arg_(optarg, "--mapq_low"), 0, 255);
                break;
            }
            case 1003: {
                cfg.mapq_boost.mapq_cap = (uint8_t)std::clamp(parse_int_arg_(optarg, "--mapq_cap"), 0, 255);
                break;
            }
            case 1004: {
                cfg.mapq_boost.name_check = true;
                break;
            }

            case 2001: {
                cfg.mapq_boost.lift.hops = std::max(1, parse_int_arg_(optarg, "--lift_hops"));
                break;
            }
            case 2002: {
                cfg.mapq_boost.lift.branch = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_branch");
                break;
            }
            case 2003: {
                cfg.mapq_boost.lift.min_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_min_len");
                break;
            }
            case 2004: {
                cfg.mapq_boost.lift.min_frac = std::max(0.0, parse_double_arg_(optarg, "--lift_min_frac"));
                break;
            }
            case 2005: {
                cfg.mapq_boost.lift.max_steps = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_max_steps");
                break;
            }

            case 3001: {
                cfg.mapq_boost.sub_ovlp_frac = std::max(0.0, parse_double_arg_(optarg, "--sub_ovlp_frac"));
                break;
            }
            case 3002: {
                cfg.mapq_boost.scale_mapq = std::max(1.0, parse_double_arg_(optarg, "--scale_mapq"));
                break;
            }
            case 3003: {
                cfg.mapq_boost.scale_rs = std::max(1.0, parse_double_arg_(optarg, "--scale_rs"));
                break;
            }
            case 3004: {
                cfg.mapq_boost.scale_as = std::max(1.0, parse_double_arg_(optarg, "--scale_as"));
                break;
            }
            case 3005: {
                cfg.mapq_boost.scale_ml = std::max(1.0, parse_double_arg_(optarg, "--scale_ml"));
                break;
            }
            case 3006: {
                cfg.mapq_boost.scale_nm = std::max(1.0, parse_double_arg_(optarg, "--scale_nm"));
                break;
            }
            case 3007: {
                cfg.mapq_boost.weight_mapq = std::max(1.0, parse_double_arg_(optarg, "--weight_mapq"));
                break;
            }
            case 3008: {
                cfg.mapq_boost.weight_rs = std::max(1.0, parse_double_arg_(optarg, "--weight_rs"));
                break;
            }
            case 3009: {
                cfg.mapq_boost.weight_as = std::max(1.0, parse_double_arg_(optarg, "--weight_as"));
                break;
            }
            case 3010: {
                cfg.mapq_boost.weight_ml = std::max(1.0, parse_double_arg_(optarg, "--weight_ml"));
                break;
            }
            case 3011: {
                cfg.mapq_boost.weight_nm = std::max(1.0, parse_double_arg_(optarg, "--weight_nm"));
                break;
            }
            case 3012: {
                cfg.mapq_boost.close_as_eps = std::max(1e-6, parse_double_arg_(optarg, "--close_as_eps"));
                break;
            }

            case  'e': {
                read_name_list_(optarg, argc, argv, optind, cfg.ressit.enzymes);
                break;
            }
            case 4001: {
                cfg.ressit.scan_revcomp = true;
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 5001: {
                cfg.global.IOthreads = std::max(1, parse_int_arg_(optarg, "--io_threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_mapq_boost(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_mapq_boost(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_mapq_boost(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    if (cfg.mapq_boost.input_file.empty())  cfg.mapq_boost.input_file  = "-";
    if (cfg.mapq_boost.output_file.empty()) cfg.mapq_boost.output_file = "-";

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_liftover(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " liftover -m FILE ... -b FILE [options]\n\n"
        << "Lift BED intervals over with .map files from collapse, file2map or deoverlap\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-m, --map", "FILE ...", "coordinate map file(s) from collapse, file2map or deoverlap");
    hp.line("--paf", "FILE", "also lift directly through this PAF (optional)");
    hp.note(" * must contain the cg tag (minimap2 -c); secondary records are skipped");
    hp.line("-b, --bed", "FILE", "BED file to lift over; not needed with --check");
    hp.line("-o, --output", "FILE", "output BED file [stdout]");
    hp.line("-r, --ref", "FILE", "FASTA/FASTQ of the source and target contigs; needed with --check");

    hp.blank();

    hp.section("Map options");
    hp.line("--regex", "STR", "keep only hits whose contig name matches STR");
    hp.note(" * \"h\\d+tg\" to match h1tg, h2tg, ...");
    hp.line("--min_frac", "FLOAT", "report a map hit only if it covers at least FLOAT of the interval [" + format_double_(LiftoverOpts().min_frac) + "]");
    if (advanced) {
        hp.line("--flank_win", "INT", "also lift through mapped flanks, searched INT bp at a time [" + format_size_arg_(LiftoverOpts().flank_win) + "]");
        hp.note(" * for intervals the maps miss, e.g. insertions; such results end in _ext");
        hp.line("--max_flank", "INT", "search at most INT bp beyond each BED end for a mapped flank [" + format_size_arg_(LiftoverOpts().max_flank) + "]");
        hp.line("--max_gap_diff", "INT", "pair two flanks only if source and target spacing differ by at most INT bp [" + format_size_arg_(LiftoverOpts().max_gap_diff) + "]");
        hp.line("--max_hits", "INT", "keep at most INT _ext results per interval [" + std::to_string(LiftoverOpts().max_hits) + "]");
    }

    hp.blank();

    hp.section("PAF options");
    hp.line("--min_ali_len", "INT", "use PAF records of at least INT bp [" + format_size_arg_(LiftoverOpts().min_ali_len) + "]");
    hp.line("--min_mapq", "INT", "use PAF records with mapping quality at least INT (at most 60) [" + std::to_string(LiftoverOpts().min_mapq) + "]");

    hp.blank();

    hp.section("Check options");
    hp.line("--check", "", "check the maps: lift windows of each -r sequence and compare bases");
    hp.note(" * no BED or PAF is used; the summary goes to the log");
    if (advanced) {
        hp.line("--check_win", "INT", "lift and compare windows of INT bp [" + format_size_arg_(LiftoverOpts().check_win) + "]");
        hp.line("--check_step", "INT", "start a window every INT bp [" + format_size_arg_(LiftoverOpts().check_step) + "]");
        hp.line("--max_examples", "INT", "print at most INT examples of differences [" + std::to_string(LiftoverOpts().max_examples) + "]");
    }
    hp.blank();

    hp.section("Liftover options");
    help_lift_options_(hp, LiftoverOpts().lift, advanced, true);

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_liftover(int argc, char** argv) {
    if (argc < 3) { help_liftover(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::liftover;

    const struct option long_opts[] = {
        {"map",            required_argument, nullptr, 'm'},
        {"paf",            required_argument, nullptr, 0001},
        {"bed",            required_argument, nullptr, 'b'},
        {"output",         required_argument, nullptr, 'o'},
        {"ref",            required_argument, nullptr, 'r'},

        {"regex",          required_argument, nullptr, 1001},
        {"min_frac",       required_argument, nullptr, 1002},
        {"flank_win",      required_argument, nullptr, 1003},
        {"max_flank",      required_argument, nullptr, 1004},
        {"max_gap_diff",   required_argument, nullptr, 1005},
        {"max_hits",       required_argument, nullptr, 1006},

        {"min_ali_len",    required_argument, nullptr, 2001},
        {"min_mapq",       required_argument, nullptr, 2002},

        {"check",          no_argument,       nullptr, 3001},
        {"check_win",      required_argument, nullptr, 3003},
        {"check_step",     required_argument, nullptr, 3004},
        {"max_examples",   required_argument, nullptr, 3002},

        {"lift_hops",      required_argument, nullptr, 4001},
        {"lift_branch",    required_argument, nullptr, 4002},
        {"lift_min_len",   required_argument, nullptr, 4003},
        {"lift_min_frac",  required_argument, nullptr, 4004},
        {"lift_max_steps", required_argument, nullptr, 4005},

        {"threads",        required_argument, nullptr, 't'},
        {"help",           no_argument,       nullptr, 'h'},
        {"advanced",       no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "m:b:o:r:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'm': {
                cfg.liftover.mapFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.liftover.mapFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 0001: {
                cfg.liftover.pafFile = optarg;
                break;
            }
            case 'b': {
                cfg.liftover.bedFile = optarg;
                break;
            }
            case 'o': {
                cfg.liftover.outFile = optarg;
                break;
            }
            case 'r': {
                cfg.liftover.referenceFile = optarg;
                break;
            }

            case 1001: {
                cfg.liftover.regex = optarg;
                break;
            }
            case 1002: {
                cfg.liftover.min_frac = std::max(0.0, std::min(1.0, parse_double_arg_(optarg, "--min_frac")));
                break;
            }
            case 1003: {
                cfg.liftover.flank_win = parse_size_arg_u32_(optarg, argc, argv, optind, "--flank_win");
                break;
            }
            case 1004: {
                cfg.liftover.max_flank = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_flank");
                break;
            }
            case 1005: {
                cfg.liftover.max_gap_diff = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_gap_diff");
                break;
            }
            case 1006: {
                cfg.liftover.max_hits = parse_size_arg_u16_(optarg, argc, argv, optind, "--max_hits");
                break;
            }

            case 2001: {
                cfg.liftover.min_ali_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_ali_len");
                break;
            }
            case 2002: {
                cfg.liftover.min_mapq = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                break;
            }

            case 3001: {
                cfg.liftover.check = true;
                break;
            }
            case 3003: {
                cfg.liftover.check_win = parse_size_arg_u32_(optarg, argc, argv, optind, "--check_win");
                break;
            }
            case 3004: {
                cfg.liftover.check_step = parse_size_arg_u32_(optarg, argc, argv, optind, "--check_step");
                break;
            }
            case 3002: {
                cfg.liftover.max_examples = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_examples");
                break;
            }

            case 4001: {
                cfg.liftover.lift.hops = std::max(1, parse_int_arg_(optarg, "--lift_hops"));
                break;
            }
            case 4002: {
                cfg.liftover.lift.branch = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_branch");
                break;
            }
            case 4003: {
                cfg.liftover.lift.min_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_min_len");
                break;
            }
            case 4004: {
                cfg.liftover.lift.min_frac = std::max(0.0, parse_double_arg_(optarg, "--lift_min_frac"));
                break;
            }
            case 4005: {
                cfg.liftover.lift.max_steps = parse_size_arg_u32_(optarg, argc, argv, optind, "--lift_max_steps");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h': {
                help_liftover(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_liftover(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_liftover(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    if (cfg.liftover.outFile.empty())  cfg.liftover.outFile = "-";

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_clean(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " clean -g UTG.gfa -c CTG1.gfa CTG2.gfa [options]\n\n"
        << "Remove UTG links joining unitigs whose reads lie on different contigs (beta)\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE", "input UTG GFA with read placements (A lines)");
    hp.line("-c, --ctg", "FILE ...", "contig GFA file(s) built from the same reads, e.g. hap1 and hap2");
    hp.note(" * contigs joined by links count as one contig");
    hp.line("-p, --prefix", "STR", "output prefix [" + CleanOpts().prefix + "]");
    hp.note(" * <prefix>.clean.{gfa.gz,noseq.gfa.gz,reads.tsv}");

    hp.blank();

    hp.section("Cleaning options");
    hp.line("--min_reads", "INT", "remove a link only when both its unitigs hold INT or more reads found in the contigs [" + std::to_string(CleanOpts().min_reads) + "]");
    hp.line("--min_purity", "FLOAT", "and FLOAT of those reads lie on one contig, a different contig for each unitig [" + format_double_(CleanOpts().min_purity) + "]");
    hp.line("--min_comp_overlap", "FLOAT", "and those two contigs share less than FLOAT of the smaller one's unitigs [" + format_double_(CleanOpts().min_comp_overlap) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_clean(int argc, char** argv) {
    if (argc < 3) { help_clean(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::clean;

    const struct option long_opts[] = {
        {"gfa",              required_argument, nullptr, 'g'},
        {"ctg",              required_argument, nullptr, 'c'},
        {"prefix",           required_argument, nullptr, 'p'},

        {"min_reads",        required_argument, nullptr, 1001},
        {"min_purity",       required_argument, nullptr, 1002},
        {"min_comp_overlap", required_argument, nullptr, 1003},

        {"threads",          required_argument, nullptr, 't'},
        {"debug",            no_argument,       nullptr, 'd'},
        {"help",             no_argument,       nullptr, 'h'},
        {"advanced",         no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:c:p:t:dhH";

    int idx = 0;
    int c = 0;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.clean.utg_file = optarg;
                break;
            }
            case 'c':{
                cfg.clean.ctg_files.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.clean.ctg_files.emplace_back(argv[optind++]);
                }
                break;
            }
            case 'p': {
                cfg.clean.prefix = optarg;
                break;
            }

            case 1001: {
                cfg.clean.min_reads = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_reads");
                break;
            }
            case 1002: {
                cfg.clean.min_purity = parse_double_arg_(optarg, "--min_purity");
                break;
            }
            case 1003: {
                cfg.clean.min_comp_overlap = parse_double_arg_(optarg, "--min_comp_overlap");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_clean(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_clean(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_clean(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);
    return cfg;
}

void help_stat(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " stat -g FILE ...\n\n"
        << "Print the node, link, path and read placement counts and node lengths of GFA files\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s), summed into one report");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_stat(int argc, char** argv) {
    if (argc < 3) { help_stat(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::stat;

    const struct option long_opts[] = {
        {"gfa",      required_argument, nullptr, 'g'},

        {"threads",  required_argument, nullptr, 't'},
        {"help",     no_argument,       nullptr, 'h'},
        {"advanced", no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.stat.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.stat.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_stat(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_stat(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_seq(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " seq -g FILE ... -p FILE [options]\n\n"
        << "Write the sequence of each path listed in a file (one per line) as FASTA\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-p, --path", "FILE", "text file, one path per line");
    hp.note(" * '>S1<S2>S3', 'S1+,S2-,S3+', or 'S1<TAB>+/-<TAB>LEN' to walk LEN bp");
    hp.line("-o, --output", "FILE", "output FASTA file [stdout]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_seq(int argc, char** argv) {
    if (argc < 3) { help_seq(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::seq;

    const struct option long_opts[] = {
        {"gfa",       required_argument, nullptr, 'g'},
        {"path",      required_argument, nullptr, 'p'},
        {"output",    required_argument, nullptr, 'o'},

        {"threads",   required_argument, nullptr, 't'},
        {"help",      no_argument,       nullptr, 'h'},
        {"advanced",  no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:p:o:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.seq.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.seq.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'p': {
                cfg.seq.pathFile = optarg;
                break;
            }
            case 'o': {
                cfg.seq.outFile = optarg;
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_seq(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_seq(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_bubble(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " bubble -g FILE ... [options]\n\n"
        << "Find bubbles in GFA graphs and write them as GFA, and as VCF with --vcf_sample\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-n, --name", "STR ...", "sample name of each GFA, in the same order");
    hp.note(" * default: the names inside a liftasm GFA, else the file name prefix");
    hp.line("-p, --prefix", "STR", "output prefix [" + BubbleOpts().prefix + "]");
    hp.note(" * <prefix>.bubbles.{gfa,noseq.gfa}.gz");

    hp.blank();

    hp.section("Mutation options");
    hp.line("--vcf_sample", "STR", "also write the VCF, with the contigs (P lines) of sample STR as its reference");
    hp.note(" * <prefix>.<STR>.hap{1,2}.bubbles.vcf.gz");
    hp.line("--mosaic_freq", "FLOAT", "mark VCF alleles carried by at most FLOAT of the samples as mosaic; 0 disables [" + format_double_(BubbleOpts().mosaic_freq) + "]");

    hp.blank();

    hp.section("Bubble options");
    if (advanced) hp.line("--max_depth", "INT", "walk at most INT nodes inside one bubble [" + std::to_string(BubbleOpts().max_depth) + "]");
    hp.line("--max_paths", "INT|auto", "keep at most INT paths per bubble; auto: two per sample, at least 20 [auto]");
    if (advanced) hp.line("--max_states", "INT", "stop searching a bubble after INT search steps [" + std::to_string(BubbleOpts().max_states) + "]");
    if (advanced) hp.line("--path_sim", "FLOAT", "group paths at least FLOAT similar into one allele [" + format_double_(BubbleOpts().path_sim) + "]");
    if (advanced) hp.line("--stall_rounds", "INT", "stop searching a bubble after INT rounds find no new path [" + std::to_string(BubbleOpts().stall_rounds) + "]");
    hp.line("--min_bubble_len", "INT", "write only bubbles of at least INT bp to the GFA; 0 disables [" + format_size_arg_(BubbleOpts().min_bubble_len) + "]");
    hp.line("--min_bubble_nodes", "INT", "write only bubbles of at least INT nodes to the GFA; 0 disables [" + std::to_string(BubbleOpts().min_bubble_nodes) + "]");
    hp.line("--keep_nested", "", "also write bubbles inside larger ones");
    if (advanced) {
        hp.line("--no_cx", "", "do not flag complex regions (CX:i:1)");
        hp.line("--cx_branch_deg", "INT", "nodes with at least INT links count as branches [" + std::to_string(BubbleOpts().cx_branch_deg) + "]");
        hp.line("--cx_hub_deg", "INT", "nodes with at least INT links count as hubs [" + std::to_string(BubbleOpts().cx_hub_deg) + "]");
        hp.line("--cx_min_nodes", "INT", "a complex region has at least INT nodes, or a hub [" + std::to_string(BubbleOpts().cx_min_nodes) + "]");
        hp.line("--cx_min_branches", "INT", "a complex region has at least INT branches [" + std::to_string(BubbleOpts().cx_min_branches) + "]");

        hp.blank();

        hp.section("Homologous path options");
        hp.line("--same_sim", "FLOAT", "report two paths leaving one node when they are at least FLOAT similar [" + format_double_(BubbleOpts().same_sim) + "]");
        hp.note(" * written as TP:Z:homo records next to the bubbles");
        hp.line("--same_len", "INT", "and when each is at least INT bp [" + format_size_arg_(BubbleOpts().same_len) + "]");
        hp.line("--diff_src_len", "INT", "compare paths from two start nodes only when both nodes are at least INT bp [" + format_size_arg_(BubbleOpts().diff_src_len) + "]");
        hp.line("--diff_sim", "FLOAT", "report two paths from two start nodes when they are at least FLOAT similar [" + format_double_(BubbleOpts().diff_sim) + "]");
        hp.line("--diff_len", "INT", "and when each is at least INT bp [" + format_size_arg_(BubbleOpts().diff_len) + "]");
        hp.line("--homo_paths", "INT", "search at most INT paths from each start node [" + std::to_string(BubbleOpts().homo_paths) + "]");
        hp.line("--homo_k", "INT", "k-mer length of the minimizers for comparing paths [" + std::to_string(BubbleOpts().homo_k) + "]");
        hp.line("--homo_w", "INT", "minimizer window for comparing paths [" + std::to_string(BubbleOpts().homo_w) + "]");
        hp.line("--homo_extend", "INT", "extend paths by INT bp per round [" + format_size_arg_(BubbleOpts().homo_extend) + "]");
        hp.line("--homo_bits", "INT", "Bloom filter size per compared path in bits; more bits, fewer false matches [" + std::to_string(BubbleOpts().homo_bits) + "]");
        hp.line("--homo_hashes", "INT", "hash functions per Bloom filter [" + std::to_string(BubbleOpts().homo_hashes) + "]");
    }

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_bubble(int argc, char** argv) {
    if (argc < 3) { help_bubble(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::bubble;

    const struct option long_opts[] = {
        {"gfa",             required_argument, nullptr, 'g'},
        {"name",            required_argument, nullptr, 'n'},
        {"prefix",          required_argument, nullptr, 'p'},
        {"vcf_sample",      required_argument, nullptr, 0001},
        {"mosaic_freq",     required_argument, nullptr, 0002},

        {"max_depth",       required_argument, nullptr, 1001},
        {"max_paths",       required_argument, nullptr, 1002},
        {"max_states",      required_argument, nullptr, 1003},
        {"path_sim",        required_argument, nullptr, 1004},
        {"stall_rounds",    required_argument, nullptr, 1005},
        {"min_bubble_len",  required_argument, nullptr, 1006},
        {"min_bubble_nodes",required_argument, nullptr, 1007},
        {"keep_nested",     no_argument,       nullptr, 1008},
        {"no_cx",           no_argument,       nullptr, 1009},
        {"cx_branch_deg",   required_argument, nullptr, 1010},
        {"cx_hub_deg",      required_argument, nullptr, 1011},
        {"cx_min_nodes",    required_argument, nullptr, 1012},
        {"cx_min_branches", required_argument, nullptr, 1013},

        {"same_sim",        required_argument, nullptr, 2001},
        {"same_len",        required_argument, nullptr, 2002},
        {"diff_src_len",    required_argument, nullptr, 2003},
        {"diff_sim",        required_argument, nullptr, 2004},
        {"diff_len",        required_argument, nullptr, 2005},
        {"homo_paths",      required_argument, nullptr, 2006},
        {"homo_k",          required_argument, nullptr, 2007},
        {"homo_w",          required_argument, nullptr, 2008},
        {"homo_extend",     required_argument, nullptr, 2009},
        {"homo_bits",       required_argument, nullptr, 2010},
        {"homo_hashes",     required_argument, nullptr, 2011},

        {"threads",         required_argument, nullptr, 't'},
        {"debug",           no_argument,       nullptr, 'd'},
        {"help",            no_argument,       nullptr, 'h'},
        {"advanced",        no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:n:p:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.bubble.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.bubble.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'n': {
                read_name_list_(optarg, argc, argv, optind, cfg.bubble.gfaNames);
                break;
            }
            case 'p': {
                cfg.bubble.prefix = optarg;
                break;
            }
            case 0001: {
                cfg.bubble.vcf_sample = optarg;
                break;
            }
            case 0002: {
                cfg.bubble.mosaic_freq = parse_double_arg_(optarg, "--mosaic_freq");
                break;
            }

            case 1001: {
                cfg.bubble.max_depth = parse_size_arg_u32_(optarg, argc, argv, optind, "--max_depth");
                break;
            }
            case 1002: {
                cfg.bubble.max_paths = std::string(optarg) == "auto" ? 0 : parse_size_arg_u16_(optarg, argc, argv, optind, "--max_paths");
                break;
            }
            case 1003: {
                cfg.bubble.max_states = parse_size_arg_u64_(optarg, argc, argv, optind, "--max_states");
                break;
            }
            case 1004: {
                cfg.bubble.path_sim = parse_double_arg_(optarg, "--path_sim");
                break;
            }
            case 1005: {
                cfg.bubble.stall_rounds = parse_size_arg_u32_(optarg, argc, argv, optind, "--stall_rounds");
                break;
            }
            case 1006: {
                cfg.bubble.min_bubble_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_bubble_len");
                break;
            }
            case 1007: {
                cfg.bubble.min_bubble_nodes = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_bubble_nodes");
                break;
            }
            case 1008: {
                cfg.bubble.keep_nested = true;
                break;
            }
            case 1009: {
                cfg.bubble.check_complex = false;
                break;
            }
            case 1010: {
                cfg.bubble.cx_branch_deg = parse_size_arg_u16_(optarg, argc, argv, optind, "--cx_branch_deg");
                break;
            }
            case 1011: {
                cfg.bubble.cx_hub_deg = parse_size_arg_u16_(optarg, argc, argv, optind, "--cx_hub_deg");
                break;
            }
            case 1012: {
                cfg.bubble.cx_min_nodes = parse_size_arg_u32_(optarg, argc, argv, optind, "--cx_min_nodes");
                break;
            }
            case 1013: {
                cfg.bubble.cx_min_branches = parse_size_arg_u32_(optarg, argc, argv, optind, "--cx_min_branches");
                break;
            }

            case 2001: {
                cfg.bubble.same_sim = parse_double_arg_(optarg, "--same_sim");
                break;
            }
            case 2002: {
                cfg.bubble.same_len = parse_size_arg_u64_(optarg, argc, argv, optind, "--same_len");
                break;
            }
            case 2003: {
                cfg.bubble.diff_src_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--diff_src_len");
                break;
            }
            case 2004: {
                cfg.bubble.diff_sim = parse_double_arg_(optarg, "--diff_sim");
                break;
            }
            case 2005: {
                cfg.bubble.diff_len = parse_size_arg_u64_(optarg, argc, argv, optind, "--diff_len");
                break;
            }
            case 2006: {
                cfg.bubble.homo_paths = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_paths");
                break;
            }
            case 2007: {
                cfg.bubble.homo_k = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_k");
                break;
            }
            case 2008: {
                cfg.bubble.homo_w = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_w");
                break;
            }
            case 2009: {
                cfg.bubble.homo_extend = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_extend");
                break;
            }
            case 2010: {
                cfg.bubble.homo_bits = parse_size_arg_u64_(optarg, argc, argv, optind, "--homo_bits");
                break;
            }
            case 2011: {
                cfg.bubble.homo_hashes = parse_size_arg_u32_(optarg, argc, argv, optind, "--homo_hashes");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_bubble(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_bubble(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_bubble(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_augment(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " augment -g FILE -v FILE [options]\n\n"
        << "Add the ALT alleles of a VCF to a GFA as bubbles\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE", "input GFA file");
    hp.note(" * overlaps between nodes are removed as in deoverlap, with the index/align options");
    hp.line("-v, --vcf", "FILE", "input VCF or VCF.GZ on the GFA nodes (CHROM = node name)");
    hp.note(" * ALT alleles must be sequences; GT gives SN tags, INFO/MT gives VT:Z tags");
    hp.line("-p, --prefix", "STR", "output prefix [" + AugmentOpts().prefix + "]");
    hp.note(" * <prefix>.augment.{gfa,noseq.gfa,map}.gz");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");
        hp.blank();
    }

    if (advanced) {
        hp.section("Align options");
        hp.line("-x, --preset", "STR", "minimap2 preset: asm5/asm10/asm20/sr/lr:hq; -k, -w and -z override it [" + CollapseOpts().mm2_preset + "]");
        hp.line("--use_wfa", "", "align with WFA instead of minimap2 (not implemented yet)");
        hp.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [" + std::to_string(MapOpts().extendOpts.dyn_zdrop) + "]");
        hp.line("--min_match", "FLOAT", "keep alignments where at least FLOAT of the aligned bases match [" + format_double_(CollapseOpts().min_match) + "]");
        hp.line("--min_ali_ratio", "FLOAT", "keep alignments spanning at least FLOAT of the shorter sequence [" + format_double_(CollapseOpts().min_ali_ratio) + "]");
        hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT (at most 60) [" + std::to_string(int(CollapseOpts().min_mapq)) + "]");
        hp.blank();
    }

    if (advanced) {
        hp.section("Collapse options");
        hp.line("--min_eq", "INT", "merge aligned sequences only along exact matches of at least INT bp [" + std::to_string(CollapseOpts().min_eq) + "]");
        hp.line("--max_cut_rounds", "INT", "spread cut points between aligned sequences for at most INT rounds [" + std::to_string(CollapseOpts().max_cut_rounds) + "]");
        hp.line("--abnormal_cut", "LEN,COUNT", "drop the cut points between COUNT or more pieces of at most LEN bp in a row [" + std::to_string(CollapseOpts().abnormal_cut_len) + "," + std::to_string(CollapseOpts().abnormal_cut_count) + "]");
        hp.line("--min_trans_len", "INT", "pass a merge on to further aligned sequences only for pieces over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_trans_len) + "]");
        hp.blank();
    }

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_augment(int argc, char** argv) {
    if (argc < 3) { help_augment(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::augment;
    const struct option long_opts[] = {
        {"gfa",           required_argument, nullptr, 'g'},
        {"vcf",           required_argument, nullptr, 'v'},
        {"prefix",        required_argument, nullptr, 'p'},

        {"kmer",          required_argument, nullptr, 'k'},
        {"window",        required_argument, nullptr, 'w'},

        {"preset",        required_argument, nullptr, 'x'},
        {"use_wfa",       no_argument,       nullptr, 2001},
        {"zdrop",         required_argument, nullptr, 'z'},
        {"min_match",     required_argument, nullptr, 2002},
        {"min_ali_ratio", required_argument, nullptr, 2003},
        {"min_mapq",      required_argument, nullptr, 2004},

        {"min_eq",        required_argument, nullptr, 3001},
        {"max_cut_rounds", required_argument, nullptr, 3002},
        {"abnormal_cut",  required_argument, nullptr, 3003},
        {"min_trans_len", required_argument, nullptr, 3004},

        {"threads",       required_argument, nullptr, 't'},
        {"debug",         no_argument,       nullptr, 'd'},
        {"help",          no_argument,       nullptr, 'h'},
        {"advanced",      no_argument,      nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:v:p:k:w:x:z:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.augment.gfa_file = optarg;
                break;
            }
            case 'v': {
                cfg.augment.vcf_file = optarg;
                break;
            }
            case 'p': {
                cfg.augment.prefix = optarg;
                break;
            }
            case 'k': {
                cfg.global.kmerLen = std::max(1, parse_int_arg_(optarg, "--kmer"));
                break;
            }
            case 'w': {
                cfg.global.minimizerW = std::max(1, parse_int_arg_(optarg, "--window"));
                break;
            }

            case 'x': {
                cfg.collapse.mm2_preset = optarg;
                break;
            }
            case 2001: {
                cfg.map.use_wfa = true;
                break;
            }
            case 'z': {
                cfg.map.zdrop = std::max(1, parse_int_arg_(optarg, "--zdrop"));
                cfg.map.zdrop_set = true;
                break;
            }
            case 2002: {
                cfg.collapse.min_match = std::max(0.0, parse_double_arg_(optarg, "--min_match"));
                break;
            }
            case 2003: {
                cfg.collapse.min_ali_ratio = std::max(0.0, parse_double_arg_(optarg, "--min_ali_ratio"));
                break;
            }
            case 2004: {
                const uint32_t value = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                if (value > 60) { error_stream() << "--min_mapq must be <= 60\n"; std::exit(1); }
                cfg.collapse.min_mapq = static_cast<uint8_t>(value);
                break;
            }

            case 3001: {
                cfg.collapse.min_eq = static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--min_eq"));
                break;
            }
            case 3002: {
                cfg.collapse.max_cut_rounds = parse_size_arg_u16_(optarg, argc, argv, optind, "--max_cut_rounds");
                break;
            }
            case 3003: {
                parse_abnormal_cut_(read_list_arg_(optarg, argc, argv, optind), cfg.collapse);
                break;
            }
            case 3004: {
                cfg.collapse.min_trans_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_trans_len");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_augment(output_stream(), argv, false);
                std::exit(0);
            }
            case 'H': {
                help_augment(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_augment(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }
    validate_and_print(argc, argv, cfg);
    finalize_opt_cfg(cfg);
    return cfg;
}

void help_deoverlap(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " deoverlap -g FILE ... [options]\n\n"
        << "Remove the overlaps between linked nodes of GFAs, e.g. hifiasm p_utg\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-n, --name", "STR ...", "sample name of each GFA, in the same order");
    hp.note(" * default: the names inside a liftasm GFA, else the file name prefix");
    hp.line("-p, --prefix", "STR", "output prefix [" + CollapseOpts().prefix + "]");
    hp.note(" * <prefix>.deoverlap.{gfa,noseq.gfa,map}.gz");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");
        hp.blank();
    }

    hp.section("Align options");
    if (advanced) {
        hp.line("-x, --preset", "STR", "minimap2 preset: asm5/asm10/asm20/sr/lr:hq; -k, -w and -z override it [" + CollapseOpts().mm2_preset + "]");
        hp.line("--use_wfa", "", "align with WFA instead of minimap2 (not implemented yet)");
        hp.line("--min_freq", "FLOAT", "ignore the most repetitive FLOAT fraction of minimizers [" + format_double_(MapOpts().min_freq) + "]");
        hp.line("--max_occ", "INT", "ignore minimizers seen more than INT times [" + std::to_string(MapOpts().max_occ) + "]");
        hp.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [" + std::to_string(MapOpts().extendOpts.dyn_zdrop) + "]");
    }
    hp.line("--min_match", "FLOAT", "keep alignments where at least FLOAT of the aligned bases match [" + format_double_(CollapseOpts().min_match) + "]");
    hp.line("--min_ali_ratio", "FLOAT", "keep alignments spanning at least FLOAT of the shorter sequence [" + format_double_(CollapseOpts().min_ali_ratio) + "]");
    hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT (at most 60) [" + std::to_string(int(CollapseOpts().min_mapq)) + "]");
    if (advanced) {
        hp.line("--trim_len", "INT", "trim, not drop, the shorter of two overlapping alignments of at least INT bp each [" + format_size_arg_(CollapseOpts().trim_len) + "]");
        hp.line("--trim_ovlp", "FLOAT", "and they overlap by at most FLOAT of the shorter one [" + format_double_(CollapseOpts().trim_ovlp) + "]");
    }

    hp.blank();

    if (advanced) {
        hp.section("Collapse options");
        hp.line("--min_eq", "INT", "merge aligned sequences only along exact matches of at least INT bp [" + std::to_string(CollapseOpts().min_eq) + "]");
        hp.line("--max_cut_rounds", "INT", "spread cut points between aligned sequences for at most INT rounds [" + std::to_string(CollapseOpts().max_cut_rounds) + "]");
        hp.line("--abnormal_cut", "LEN,COUNT", "drop the cut points between COUNT or more pieces of at most LEN bp in a row [" + std::to_string(CollapseOpts().abnormal_cut_len) + "," + std::to_string(CollapseOpts().abnormal_cut_count) + "]");
        hp.line("--min_trans_len", "INT", "pass a merge on to further aligned sequences only for pieces over INT bp; 0 disables [" + format_size_arg_(CollapseOpts().min_trans_len) + "]");
        hp.blank();
    }

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_deoverlap(int argc, char** argv) {
    if (argc < 3) { help_deoverlap(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::deoverlap;

    const struct option long_opts[] = {
        {"gfa",          required_argument, nullptr, 'g'},
        {"name",         required_argument, nullptr, 'n'},
        {"prefix",       required_argument, nullptr, 'p'},

        {"kmer",         required_argument, nullptr, 'k'},
        {"window",       required_argument, nullptr, 'w'},

        {"preset",       required_argument, nullptr, 'x'},
        {"use_wfa",      no_argument,       nullptr, 2001},
        {"min_freq",     required_argument, nullptr, 2002},
        {"max_occ",      required_argument, nullptr, 2003},
        {"zdrop",        required_argument, nullptr, 'z'},
        {"min_match",    required_argument, nullptr, 2004},
        {"min_ali_ratio",required_argument, nullptr, 2005},
        {"min_mapq",     required_argument, nullptr, 2006},
        {"trim_len",      required_argument, nullptr, 2007},
        {"trim_ovlp",     required_argument, nullptr, 2008},

        {"min_eq",       required_argument, nullptr, 3001},
        {"max_cut_rounds", required_argument, nullptr, 3002},
        {"abnormal_cut", required_argument, nullptr, 3003},
        {"min_trans_len",required_argument, nullptr, 3004},

        {"threads",      required_argument, nullptr, 't'},
        {"debug",        no_argument,       nullptr, 'd'},
        {"help",         no_argument,       nullptr, 'h'},
        {"advanced",     no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:n:p:k:w:x:z:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.collapse.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.collapse.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'n': {
                read_name_list_(optarg, argc, argv, optind, cfg.collapse.gfaNames);
                break;
            }
            case 'p': {
                cfg.collapse.prefix = optarg;
                break;
            }

            case 'k': {
                cfg.global.kmerLen = std::max(1, parse_int_arg_(optarg, "--kmer"));
                break;
            }
            case 'w': {
                cfg.global.minimizerW = std::max(1, parse_int_arg_(optarg, "--window"));
                break;
            }

            case 'x': {
                cfg.collapse.mm2_preset = optarg;
                break;
            }
            case 2001: {
                cfg.map.use_wfa = true;
                break;
            }
            case 2002: {
                cfg.map.min_freq = parse_double_arg_(optarg, "--min_freq");
                break;
            }
            case 2003: {
                cfg.map.max_occ = parse_int_arg_(optarg, "--max_occ");
                break;
            }
            case 'z': {
                cfg.map.zdrop = std::max(1, parse_int_arg_(optarg, "--zdrop"));
                cfg.map.zdrop_set = true;
                break;
            }
            case 2004: {
                cfg.collapse.min_match = std::max(0.0, parse_double_arg_(optarg, "--min_match"));
                break;
            }
            case 2005: {
                cfg.collapse.min_ali_ratio = std::max(0.0, parse_double_arg_(optarg, "--min_ali_ratio"));
                break;
            }
            case 2006: {
                const uint32_t v = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_mapq");
                if (v > 60) {
                    error_stream() << "--min_mapq must be <= 60\n";
                    std::exit(1);
                }
                cfg.collapse.min_mapq = static_cast<uint8_t>(v);
                break;
            }
            case 2007: {
                cfg.collapse.trim_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--trim_len");
                break;
            }
            case 2008: {
                cfg.collapse.trim_ovlp = parse_double_arg_(optarg, "--trim_ovlp");
                break;
            }

            case 3001: {
                cfg.collapse.min_eq = static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--min_eq"));
                break;
            }
            case 3002: {
                cfg.collapse.max_cut_rounds = parse_size_arg_u16_(optarg, argc, argv, optind, "--max_cut_rounds");
                break;
            }
            case 3003: {
                parse_abnormal_cut_(read_list_arg_(optarg, argc, argv, optind), cfg.collapse);
                break;
            }
            case 3004: {
                cfg.collapse.min_trans_len = parse_size_arg_u32_(optarg, argc, argv, optind, "--min_trans_len");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true; break;
            }
            case 'h': {
                help_deoverlap(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_deoverlap(output_stream(), argv, true);
                std::exit(0);
            }
            default : {
                help_deoverlap(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    finalize_opt_cfg(cfg);

    return cfg;
}

void help_gfa2fa(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " gfa2fa -g FILE ... [options]\n\n"
        << "Write the GFA nodes to FASTA, padding nodes under --min_len with sequence of linked nodes\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-o, --output", "FILE", "output FASTA file [stdout]");

    hp.blank();

    hp.section("FASTA options");
    hp.line("--min_len", "INT", "pad nodes shorter than INT bp; 0 disables [" + std::to_string(Gfa2FaOpts().min_len_xbp) + "]");
    hp.line("--extend", "INT", "pad with up to INT bp of linked-node sequence on each side [" + std::to_string(Gfa2FaOpts().extend_ybp) + "]");
    hp.line("--wrap", "INT", "FASTA line width; 0 writes each sequence on one line [" + std::to_string(Gfa2FaOpts().wrap_width) + "]");
    hp.line("--keep_unknown", "", "also write nodes without sequence ('*' or length 0)");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_gfa2fa(int argc, char** argv) {
    if (argc < 3) { help_gfa2fa(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::gfa2fa;

    const struct option long_opts[] = {
        {"gfa",         required_argument, nullptr, 'g'},
        {"output",      required_argument, nullptr, 'o'},

        {"min_len",     required_argument, nullptr, 1001},
        {"extend",      required_argument, nullptr, 1002},
        {"wrap",        required_argument, nullptr, 1003},
        {"keep_unknown",no_argument,       nullptr, 1004},

        {"threads",     required_argument, nullptr, 't'},
        {"help",        no_argument,       nullptr, 'h'},
        {"advanced",    no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:o:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.gfa2fa.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.gfa2fa.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'o': {
                cfg.gfa2fa.outFile = optarg;
                break;
            }
            case 1001: {
                cfg.gfa2fa.min_len_xbp = static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--min_len"));
                break;
            }
            case 1002: {
                cfg.gfa2fa.extend_ybp = static_cast<int>(parse_size_arg_u32_(optarg, argc, argv, optind, "--extend"));
                break;
            }
            case 1003: {
                cfg.gfa2fa.wrap_width = parse_int_arg_(optarg, "--wrap");
                break;
            }
            case 1004: {  // include '*' or zero-len nodes
                cfg.gfa2fa.skip_unknown = false;
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_gfa2fa(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_gfa2fa(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_depth(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " depth -g FILE ... [options]\n\n"
        << "Compute the read depth of each GFA node\n\n"
        << "Three ways to compute depth:\n"
        << "  1. k-mer mode (provide -r):\n"
        << "       " << argv[0] << " depth -g graph.gfa -r reads.fq -o graph.depth\n"
        << "  2. alignment mode (provide --gaf):\n"
        << "       " << argv[0] << " depth -g graph.gfa --gaf aln.gaf -o graph.depth\n"
        << "  3. GFA-only mode (no -r or --gaf; uses the read placements (A lines) in the GFA):\n"
        << "       " << argv[0] << " depth -g graph.gfa -o graph.depth\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-r, --read", "FILE ...", "read file(s), FASTA/FASTQ (.gz), for k-mer mode");
    hp.line("--gaf", "FILE", "GAF of reads aligned to the graph with cg:Z CIGARs, for alignment mode");
    hp.line("-o, --output", "FILE", "output table of the average depth of each node [stdout]");
    hp.line("--base_depth", "", "also write the depth of every base");

    hp.blank();

    if (advanced) {
        hp.section("Index options");
        hp.line("-k, --kmer", "INT", "k-mer length of the minimizers, for -r [" + std::to_string(GlobalOpts().kmerLen) + "]");
        hp.blank();
    }

    hp.section("GAF options");
    hp.line("--min_mapq", "INT", "keep alignments with mapping quality at least INT [" + std::to_string(DepthOpts().min_mapq) + "]");
    hp.line("--min_frac", "FLOAT", "keep alignments covering at least FLOAT of the read [" + format_double_(DepthOpts().min_frac) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_depth(int argc, char** argv) {
    if (argc < 3) { help_depth(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::depth;

    const struct option long_opts[] = {
        {"gfa",        required_argument, nullptr, 'g'},
        {"read",       required_argument, nullptr, 'r'},
        {"gaf",        required_argument, nullptr, 0001},
        {"output",     required_argument, nullptr, 'o'},
        {"base_depth", no_argument,       nullptr, 0002},

        {"kmer",       required_argument, nullptr, 'k'},

        {"min_mapq",   required_argument, nullptr, 2001},
        {"min_frac",   required_argument, nullptr, 2002},

        {"threads",    required_argument, nullptr, 't'},
        {"debug",      no_argument,       nullptr, 'd'},
        {"help",       no_argument,       nullptr, 'h'},
        {"advanced",   no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:r:o:k:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.depth.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.depth.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'r': {
                cfg.depth.reads.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.depth.reads.emplace_back(argv[optind]); ++optind;
                }
                break;
            }
            case 0001: {
                cfg.depth.gafFile = optarg;
                break;
            }
            case 'o': {
                cfg.depth.outFile = optarg;
                break;
            }
            case 0002: {
                cfg.depth.base_depth = true;
                break;
            }

            case 'k': {
                cfg.global.kmerLen = parse_int_arg_(optarg, "--kmer");
                break;
            }

            case 2001: {
                cfg.depth.min_mapq = std::max(0, parse_int_arg_(optarg, "--min_mapq"));
                break;
            }
            case 2002: {
                cfg.depth.min_frac = std::max(0.0, parse_double_arg_(optarg, "--min_frac"));
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_depth(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_depth(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_depth(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_align(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " align -g FILE ... -r FILE ... [options]\n\n"
        << "Align reads to the node sequences of a GFA, as SAM or PAF (beta)\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-r, --read", "FILE ...", "read file(s), FASTA/FASTQ (.gz)");
    hp.line("-p, --paf", "", "output PAF (default SAM)");
    hp.line("-o, --output", "FILE", "output alignments to file [stdout]");

    hp.blank();

    hp.section("Index options");
    hp.line("-k, --kmer", "INT", "k-mer length of the minimizers [" + std::to_string(GlobalOpts().kmerLen) + "]");
    hp.line("-w, --window", "INT", "minimizer window [" + std::to_string(GlobalOpts().minimizerW) + "]");

    hp.blank();

    hp.section("Alignment options");
    hp.line("-x, --preset", "STR", "read type: hifi/ont/illumina/other [" + MapOpts().preset + "]");
    hp.line("-s, --secondary", "FLOAT", "secondary alignments score at least FLOAT of the primary [" + format_double_(MapOpts().sec_pri_ratio) + "]");
    hp.line("-N", "INT", "number of secondary to keep [" + std::to_string(MapOpts().sec_pri_num) + "]");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    if (advanced) hp.line("-d, --debug", "", "debug mode (forces threads=1)");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_align(int argc, char** argv) {
    if (argc < 3) { help_align(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::align;

    const struct option long_opts[] = {
        {"gfa",       required_argument, nullptr, 'g'},
        {"read",      required_argument, nullptr, 'r'},
        {"paf",       no_argument,       nullptr, 'p'},
        {"output",    required_argument, nullptr, 'o'},

        {"kmer",      required_argument, nullptr, 'k'},
        {"window",    required_argument, nullptr, 'w'},

        {"preset",    required_argument, nullptr, 'x'},
        {"secondary", required_argument, nullptr, 's'},
        {"N",         required_argument, nullptr, 'N'},

        {"threads",   required_argument, nullptr, 't'},
        {"debug",     no_argument,       nullptr, 'd'},
        {"help",      no_argument,       nullptr, 'h'},
        {"advanced",  no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:r:po:k:w:x:s:N:t:dhH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.map.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.map.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'r': {
                cfg.map.reads.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.map.reads.emplace_back(argv[optind]); ++optind;
                }
                break;
            }
            case 'p': {
                cfg.map.outPAF = true;
                break;
            }
            case 'o': {
                cfg.map.outFile = optarg;
                break;
            }

            case 'k': {
                cfg.global.kmerLen = parse_int_arg_(optarg, "--kmer");
                break;
            }
            case 'w': {
                cfg.global.minimizerW = parse_int_arg_(optarg, "--window");
                break;
            }

            case 'x': {
                cfg.map.preset = optarg;
                break;
            }
            case 's': {
                cfg.map.sec_pri_ratio = parse_double_arg_(optarg, "--secondary");
                break;
            }
            case 'N': {
                cfg.map.sec_pri_num = parse_int_arg_(optarg, "-N");
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'd': {
                cfg.global.debug = true;
                break;
            }
            case 'h': {
                help_align(output_stream(), argv);
                std::exit(0);
            }
            case 'H': {
                help_align(output_stream(), argv, true);
                std::exit(0);
            }
            default: {
                help_align(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_res_cut(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " ressit -g FILE -e STR ... [options]\n\n"
        << "Find the restriction-enzyme cut sites of a genome, written as BED with -o\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --genome", "FILE", "input genome FASTA");
    hp.line("-o, --output", "FILE", "output BED file (optional)");

    hp.blank();

    hp.section("Scan options");
    hp.line("-e, --enzyme", "STR ...", "restriction enzyme sites, with the cut marked '^'");
    hp.note(" * e.g. G^AATTC  A^AGCTT  G^ANTC");
    hp.line("--rc", "", "also search the reverse complement of each site");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_res_cut(int argc, char** argv) {
    if (argc < 3) { help_res_cut(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::ressit;

    const struct option long_opts[] = {
        {"genome",    required_argument, nullptr, 'g'},
        {"output",    required_argument, nullptr, 'o'},

        {"enzyme",    required_argument, nullptr, 'e'},
        {"rc",        no_argument,       nullptr, 1001},

        {"threads",   required_argument, nullptr, 't'},
        {"help",      no_argument,       nullptr, 'h'},
        {"advanced",  no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:o:e:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.ressit.genome_file = optarg;
                break;
            }
            case 'o': {
                cfg.ressit.out_bed = optarg;
                break;
            }

            case 'e': {
                read_name_list_(optarg, argc, argv, optind, cfg.ressit.enzymes);
                break;
            }
            case 1001: {
                cfg.ressit.scan_revcomp = true;
                break;
            }

            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_res_cut(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_res_cut(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_split(std::ostream& out, char** argv) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " split -g FILE ... [options]\n\n"
        << "Write each connected component of the input GFAs to its own GFA\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-g, --gfa", "FILE ...", "input GFA file(s)");
    hp.line("-n, --name", "STR ...", "sample name of each GFA, in the same order");
    hp.note(" * default: the names inside a liftasm GFA, else the file name prefix");
    hp.line("-p, --prefix", "STR", "output prefix [" + SplitOpts().prefix + "]");
    hp.note(" * <prefix>.compN.{gfa,noseq.gfa}.gz");

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");

    hp.blank();
}

AppConfig main_split(int argc, char** argv) {
    if (argc < 3) { help_split(diagnostic_stream(), argv); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::split;

    const struct option long_opts[] = {
        {"gfa",      required_argument, nullptr, 'g'},
        {"name",     required_argument, nullptr, 'n'},
        {"prefix",   required_argument, nullptr, 'p'},
        {"threads",  required_argument, nullptr, 't'},
        {"help",     no_argument,       nullptr, 'h'},
        {"advanced", no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "g:n:p:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'g': {
                cfg.split.gfaFiles.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) {
                    cfg.split.gfaFiles.emplace_back(argv[optind]);
                    ++optind;
                }
                break;
            }
            case 'n': {
                read_name_list_(optarg, argc, argv, optind, cfg.split.gfaNames);
                break;
            }
            case 'p': {
                cfg.split.prefix = optarg;
                break;
            }
            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_split(output_stream(), argv);
                std::exit(0);
            }
            default: {
                help_split(diagnostic_stream(), argv);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void help_sexkmers(std::ostream& out, char** argv, bool advanced) {
    HelpPrinter hp(out);
    out
        << "Usage: " << argv[0] << " sexkmers -r FILE ... -l STR -o FILE [options]\n\n"
        << "Write the k-mers found only on chrX or only on chrY as a library to build into liftasm, for gapfill --haploid_xy\n";

    hp.blank();

    hp.section("Input/Output");
    hp.line("-r, --ref", "FILE ...", "genome FASTA files; the first gives the k-mers, the others only remove some");
    hp.note(" * a k-mer is kept only if all its copies lie on chrX, or all on chrY; to leave out the PARs, add them as an extra FASTA with names --chrx/--chry do not match");
    hp.line("-l, --library", "STR", "library name, shown by gapfill, e.g. T2T-CHM13v2.0");
    hp.line("-o, --output", "FILE", "library file");
    hp.note(" * to build it in: -o src/chm13v2.0_sexchr_kmers.inc, or change the #include in src/sexchr_kmers.cpp; then rebuild");

    hp.blank();

    hp.section("K-mer options");
    hp.line("--chrx", "STR ...", "names or glob patterns (quoted) of chrX in the FASTA files, e.g. chrX X 'CP086569*' [chrX]");
    hp.line("--chry", "STR ...", "names or glob patterns of chrY [chrY]");
    if (advanced) {
        hp.line("--step", "INT", "test one k-mer per INT bp of chrX and chrY [" + format_size_arg_(SexKmersOpts().step) + "]");
        hp.line("--spacing", "INT", "keep at most one k-mer per INT bp along each chromosome [" + format_size_arg_(SexKmersOpts().spacing) + "]");
    }

    hp.blank();

    hp.section("General options");
    hp.line("-t, --threads", "INT", "number of threads [" + std::to_string(GlobalOpts().threads) + "]");
    hp.line("-h, --help", "", "show basic options");
    hp.line("-H, --advanced", "", "show advanced options");

    hp.blank();
}

AppConfig main_sexkmers(int argc, char** argv) {
    if (argc < 3) { help_sexkmers(diagnostic_stream(), argv, false); std::exit(1); }

    AppConfig cfg;
    cfg.mode = ToolMode::sexkmers;

    const struct option long_opts[] = {
        {"ref",      required_argument, nullptr, 'r'},
        {"library",  required_argument, nullptr, 'l'},
        {"output",   required_argument, nullptr, 'o'},
        {"chrx",     required_argument, nullptr, 1001},
        {"chry",     required_argument, nullptr, 1002},
        {"step",     required_argument, nullptr, 1003},
        {"spacing",  required_argument, nullptr, 1004},
        {"threads",  required_argument, nullptr, 't'},
        {"help",     no_argument,       nullptr, 'h'},
        {"advanced", no_argument,       nullptr, 'H'},
        {0,0,0,0}
    };
    const char* short_opts = "r:l:o:t:hH";

    int idx = 0, c;
    while ((c = getopt_long(argc, argv, short_opts, long_opts, &idx)) != -1) {
        switch (c) {
            case 'r': {
                cfg.sexkmers.ref.emplace_back(optarg);
                while (optind < argc && !is_flag_(argv[optind])) cfg.sexkmers.ref.emplace_back(argv[optind++]);
                break;
            }
            case 'l': {
                cfg.sexkmers.library = optarg;
                break;
            }
            case 'o': {
                cfg.sexkmers.output = optarg;
                break;
            }
            case 1001: {
                cfg.sexkmers.chrx.clear();
                read_name_list_(optarg, argc, argv, optind, cfg.sexkmers.chrx);
                break;
            }
            case 1002: {
                cfg.sexkmers.chry.clear();
                read_name_list_(optarg, argc, argv, optind, cfg.sexkmers.chry);
                break;
            }
            case 1003: {
                cfg.sexkmers.step = parse_size_arg_u64_(optarg, argc, argv, optind, "--step");
                break;
            }
            case 1004: {
                cfg.sexkmers.spacing = parse_size_arg_u64_(optarg, argc, argv, optind, "--spacing");
                break;
            }
            case 't': {
                cfg.global.threads = std::max(1, parse_int_arg_(optarg, "--threads"));
                break;
            }
            case 'h':
            case 'H': {
                help_sexkmers(output_stream(), argv, c == 'H');
                std::exit(0);
            }
            default: {
                help_sexkmers(diagnostic_stream(), argv, false);
                std::exit(1);
            }
        }
    }

    validate_and_print(argc, argv, cfg);

    return cfg;
}

void finalize_opt_cfg(AppConfig& cfg) {
    opt::InitParams params;
    params.k = cfg.global.kmerLen;
    params.w = cfg.global.minimizerW;
    params.sec_pri_ratio = cfg.map.sec_pri_ratio;
    params.sec_pri_num = cfg.map.sec_pri_num;
    params.out_paf = cfg.map.outPAF;
    params.threads = cfg.global.threads;

    opt::AlignmentOptions options = opt::init_opts(params);
    cfg.map.chainOpts = std::move(options.chain);
    cfg.map.anchorOpts = std::move(options.anchor);
    cfg.map.extendOpts = std::move(options.extend);
    cfg.map.alignOpts = std::move(options.align);

    if (cfg.mode == ToolMode::collapse || cfg.mode == ToolMode::msfix || cfg.mode == ToolMode::gapfill || cfg.mode == ToolMode::augment || cfg.mode == ToolMode::deoverlap) {
        opt::Preset::map_asm_5(cfg.map.chainOpts, cfg.map.anchorOpts, cfg.map.extendOpts, cfg.map.alignOpts);
    }

    if (cfg.map.zdrop_set) {
        cfg.map.extendOpts.dyn_zdrop = cfg.map.zdrop;
    }
    if (cfg.mode == ToolMode::collapse || cfg.mode == ToolMode::msfix || cfg.mode == ToolMode::gapfill || cfg.mode == ToolMode::deoverlap) {
        cfg.map.chainOpts.mid_occ_frac = static_cast<float>(cfg.map.min_freq);
        cfg.map.chainOpts.max_mid_occ = cfg.map.max_occ;
    }
}
