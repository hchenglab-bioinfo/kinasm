#pragma once

#include "CommandOptions.hpp"

#include <ostream>

class HelpPrinter;

void help(std::ostream& out, char** argv, bool advanced=false);

// collapse unitigs and bubbles (requires no-overlap graph, output by deoverlap)
AppConfig main_collapse(int argc, char** argv);
void help_collapse(std::ostream& out, char** argv, bool advanced=false);
void add_collapse_options(HelpPrinter& hp, bool advanced);

// extract reads from low-confidence intervals
AppConfig main_msreads(int argc, char** argv);
void help_msreads(std::ostream& out, char** argv, bool advanced=false);
void add_msreads_options(HelpPrinter& hp, bool advanced);

// co-assemble each msreads region with hifiasm
AppConfig main_coasm(int argc, char** argv);
void help_coasm(std::ostream& out, char** argv);
void add_coasm_options(HelpPrinter& hp, bool advanced);

// patch msreads regions with local co-assemblies
AppConfig main_msfix(int argc, char** argv);
void help_msfix(std::ostream& out, char** argv, bool advanced=false);
void add_msfix_options(HelpPrinter& hp, bool advanced);

// fill sample contig gaps from cross-sample paths
AppConfig main_gapfill(int argc, char** argv);
void help_gapfill(std::ostream& out, char** argv, bool advanced=false);
void add_gapfill_options(HelpPrinter& hp, bool advanced);

// check the children's new alleles in the trio's assemblies and reads
AppConfig main_denovo(int argc, char** argv);
void help_denovo(std::ostream& out, char** argv, bool advanced=false);
void add_denovo_options(HelpPrinter& hp, bool advanced);

// convert GFA/PAF to map format
AppConfig main_file2map(int argc, char** argv);
void help_file2map(std::ostream& out, char** argv);

// adjust mapping quality
AppConfig main_mapq_boost(int argc, char** argv);
void help_mapq_boost(std::ostream& out, char** argv, bool advanced=false);

// Liftover coordinates using a mapping file
AppConfig main_liftover(int argc, char** argv);
void help_liftover(std::ostream& out, char** argv, bool advanced=false);

// remove weak UTG links using contig read components
AppConfig main_clean(int argc, char** argv);
void help_clean(std::ostream& out, char** argv, bool advanced=false);

// statistics about a GFA file
AppConfig main_stat(int argc, char** argv);
void help_stat(std::ostream& out, char** argv);

// Extract sequences along paths from a GFA
AppConfig main_seq(int argc, char** argv);
void help_seq(std::ostream& out, char** argv);

// identify bubble in graph
AppConfig main_bubble(int argc, char** argv);
void help_bubble(std::ostream& out, char** argv, bool advanced=false);

// augment a GFA with VCF alleles
AppConfig main_augment(int argc, char** argv);
void help_augment(std::ostream& out, char** argv, bool advanced=false);

// de-overlap graph
AppConfig main_deoverlap(int argc, char** argv);
void help_deoverlap(std::ostream& out, char** argv, bool advanced = false);

// extract sequences along paths from a GFA
AppConfig main_gfa2fa(int argc, char** argv);
void help_gfa2fa(std::ostream& out, char** argv);

// compute depth information from sequencing data for a GFA
AppConfig main_depth(int argc, char** argv);
void help_depth(std::ostream& out, char** argv, bool advanced=false);

// align reads to graph (requires no-overlap graph, output by collapse)
AppConfig main_align(int argc, char** argv);
void help_align(std::ostream& out, char** argv, bool advanced=false);

// restrict cuts
AppConfig main_res_cut(int argc, char** argv);
void help_res_cut(std::ostream& out, char** argv);

// split graph by connected components
AppConfig main_split(int argc, char** argv);
void help_split(std::ostream& out, char** argv);

void finalize_opt_cfg(AppConfig& cfg);
