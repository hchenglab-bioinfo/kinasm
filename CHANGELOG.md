# Changelog

Main work of this branch (v0.1.3 to v0.2): `collapse` gains CTG mode, which collapses the hap1/hap2 contigs of every sample into one graph. `msreads` then extracts the reads of the low-confidence and gap regions, the user co-assembles them, `msfix` brings the co-assemblies into the graph, and `gapfill` fills the contig gaps.

## v0.2-r43 (2026-10-14)

### Added

- `file2map`, `clean`, `stat`, `seq`, `gfa2fa` and `split` take `-t`. Every command now parses GFA files on `-t` threads: loading a whole-genome graph with `-t 4` takes about 1/7 of the time and half the memory. Before, GFA files were read on one thread.

### Changed

- Links in output GFA files come in a fixed order (by source, then target), and a few bubble and collapse choices between equal options change with it. Before, the order of links with the same source depended on the sort.
- `gfa2fa --extend` and `depth -r` extend a node along the same walk as `seq`.
- Lines that start with a space or a tab are skipped.

### Fixed

- `collapse` and `deoverlap` left some unbranched chains of nodes unmerged.
- `deoverlap` stopped with "Invalid interval" on some graphs without bubble alignments.
- A link from a node to its own reverse complement with equal overlaps (e.g. `L i + i - 0M`) was dropped from the output.
- `collapse` hung on a cycle of nodes with no other links, and `depth` positions overflowed on graphs longer than 4 Gbp.

### Removed (internal code; restore from v0.2-r42, commit 4457f37)

- `src/gfa_bam_loader.cpp`, `include/gfa_bam_loader.hpp`: the whole `GfaBamLoader`.
- `src/gfa_parser.cpp`: `getSeqVec`, `extend_left_from`, `extend_right_from` (now `mmidx::collect_node_sequences` and `GfaWalker::get_sequence_after`), `get_or_add_segment`, `shortest_distance_between_offsets`, `nodes_connected`.
- `include/gfa_parser_types.hpp`: `NodeHandle`, `PathSegment`, the static helpers of the old `Vertex`, and the `GfaArc::v_lv` sort key.
- `src/mmidx.cpp`: the chaining along graph links that used the two distance functions above.
- `src/gfa_bubble.cpp`: `find_forks`, `get_forks`, `print_forks` and `ForkGroup`.
- `src/gfa_collapser.cpp`: `LocalGraphComplexity`, `collect_candidate_region_`, `set_complex_marking`, and `build_safe_expander_` (merged into `collapse_homologous_seq`).
- `src/gfa_deoverlapper.cpp`: `align_wfa_`, `refine_chain_`, `touchable_`.
- `src/gfa_gfa2fa.cpp`: `node_good_`, `extend_left_seq_`, `extend_right_seq_`.

## v0.2-r42 (2026-10-12)

### Added

- `collapse --iterations 0` stops after the sample merge. The last iteration trims the ends of short contigs that only they walk, and records the bp cut off their start and end as `TB:i` and `TE:i` (`--keep_ends` keeps the ends).

### Changed

- `collapse` merges more short contigs: their hits add up, the contigs left alone are aligned across samples, and within a sample all that shared reads miss is aligned. `--ctg_min_len` drops only short contigs that merged with nothing.
- `gapfill` puts small components on the haplotype that lacks them and moves contigs under `--min_contig` to lowQ. Before, the primary haplotypes lacked real sequence or held duplicates.

### Fixed

- `gapfill` `SC` positions ignored a cut contig start, and `collapse --ctg_cov 0` dropped the within-sample alignments.

## v0.2-r41 (2026-10-09)

### Added

- `collapse --resume` continues a stopped run from the step it stopped in. Each step (a sample, the sample merge, an iteration) writes its files in a `<prefix>.<step>.tmp/` folder and moves them out when it finishes.

### Changed

- `collapse` writes the read placements of each sample to `out.<sample>.reads.map`. Before, all samples went into one `out.reads.map`.

## v0.2-r40 (2026-10-06)

### Changed

- `msreads` checks each contig in windows of 50 kb, one every 10 kb, and flags a window when weakly supported nodes cover 0.2 of it (`--win`, `--step`, `--frac`). Before, 100 kb, 20 kb and 0.5.
- `out.msfix.tsv` gives the component of each low-confidence stretch and its `left` and `right` in the loci table, and also lists those next to a gap (status `gap`). Before, it gave only the `contig` and left those out.

### Fixed

- `msreads` placed region anchors and judged complete samples by shifted contig positions, so complete regions often got `--flank`-wide anchors. Anchors now come from the region's own contigs, and a sample is complete when each of its haplotypes walks both anchors on one contig.
- `msfix` replaced a low-confidence haplotype across its whole region, trusted sequence included. It now replaces each low-confidence stretch on its own; the `msreads` loci table has a row for each.
- `gapfill`, `msreads` and `msfix` could lay a contig the wrong way round when its few backbone nodes lay in an inversion. Such a contig now runs the way the other contigs there do.
- `msfix` cut the contig stretches beside a region to its window by shifted contig positions. They are now placed where they branch off the backbone.

## v0.2-r39 (2026-10-03)

### Changed

- `collapse`, `gapfill` and `bubble` keep at most `--max_paths` paths per bubble, by default (`auto`) two per sample of the graph and at least 20. Before, `gapfill` and `bubble` always kept 20, whatever the number of samples.

### Fixed

- `file2map --all` ignored `--min_ali_len` and `--min_mapq`; they now apply to every alignment.
- `liftover --check` read the BED and PAF first and stopped without `-b`; it now needs only the maps and `-r`.

## Earlier versions

v0.2-r39 continues from v0.1.3-r38. The v0.1.3 entries (r2–r38) are in CHANGELOG.md on the `v0.1.3` branch.
