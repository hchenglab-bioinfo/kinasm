# Changelog

Main work of this branch (v0.1.3 to v0.2): `collapse` gains CTG mode, which collapses the hap1/hap2 contigs of every sample into one graph. `msreads` then extracts the reads of the low-confidence and gap regions, the user co-assembles them, `msfix` brings the co-assemblies into the graph, and `gapfill` fills the contig gaps.

## v0.2-r39 (2026-10-03)

### Changed

- `collapse`, `gapfill` and `bubble` keep at most `--max_paths` paths per bubble, by default (`auto`) two per sample of the graph and at least 20. Before, `gapfill` and `bubble` always kept 20, whatever the number of samples.

### Fixed

- `file2map --all` ignored `--min_ali_len` and `--min_mapq`; they now apply to every alignment.
- `liftover --check` read the BED and PAF first and stopped without `-b`; it now needs only the maps and `-r`.

## Earlier versions

v0.2-r39 continues from v0.1.3-r38. The v0.1.3 entries (r2–r38) are in CHANGELOG.md on the `v0.1.3` branch.
