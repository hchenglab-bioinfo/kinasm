# Changelog

Main work of this branch (v0.1.3 to v0.2): `collapse` gains CTG mode, which collapses the hap1/hap2 contigs of every sample into one graph. `msreads` then lists the reads of the low-confidence and gap regions, the user co-assembles them, `msfix` brings the co-assemblies into the graph, and `gapfill` fills the contig gaps.

## v0.2-r57 (renamed to kinasm and Bioconda) (2026-12-04)

### Added

- kinasm can be installed from Bioconda (`conda create -n kinasm -c conda-forge -c bioconda kinasm`), with Bash completion on `conda activate`.

### Changed

- The program is renamed kinasm: the executable, `completion/kinasm.bash` and the CMake options `KINASM_*`. Before, it was called liftasm.

### Fixed

- `gfa2fa` writes to stdout without `-o`. `gfa2fa` and `ressit` write gzip-compressed with `-o FILE.gz`, and `-o -` means stdout wherever `-o` names one output file. Before, both wrote plain text to `.gz` names, `gfa2fa` wrote nothing without `-o`, and some commands wrote a file named `-`.
- A command stops with an error when it cannot write its results to a plain file or stdout, e.g. when the disk is full. Before, it could exit 0 with a truncated output.

## v0.2-r56 (thread start errors and htslib thread cap) (2026-11-29)

### Changed

- Threaded BGZF, SAM, BAM and CRAM I/O uses at most 32 threads per file. Before, all `-t` threads.
- `docs/USAGE.md` is replaced by a Read the Docs site built from `docs/`.

### Fixed

- A command that cannot start its worker threads exits with an error (code 1). Before, it aborted.

## v0.2-r55 (mapq_boost threads and I/O errors, faster logs) (2026-11-24)

### Removed (restore from v0.2-r54, commit 28c3c6e)

- `mapq_boost --io_threads`: reading SAM/BAM/CRAM and writing BAM/CRAM use the `-t` threads; SAM output stays single-threaded.

### Fixed

- `mapq_boost` stops with exit code 3 on an input read error, e.g. a truncated BAM. Before, it took the error for the end of the input, wrote a partial output and exited 0.
- `mapq_boost` stops with exit code 3 when the end of its output cannot be written (e.g. the disk is full by then). Before, such an output was left incomplete with exit code 0.
- Logs are written line by line. Before, a line took dozens of writes, so `-d` was many times slower.

## v0.2-r54 (trusted repeat alleles and haploid FASTA) (2026-11-18)

### Changed

- `collapse --repeat_mask`, CTG mode: contigs in a tandem-repeat bubble take the alleles of a trusted sample (new `--repeat_sample`; default all samples by contig N50). Before, they took the longest path, which made heterozygous repeats homozygous.
- `collapse` help lists the repeat options in their own group.
- `gapfill --haploid_ref FILE` (off by default) replaces `--haploid_xy`: in a sample carrying every chromosome of FILE (e.g. chrX, chrY), their contigs go on hap1 (1st, 3rd ... record) or hap2 (2nd, 4th ...), a PAR contig on the haplotype without a copy. Before, built-in chrX/chrY k-mers moved only some components, so chrY could stay on hap1.
- `gapfill --haploid_overlap` and `--misplaced_overlap` move contigs after misassembled ends are cut.

### Removed (restore from v0.2-r53, commit 36aa612)

- `gapfill --haploid_xy`, `sexkmers` and the built-in T2T-CHM13v2.0 chrX/chrY k-mers: use `gapfill --haploid_ref`.

## v0.2-r53 (log tables) (2026-11-14)

### Changed

- The `msreads`, `msfix` and `gapfill` logs list the contigs moved onto the other haplotype, trimmed or removed in one table: a row per move, trim or removal, contigs under `--min_contig` included, with its stretch on the component.
- The `gapfill` low-support contigs and contig ends, the primary sample of each component, and the `msfix` co-assembly regions kept or left out are tables too.
- The `collapse` log says before each alignment pass what is aligned to what, e.g. `Aligning the components left alone to those of 3E`.
- `gapfill --scaffold_n` also joins the contigs of `--part_phase` samples.

### Fixed

- `gapfill` primary: the PB tag ends a phase block where the N's of a scaffold join start. Before, a phase block could span them.

## v0.2-r52 (parallel loop check and htslib readers) (2026-11-14)

### Changed

- `collapse` checks the paths for loops caused by merges with the `-t` threads; the results are the same and this step is about 7 times faster.
- PAF, VCF, BED, GAF and FASTA/FASTQ inputs are read with htslib: plain, gzip and bgzip files alike, told apart by content, not by name; `depth`, `align`, `sexkmers` and the VCF inputs decompress bgzip files with the `-t` threads.
- The `gapfill` and `msreads`/`msfix` logs list each contig moved onto the other haplotype with its component, new name and place; the `gapfill` HTML lists the components by size.

### Fixed

- `gapfill --part_phase`: a contig is moved off its haplotype for a moved contig only where the two share sequence (`--max_overlap`), and not onto a haplotype where it would share it with a contig placed there. Before, neighbours that only touched in the component layout could push a whole chromosome arm onto the haplotype that had it already.
- A PAF, VCF or BED file whose last line has no newline keeps that line. Before, it was dropped.

## v0.2-r51 (male primary haplotypes and small-component placement by locus) (2026-11-11)

### Changed

- The GFA, `.map`, PAF and VCF files that kinasm names are written gzip-compressed (BGZF, with the `-t` threads), e.g. `out.iter3.collapse.gfa.gz`, `out.<sample>.reads.map.gz` and `out.primary.hap1.gapfill.bubbles.vcf.gz`, and the next commands read them; a file named with `-o` is written as named.

### Fixed

- `gapfill` primary: a male's chrX goes on hap1 and chrY on hap2, and the other components are balanced over the two haplotypes without them.
- `gapfill` primary: a small component counts as already on a haplotype when a near copy is there or one contig there holds half of it, and on the other haplotype only when that haplotype's contig of the same component spans that place or holds half of it too.
- `gapfill` primary: a male's chrX or chrY piece is a copy when its alignments together cover `--dedup_sim` of it; small pieces are compared with each placed piece in turn and left out only when those cover `--dedup_sim` of them.

## v0.2-r50 (allele-aware fills, trio unitig fills and scaffold view) (2026-11-10)

### Added

- `msfix --pair_flank INT` (default 50 kb): one complete sample replaces all low-confidence stretches of a sample, chosen, and its haplotypes paired with the replaced ones, by how well they match around the region. Before, each stretch took any complete haplotype that walked it.
- `msfix --genotype_tol INT,FLOAT` (default 50,0.01): a replacement may change a stretch's length beyond this only where no other sample has the old genotype and one has the new.
- The `gapfill` HTML report draws N joins as dotted lines, with a "Scaffolded" filter and count.

### Changed

- `gapfill` fills an unphased sample's gap with the bridge, taking at each variant the best supported allele the other haplotype does not have there. Before, the fill was a graph walk that could mix alleles of different samples.
- `gapfill --trio`: a child's gap takes the stretch of its parent's contig that is the most like the child on both sides and lies on one parent unitig; elsewhere the walk is as before. The tsv `bridge` column and GS tags name the contig the fill comes from.
- `gapfill --scaffold_n` puts N's between neighbouring contigs that no fill joins and that overlap by at most `--max_overlap`. Before, only where a fill failed on `--max_discard`.
- `gapfill` PB tags list where each phase block ends, on every primary contig.
- `gapfill --part_phase all` takes the co-assemblies too; `coasm` stands for every co-assembly.
- `msreads` counts low-support links as well as nodes, so private deletions and misjoins are found; defaults `--win 5kb --step 1kb`.

### Fixed

- `collapse` (CTG): bubbles sharing a tandem repeat with another bubble keep the contigs' own walks. Before, each became its longest path, which could join alleles no contig has.

## v0.2-r49 (N scaffolds, unitig phase blocks and Hi-C joins) (2026-11-05)

### Added

- `gapfill --scaffold_n INT` (default 100): where no fill of a gap keeps the limits and one fails only on `--max_discard`, and the two contigs do not overlap, they are joined whole with INT N's (NG:Z tag, `scaffold` in the new last column `join` of `out.gapfill.tsv`; no VCF record spans the N's); not for `--part_phase` samples. Before, such gaps stayed open.
- `gapfill --utg_votes INT` (default 2): the primary's phase blocks, the stretches its sample's unitigs hold in phase, are joined where at least INT unitigs of other samples link two of them and none disagrees, swapping stretches between primary hap1 and hap2 (PB:Z tag), except where the primary is a `--part_phase` sample. Before, the primary's hap1 and hap2 followed its sample's contigs.

### Changed

- `gapfill --part_phase` (`all`: every sample but the co-assemblies) trusts the phase of Hi-C or Pore-C contigs only within each contig: a gap takes a copy of another `--part_phase` sample's contig only where at least `--phase_prob` (default 0.9) of the nearest `--phase_sites` (default 1000) phase sites at each end agree with that contig (`phase_prob` column of `out.gapfill.tsv`), and such bridges come from at least `--phase_guides` (default 1) other `--part_phase` samples; the joined contigs move onto one haplotype. Before, joins followed the hap1/hap2 labels of the contigs, so on Hi-C assemblies some joins linked contigs of different haplotypes.
- `out.gapfill.tsv` names two columns as the HTML report does: `phase_match` and the new `phase_score`. Before, `phase_match` was `phase`.
- The help of `collapse`, `msreads`, `msfix` and `gapfill` gives each option on one line. Before, many options had extra note lines.

## v0.2-r48 (unitigs in VCFs and input-contig coordinate fix) (2026-11-02)

### Added

- P lines keep the sample's unitig blocks (UT:Z, written by `collapse` from the sample's `p_utg` GFA), the original contig when the P line is renamed (OC:Z) and the stretches replaced by tandem-repeat collapsing or `msfix` (CE:Z). The VCFs of `bubble` and `gapfill` then have FORMAT `GT:UT`, where UT lists the sample's unitigs holding the calls (123: utg000123l). Before, GT only.

### Changed

- `gapfill` writes a contig or contig end it cuts out as a misassembly (h?ms) in the direction of its original contig. Before, in the direction of the layout, so reverse complemented when the source contig ran backwards.

### Fixed

- After tandem-repeat collapsing and `msfix`, positions on the input contigs were shifted by up to hundreds of kb (VCF POS, END and `##contig` lengths of `bubble --vcf_sample` and `gapfill --vcf_coord original`, `gapfill` SC tags, `msreads` and `msfix` tables), and moved contigs kept their new names. Now they give the original contig names and positions, and these VCFs leave out records whose REF overlaps a replaced stretch. Rerun from `collapse`, without `--resume` on older runs.
- `msfix` dropped a node when a stretch it replaced started where the replacement before it ran on to the end of its source; such a stretch is now left as `overlap`.

## v0.2-r47 (male chrX/chrY handling and short-contig merge fix) (2026-10-30)

### Added

- `gapfill --haploid_xy INT` (default 1 Mb): in a sample whose contigs carry this much chrY, found with k-mers of T2T-CHM13v2.0 built into kinasm, a component whose contigs of at least `--min_contig` are all chrX, or all chrY, has its shorter haplotype moved into the longer at any overlap and deduplicated as with `--haploid_dup`, with chrX on primary hap1 and chrY on hap2. Before, it was moved only when its haplotypes overlapped by less than `--haploid_overlap`, so a second copy, e.g. a hifiasm duplicate, could stay in the primary.
- `sexkmers` writes such a library of chrX-only and chrY-only k-mers from FASTA files, to build into kinasm instead.

### Fixed

- `collapse` judged a contig of at most `--ctg_short` bp against a longer contig of another sample by their longest alignment only, so a contig whose alignment broke into colinear pieces could stay unmerged. Now the pieces add up, as between two short contigs.
- `gapfill` put a small primary component on the haplotype that lacked it even when it lay inside a component with large contigs on the other haplotype only, so pieces of a male chrY went into both primary haplotypes. Now such contigs go to lowQ.

## v0.2-r46 (VCF fixes and trio de novo labels) (2026-10-24)

### Added

- `gapfill --vcf_sample STR` puts the VCFs on the contigs of sample STR, and `--vcf_coord original` on its contigs before gap filling. Before, the VCFs were always on the gap-filled primary.
- `bubble --vcf_sample STR` writes one VCF per haplotype on the contigs (P lines) of sample STR. Before, `bubble --write_vcf` took positions from node names or from `--paf`.
- `gapfill --repeat_mask INT,INT,INT` (default 18,6,2): with `--trio`, a child allele that differs from a parent allele only inside one tandem repeat is not marked `denovo`; `0,0,0` disables.

### Changed

- `gapfill --trio` writes the VCFs on the child (with two or more children, give `--vcf_sample`), where MT marks a child allele `denovo` only when both haplotypes of its parent lack it, and `germline` when its parent has it; it no longer looks for misassembled contig ends. Before, `--trio` wrote no VCF and looked for them.

### Removed (restore from v0.2-r45, commit 74e8d7f)

- `bubble --write_vcf`, `--ref`, `--paf`, `--min_mapq` and `--min_ali_len`: use `--vcf_sample`.

## v0.2-r45 (2026-10-22)

### Changed

- `gapfill --max_gap` and `--max_discard` default to 2 Mb and 200 kb. Before, 5 Mb and 500 kb.

## v0.2-r44 (2026-10-18)

### Added

- `msreads`, `msfix` and `gapfill` take `--misplaced_overlap` (msreads and msfix 0.9, gapfill 0): on a chromosome where every sample has both haplotypes, a contig that other contigs of its haplotype overlap by this much moves into a gap of the other haplotype, as `<sample>.h<hap>mv<number>l`. Before, only a haploid chromosome split over both haplotypes moved.
- `gapfill --trio PAT,MAT`, run on the graph of a family from `collapse --repeat_mask 0,0,0`: each haplotype of a trio-binned child (`--full_phase`) is filled only with the sequence of the parent it comes from, and each parent only from the child haplotypes it passed on; gapfill then moves no contig to the other haplotype and writes no primary files. Before, any sample could fill a child's or a parent's gaps.

### Changed

- `gapfill --max_gap` and `--max_discard` default to 5 Mb and 500 kb. Before, 10 Mb and 5 Mb.
- `msfix` keeps the co-assembly of a region only when both co-assembled haplotypes cross it (one on a haploid chromosome), and only the contigs that cross it. Before, every contig the collapse placed was kept.
- `gapfill --full_phase` lists trio-binned samples and needs `--trio`, and `--part_phase` (beta) takes the Hi-C and Pore-C samples. Before, `--full_phase` took Hi-C, Pore-C or trio-phased samples and let their joins switch haplotype.

### Fixed

- `collapse` merged an unbranched chain of nodes even where a contig started or ended inside it, so that contig took in up to hundreds of kb of the next contig of its haplotype, a second copy in the same haplotype. A contig going around a loop also lost one pass. Now a chain stops where a P line ends, and a chain whose last node links back to its first is not merged.
- `collapse` listed haplotypes in the SN tag of nodes their contigs do not walk, on thousands of nodes of a few bp per haplotype, so some chains of nodes stayed unmerged. Now SN lists only the haplotypes whose contigs walk the node.
- `collapse` kept commas in sample and node names. Now a comma becomes `_`, as ':', ';', '-' and '+' do.
- `gapfill` steered each fill away from every node of the other haplotype's contigs, even the ends its joins cut off and contigs shorter than `--min_contig`, so both primary haplotypes could take the same allele. Now a fill avoids only nodes held by the other haplotype alone, and once that haplotype is filled, only what it keeps.

### Removed (restore from v0.2-r43, commit a922615)

- `msfix` no longer joins two overlapping co-assembled contigs into a P line `<first>_<second>`.

## v0.2-r43 (2026-10-14)

### Added

- `file2map`, `clean`, `stat`, `seq`, `gfa2fa` and `split` take `-t`, and every command parses GFA files on `-t` threads. Before, GFA files were read on one thread.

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

- In CTG mode, `collapse --iterations 0` stops after the sample merge. The last iteration trims the ends of short contigs that only they walk, and records the bp cut off their start and end as `TB:i` and `TE:i` (`--keep_ends` keeps the ends).

### Changed

- `collapse` merges more short contigs, and `--ctg_min_len` drops only those that merged with nothing.
- `gapfill` puts small primary components on the haplotype that lacks them and moves primary contigs under `--min_contig` to lowQ. Before, the primary haplotypes lacked real sequence or held duplicates.

### Fixed

- `gapfill` `SC` positions ignored a cut contig start, and `collapse --ctg_cov 0` dropped the within-sample alignments.

## v0.2-r41 (2026-10-09)

### Added

- `collapse --resume` continues a stopped run from the step it stopped in. Each step (a sample, the sample merge, an iteration) writes its files in a `<prefix>.<step>.tmp/` folder and moves them out when it finishes.

### Changed

- `collapse` writes the read placements of each sample to `out.<sample>.reads.map`. Before, all samples went into one `out.reads.map`.

## v0.2-r40 (2026-10-06)

### Changed

- `msreads` defaults to `--win` 50 kb, `--step` 10 kb and `--frac` 0.2. Before, 100 kb, 20 kb and 0.5.
- `out.msfix.tsv` gives the component of each low-confidence stretch and its `left` and `right` in the loci table, and also lists those next to a gap (status `gap`). Before, it gave only the `contig` and left those out.

### Fixed

- `msreads` placed region anchors and judged complete samples by shifted contig positions, so complete regions often got `--flank`-wide anchors. Anchors now come from the region's own contigs, and a sample is complete when each of its haplotypes walks both anchors on one contig.
- `msfix` replaced a low-confidence haplotype across its whole region, trusted sequence included. It now replaces each low-confidence stretch on its own; the `msreads` loci table has a row for each.
- `gapfill`, `msreads` and `msfix` could lay a contig the wrong way round when its few backbone nodes lay in an inversion. Such a contig now runs the way the other contigs there do.
- `msfix` cut the contig stretches beside a region to its window by shifted contig positions. They are now placed where they branch off the backbone.

## v0.2-r39 (2026-10-03)

### Changed

- `collapse`, `gapfill` and `bubble` keep at most `--max_paths` paths per bubble, by default (`auto`) two per sample of the graph and at least 20. Before, `gapfill` and `bubble` always kept 20.

### Fixed

- `file2map --all` ignored `--min_ali_len` and `--min_mapq`; they now apply to every alignment.
- `liftover --check` read the BED and PAF first and stopped without `-b`; it now needs only the maps and `-r`.

## Earlier versions

v0.2-r39 continues from v0.1.3-r38. The v0.1.3 entries (r2–r38) are in CHANGELOG.md on the `v0.1.3` branch.
