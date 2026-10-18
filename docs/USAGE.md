# Using liftasm

Use `liftasm <command> --help` or `--advanced` for the complete interface and exact defaults.

## Inputs and threads

- `collapse -i FILE` reads one sample per row from a whitespace-delimited table whose header selects UTG or CTG mode.
- `bubble`, `deoverlap` and `split` use `-n, --name` for the sample name of each GFA, in the same order as their GFA files.
- `-t, --threads` controls the compute threads of every command. `collapse` may need about 5 GB RAM for each thread.

## Which workflow fits the input?

| Input you have | Command to start with | What it does |
| --- | --- | --- |
| One or more hifiasm `p_utg` GFAs | `collapse -i samples.utg.tsv` | UTG mode: directly collapses homologous graph sequence. |
| Paired hap1/hap2 `p_ctg` GFAs from different tissues or samples | `collapse -i samples.ctg.tsv` | CTG mode: compares paired contigs and builds a combined graph. |
| Final graph from CTG mode or `msfix` | `gapfill -g` | Uses spanning-contig evidence to fill contig gaps conservatively. |
| SAM/BAM with low MAPQ in known homologous regions | `mapq_boost -m` | Removes homology-only ambiguity from MAPQ decisions. |
| BED coordinates plus graph/assembly relationships | `liftover -m -b` | Transfers BED intervals through one or more coordinate maps. |
| A standalone non-overlap graph is needed | `deoverlap -g` | Converts an overlap GFA and writes a map. |

## `collapse`: the main graph operation

`collapse` finds equivalent sequence in bubbles and longer homologous paths and replaces supported duplicate sequence with shared nodes. Each iteration writes a `.map` file that links the simplified graph to the original coordinates.

### Input table format

The first non-empty, non-comment line is a required header, with lowercase column names in any order. Spaces and tabs both separate fields, so sample names and paths cannot contain them. Blank lines and lines beginning with `#` are ignored.

| Column | Required in | Description |
| --- | --- | --- |
| `sample` | UTG and CTG | Unique sample name. |
| `utg` | UTG and CTG | Unitig (`p_utg`) GFA. |
| `ctg1` | CTG | Haplotype-1 contig GFA. |
| `ctg2` | CTG | Haplotype-2 contig GFA; must occur together with `ctg1`. |
| `vcf` | Optional CTG | Per-sample VCF. Use `.` when the sample has no VCF. |

Only these schemas are accepted:

- UTG: `sample`, `utg`
- CTG: `sample`, `utg`, `ctg1`, `ctg2`
- CTG with variants: `sample`, `utg`, `ctg1`, `ctg2`, `vcf`

Unknown or repeated columns, incompatible column combinations, duplicate sample names, and rows whose field count differs from the header stop with exit code 1; the error gives the file, line number and reason, and for a row also the sample when available.

### UTG mode: input `p_utg` GFA directly

No separate `deoverlap` is needed: `collapse` accepts an overlap or a non-overlap GFA.

```text
sample    utg
blood     blood.p_utg.gfa
heart     heart.p_utg.gfa
```

```bash
liftasm collapse \
  -t 16 \
  -i samples.utg.tsv
```

With the default output prefix and three rounds, the final files include:

- `out.iter3.collapse.gfa`: graph with sequence.
- `out.iter3.collapse.noseq.gfa`: graph topology without sequence.
- `out.iter3.collapse.map`: coordinate mapping for downstream use.

### CTG mode: paired haplotype-contig inputs

Use CTG mode for different tissues of one individual, or for multiple samples, with the `p_utg`, hap1 and hap2 GFAs of one sample per row.

```text
sample    utg                  ctg1                         ctg2
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa
```

```bash
liftasm collapse \
  -t 16 \
  -i samples.ctg.tsv
```

This command first writes collapsed GFAs for each tissue, then the combined graph (`out.iter3.collapse.gfa` by default). It also saves raw and filtered component alignments. To carry variants into the output, add the `vcf` header column and place each VCF on the same row as its sample.

`out.<sample>.reads.map` links the contig segments and unitigs of each sample to their reads, using the same names as the collapsed GFAs.

### Parameters users commonly change

| Option | What it controls |
| --- | --- |
| `--iterations INT` `[3]` | Number of collapse rounds. In CTG mode `0` stops once the samples are merged. For comma-separated parameter lists, the last value is reused if the list is shorter than the number of rounds. |
| `--min_match FLOAT[,..]` `[0.9]` | Required matching-base fraction in a retained alignment. |
| `--min_ali_ratio FLOAT[,..]` `[0.05,0.01,0.001]` | Minimum aligned fraction of the shorter sequence. |
| `--min_mapq INT` `[30]` | Minimum mapping quality for graph alignments. |
| `--min_cov FLOAT[,..]` `[0.8]` | Two sequences are aligned or merged only when they share this fraction of the shorter one. |
| `--min_eq INT[,..]` `[1000,3,3]` | Minimum exact-match length used to introduce graph cut points. |
| `--max_depth INT` `[100000]` | Most nodes walked inside a bubble. |
| `--max_paths INT\|auto` `[auto]` | Most paths kept per bubble; `auto` keeps two per sample in the graph, at least 20. |
| `--ctg_min_len INT` `[2Mb]` | In CTG mode, contigs shorter than this that merged with no other contig are dropped at the end of the merge; `0` disables filtering. |
| `--keep_ends` | Keep the ends of contigs under `--ctg_min_len` that no other contig walks. By default the last iteration trims them; a trimmed P line carries the bp cut off its start and end as `TB:i` and `TE:i`. |
| `--ctg_side INT` `[2Mb]` | Contig stretches longer than this that shared reads miss within a sample, or that a component backbone misses (another haplotype that differs much), are aligned too; `0` disables. |
| `--anchor_only` | Align only shared-read anchors in CTG mode. |
| `--resume` | Continue a stopped run from the step it stopped in: rerun the same command with `--resume` added. |

For difficult repetitive graphs, `--repeat_mask MIN_LEN,MAX_PERIOD,MAX_MISMATCH` controls tandem-repeat detection. For a family graph, give `--repeat_mask 0,0,0`, then skip `msreads` and `msfix` and run `gapfill --trio`. A family graph collapsed without it needs only its last round again: delete `out.iter3.collapse.gfa` and rerun the same command with `--resume --repeat_mask 0,0,0`. In UTG mode, `--no_cx` also merges complex regions, which are left unmerged by default; this can permit unreliable complex-graph merges.

## `msreads`: extract reads of low-confidence regions

`msreads` finds the gaps and low-confidence regions of the final CTG-mode graph and extracts the reads of every sample in each region from its unitigs. No low-confidence interval is kept where a gap lies. Each region is bounded by its anchors, the nearest nodes shared by all haplotypes around it on its contigs. A region where some sample has all its haplotypes (one on a haploid chromosome) walking through both anchors needs no co-assembly: the loci table lists such samples in `complete`, and no reads are taken. `-m` takes all maps written by `collapse`, including the `out.<sample>.reads.map` files.

```bash
liftasm msreads -t 16 -g out.iter3.collapse.gfa -i samples.ctg.tsv -m out.*.map
```

Outputs: `out.msreads.loci.tsv` (regions), `out.msreads.samples.tsv` (per sample and haplotype), `out.msreads.unitigs.tsv`, and `out.msreads.reads.tsv` (read names per region and sample).

| Option | What it controls |
| --- | --- |
| `--min_haps INT\|auto` `[auto]` | Low-confidence search: a node has low support when fewer than this many haplotypes pass through it (auto: 2 for 3-4 haplotypes, 3 for more, no search for 1-2). |
| `--win` `[50kb]`, `--step` `[10kb]`, `--frac` `[0.2]` | Low-confidence search: each contig is checked in windows of `--win` bp, one every `--step` bp; a window is low-confidence when low-support nodes make up at least `--frac` of it. |
| `--min_contig INT` `[1Mb]` | Contigs shorter than this are left out; give `msfix` and `gapfill` the same value. |
| `--flank INT` `[1Mb]` | A region that needs reads is widened on each side by this much sequence that all haplotypes share. |
| `--haploid_overlap FLOAT` `[0.5]` | Moves a chrX/chrY split over two haplotypes onto the longer one, renamed `<sample>.h<hap>mv<number>l` (`0` disables); give `msfix` the same value. |
| `--haploid_dup FLOAT` `[0.999]` | Where two contigs of a moved chrX/chrY share nodes with this similarity, the shorter one is removed when it lies inside the longer one, or trimmed when they overlap end to end (`0` disables); give `msfix` the same value. |
| `--misplaced_overlap FLOAT` `[0.9]` | On a chromosome where every sample has both haplotypes, moves a contig that other contigs of its haplotype overlap by this fraction into a gap of the other haplotype that leaves as much of it free, renamed `<sample>.h<hap>mv<number>l` (`0` disables); give `msfix` the same value. |

## `msfix`: prepare msreads regions for gapfill

`msfix` replaces the low-confidence stretches of each msreads region; `gapfill` then fills the gaps. Each co-assembled contig (`-a`) is collapsed into the graph and kept as a P line `coasm<locus>.h<hap>tg<number>l` when it crosses the region whole and a contig of the other co-assembled haplotype does too (on a haploid chromosome one is enough); the others are left out and merge nothing. A low-confidence stretch is replaced by a haplotype of a sample complete over the region (the `complete` column), or else by a co-assembled contig, that shares a node with its contig on each side of the stretch (on an open side of the region without one, it runs on to its own end and must reach as far as its contig).

```bash
liftasm msfix -t 16 -g out.iter3.collapse.gfa -l out.msreads.loci.tsv -a coasm.tsv
```

Outputs: `out.msfix.gfa` and `out.msfix.noseq.gfa` (the patched graph, for `gapfill`), `out.msfix.collapse.map`, `out.msfix.paf` and `out.msfix.all.paf` (the collapse of the co-assembled contigs), and `out.msfix.tsv` (each low-confidence stretch, the contig replacing it, and its status).

| Option | What it controls |
| --- | --- |
| `-a FILE` | Required table with the columns `locus`, `ctg1` and `ctg2`: the hap1 and hap2 p_ctg GFA assembled from the reads of each region. |
| `--min_cov FLOAT` `[0.8]` | A co-assembled contig is merged only when its alignments to the component of its region cover this fraction of it. |
| `--ali_flank INT` `[2Mb]` | Co-assembled contigs are aligned to the backbone within this distance of their region only. |
| `--ctg_side INT` `[500kb]`, `-z INT` `[400]` | Contig stretches longer than this that the backbone misses are aligned to as well (`0` disables); the z-drop that stops an alignment where the haplotypes part. |
| `--min_match FLOAT` `[0.9]`, `--min_ali_ratio FLOAT` `[0.001]`, `--min_ali_len INT` `[10kb]`, `--min_mapq INT` `[30]` | Each alignment kept: matching-base fraction, fraction of the shorter sequence spanned, length spanned (a shorter sequence needs `--min_cov` of it aligned), mapping quality. |
| `--min_eq INT` `[3]` | The shortest exact match merged; `-H` also shows the minimizer index and repeat filters (`-k`, `-w`, `--min_freq`, `--max_occ`) and the other advanced options (`-x`, `--trim_len`, `--trim_ovlp`, cut-point options). |

## `gapfill`: close contig gaps

`gapfill` takes the graph from CTG-mode `collapse` or from `msfix`, not the original `p_ctg` GFAs. A real spanning contig must support both sides of a gap; the co-assembled contigs `msfix` brings in (`coasm<locus>.*`) may span gaps of any size where no sample bridges, but are neither filled nor written as samples. Ambiguous connections are rejected.

```bash
liftasm gapfill \
  -t 16 \
  -g out.iter3.collapse.gfa
```

With the default prefix, the report is `out.gapfill.tsv`; the command also writes a relocation report, an HTML report, and per-sample, primary, primary mosaic and low-quality haplotype GFAs. Bubbles that map unambiguously to the final primary node paths are written to `out.primary.hap1.gapfill.bubbles.vcf` and `out.primary.hap2.gapfill.bubbles.vcf`, each in standard 1-based VCF coordinates of its own primary haplotype.

The phase options take sample names (the `sample` column of the `collapse` input table). In a family graph, `--trio PAT,MAT` names the father and mother, and `--full_phase` the samples whose haplotypes each come from one parent, e.g. trio-binned children: `--trio NA12889,NA12890 --full_phase NA12877`. Build the graph with `collapse --repeat_mask 0,0,0` and run `gapfill` on the whole graph directly: `msreads` and `msfix` do not know the phasing, and a `split` component may lack a parent or give a wrong assignment. gapfill gives the two haplotypes of each child one to each parent, and logs which share of each haplotype's one-parent nodes its parent has; a share far below 100% means swapped roles, e.g. a parent given as the child, or a child that is not trio-binned. A child haplotype is then filled only with its parent's sequence, from contigs of that parent or the same parent's haplotype of another child, and a parent only from the child haplotypes it passed on, so the parents get fewer fills than without `--trio`. With `--trio`, gapfill moves no contig to the other haplotype and writes no `<prefix>.primary.*` files. Only other `--part_phase` samples bridge the gaps of a `--part_phase` sample, and a join may switch haplotype. Other samples are joined within the original haplotype.

| Option | What it controls |
| --- | --- |
| `--trio PAT,MAT` | Father and mother of the `--full_phase` children. |
| `--full_phase STR ...` | Samples whose haplotypes each come from one parent; needs `--trio`. List the trio-binned children, and a parent that is trio-binned too. |
| `--part_phase STR ...` | Hi-C or Pore-C phased samples, trusted only within each contig (beta). |
| `--max_depth INT` `[100000]` | Most nodes walked inside one bubble or gap. |
| `--max_states INT` `[1000000]` | Most search steps for one bubble or gap walk. |
| `--min_match FLOAT` `[0.9]` | Minimum matching-base fraction in relocation and deduplication alignments. |
| `--min_ali_ratio FLOAT` `[0.05]` | Minimum aligned fraction in relocation and deduplication alignments. |
| `--misasm_len INT` `[10Mb]` | Minimum low-support sequence at a contig end. |
| `--min_cov FLOAT` `[0.7]` | Fraction of a contig end that one other component must cover, to cut the end off and relocate it there. |
| `--min_haps INT\|auto` `[auto]` | Minimum supporting haplotypes, computed per component. Use an integer to replace the automatic 2/3-haplotype rule. |
| `--ctg_side INT` `[2Mb]` | Relocated contig ends may also go to contig stretches longer than this that a component backbone misses; `0` disables. |
| `--min_mapq INT` `[30]` | Minimum mapping quality in relocation and deduplication alignments. |
| `--min_contig INT` `[1Mb]` | Shortest contig considered as evidence; shorter ones stay out of the primary haplotypes. |
| `--max_gap INT` `[5Mb]` | Largest graph gap eligible for filling. |
| `--max_discard INT` `[500kb]` | Maximum sequence discarded from either target contig. |
| `--max_overlap FLOAT` `[0.1]` | Largest allowed overlap between the two target contigs. |
| `--min_shared INT` `[1Mb]` | Sequence of shared nodes a bridging contig needs with each target contig. |
| `--span_sim FLOAT` `[0.7]` | Prefer joins that the sample's other haplotype spans with this shared-node similarity to each side. |
| `--phase_len INT` `[10]` | Use only bubbles whose every internal path is at most this many bp. |
| `--phase_win INT` `[500kb]` | Match haplotypes across a gap using the bubbles within this distance of each end; a boundary with no bubble evidence is reported as `.`. |
| `--dedup_sim FLOAT` `[0.95]` | Similarity threshold for removing redundant contigs/components. |
| `--dedup_len INT` `[10Mb]` | The contigs of a primary component up to this size go on the haplotype that does not hold them yet; the others go to lowQ, or are dropped when `--dedup_sim` of one aligns to a larger contig. |
| `--haploid_overlap FLOAT` `[0]` | Moves a chrX/chrY split over two haplotypes onto the longer one, as `msreads` does (`0` disables). Not needed after `msfix`; set it, e.g. `0.5`, for other graphs, not with `--trio`. |
| `--haploid_dup FLOAT` `[0.999]` | Removes or trims the duplicate contigs the move leaves, as `msreads` does (`0` disables). |
| `--misplaced_overlap FLOAT` `[0]` | Moves a contig on the wrong haplotype into a gap of the other one, as `msreads` does (`0` disables). Not needed after `msfix`; set it, e.g. `0.9`, for other graphs, not with `--trio`. |

## `file2map` and `liftover`: move BED coordinates

A `.map` contains pairs of equivalent coordinate intervals. `collapse` and `deoverlap` write maps automatically; `file2map` creates one from GFA A-lines or a PAF alignment.

```bash
minimap2 -cx asm5 --secondary=no reference.fa assembly.fa > assembly.paf
liftasm file2map -i assembly.paf -o assembly.paf.map

liftasm liftover \
  -t 8 \
  -m out.iter3.collapse.map assembly.paf.map \
  --paf assembly.paf \
  -b intervals.bed \
  -o intervals.reference.bed
```

PAF conversion requires minimap2 `-c` so each alignment has a `cg` CIGAR tag. The reference and query names in that PAF must be different, and cannot contain `:`, `-`, or `+`.

| Option | What it controls |
| --- | --- |
| `file2map --min_ali_len INT` `[50kb]` | Minimum PAF alignment length retained. |
| `file2map --min_mapq INT` `[5]` | Minimum PAF MAPQ retained. |
| `liftover -m FILE ...` | One or more maps, in any order that creates a connected coordinate path. |
| `liftover --min_frac FLOAT` `[0.9]` | Minimum fraction of a BED interval that must map. |
| `liftover --lift_hops INT` `[8]` | Maximum number of map records chained to reach a contig. |
| `liftover --regex STR` | Keep only destination labels matching a regular expression. |
| `liftover --check -r FASTA` | Check sequence consistency. |

## `mapq_boost`: correct homology-driven MAPQ loss

`mapq_boost` is intended for reads aligned to their own diploid genome. It changes MAPQ only when the alternative placements of a read correspond through the supplied homology map.

All secondary alignments of each read must be visible to the command, as separate secondary records or in alternative-alignment tags such as BWA's `XA`. Records with the same read name must be consecutive: sort a coordinate-sorted BAM by query name first.

```bash
samtools sort -n -@ 8 -o reads.namesort.bam reads.bam
liftasm mapq_boost \
  -t 8 --io_threads 8 --name_check \
  -i reads.namesort.bam \
  -o reads.boosted.bam \
  -m out.iter3.collapse.map
```

| Option | What it controls |
| --- | --- |
| `--mapq_low INT` `[3]` | Only alignments with MAPQ at or below this value are candidates for boosting. |
| `--mapq_cap INT` `[60]` | Hard ceiling for a boosted MAPQ. |
| `--name_check` | Stop with an error if the input is not sorted by read name. |
| `--sub_ovlp_frac FLOAT` `[0.95]` | How much two alignments must overlap on the read before they are compared together. |
| `--lift_hops INT` `[8]` | Search depth through the homology map. |
| `--io_threads INT` `[4]` | HTSlib input/output threads; independent of compute `-t`. |
| `-g FASTA -e MOTIF [MOTIF ...] --rc` | Optional restriction-site evidence for Hi-C, Pore-C, or CiFi data. `^` marks the cut position. |

The advanced `--scale_*`, `--weight_*`, and `--close_as_eps` options weight MAPQ, alignment score, match length, edit distance, and restriction-site evidence.

## `deoverlap`: create a standalone non-overlap graph

`deoverlap` is useful when another program needs a non-overlap graph, or to inspect this intermediate graph.

```bash
liftasm deoverlap \
  -t 16 \
  -g blood.p_utg.gfa \
  -n blood
```

It produces `.deoverlap.gfa`, `.deoverlap.noseq.gfa`, and `.deoverlap.map` files. `--min_match` `[0.9]`, `--min_ali_ratio` `[0.001]`, and `--min_mapq` `[30]` filter alignments used to resolve overlaps. `--trim_len` and `--trim_ovlp` are advanced controls for trimming small overlaps between long alignments.

## Checking a run

For any command, start by saving the invoked command and inspecting the generated files:

```bash
liftasm collapse --help
liftasm collapse --advanced
liftasm gapfill --help
```

For graph operations, keep the final `.gfa`, `.map`, and gapfill reports together. For MAPQ boosting, inspect the change count in the program log and compare downstream results with the unmodified BAM. For liftover, check the maps with `--check -r FASTA`.
