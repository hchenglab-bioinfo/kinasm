# liftasm

`liftasm` is a toolkit for de-overlapping and collapsing [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs. It works directly with `hifiasm` GFA output and can merge multiple GFA graphs, especially assemblies from different tissues of the same individual.

The central `collapse` command reads a header-driven sample/GFA table and selects one of two modes from its columns:

- **p_utg mode:** every row contains a sample name and one `p_utg` GFA. The graphs are de-overlapped when necessary and homologous graph sequence is collapsed.
- **p_ctg mode:** every row contains a sample name, its `p_utg` GFA, and its paired haplotype-contig (`p_ctg`) GFAs. The final combined graph can be passed to `gapfill` to fill supported gaps and identify variants between haplotypes or tissues.

liftasm also writes coordinate maps that can be used for `mapq_boost` and `liftover`.

## Installation

liftasm requires Linux, GCC 12.2 or newer, CMake 3.20 or newer, zlib, bzip2, liblzma, and POSIX threads. `libcurl` is optional.

```bash
git clone https://github.com/duzezhen/liftasm.git
cd liftasm
git submodule update --init --recursive
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

The executable is `build/liftasm`. On a dedicated machine, add `-DLIFTASM_ENABLE_NATIVE=ON` to the CMake command to enable CPU-specific optimization.
Use `-DLIFTASM_ENABLE_CURL=OFF` to disable HTSlib remote URL access explicitly.

### Bash completion

To enable Bash completion, add the following lines to `~/.bashrc`. Replace `/path/to/liftasm` with the absolute path to this repository:

```bash
export PATH="/path/to/liftasm/build:$PATH"

# liftasm Bash completion
_liftasm_completion_file="/path/to/liftasm/completion/liftasm.bash"
if [[ -f "$_liftasm_completion_file" ]]; then
    source "$_liftasm_completion_file"
fi
unset _liftasm_completion_file
```

Reload the configuration with `source ~/.bashrc`. You can then type `liftasm` followed by <kbd>Tab</kbd> to complete subcommands.

## Collapse input table

`collapse -i FILE` requires a header. The first non-empty, non-comment line is the header, and its lowercase column names may appear in any order. Input may be separated by spaces or tabs; tabs are recommended. Blank lines and lines beginning with `#` are ignored.

| Column | Meaning |
| --- | --- |
| `sample` | Unique sample name; required in every mode. |
| `utg` | `p_utg` GFA; required in every mode. |
| `ctg1` | Haplotype-1 `p_ctg` GFA in CTG mode. |
| `ctg2` | Haplotype-2 `p_ctg` GFA in CTG mode. |
| `vcf` | Optional per-sample VCF in CTG mode. Use `.` when a sample has no VCF. |

The accepted header combinations are `sample + utg` for UTG mode and `sample + utg + ctg1 + ctg2 [+ vcf]` for CTG mode. `ctg1` and `ctg2` must appear together, and `vcf` is not supported in UTG mode. Unknown or duplicate columns, missing required columns, repeated sample names, and rows whose field count differs from the header are reported with the file and line number.

## Quick start: collapse a p_utg graph

Use **UTG mode** when the input is one or more `p_utg`-style GFA graphs. You can pass the original overlap graph directly: `collapse` de-overlaps it internally when necessary. Running `deoverlap` first is optional, not required.

Create an input table containing the `sample` and `utg` columns:

```text
sample    utg
blood     blood.p_utg.gfa
heart     heart.p_utg.gfa
```

The same input table can be generated from the shell:

```bash
{ printf "sample\tutg\n"; for s in blood heart; do printf "%s\t%s/%s.p_utg.gfa\n" "$s" "$PWD" "$s"; done; } > samples.utg.tsv
```

```bash
liftasm collapse -t 16 -i samples.utg.tsv
```

## Quick start: collapse haplotype contigs, then fill gaps

Use **CTG mode** when each tissue or sample has paired haplotype-contig GFAs. The `p_utg` GFA, haplotype 1, and haplotype 2 are on the same row:

```text
sample    utg                  ctg1                         ctg2
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa
```

The same input table can be generated from the shell:

```bash
{ printf "sample\tutg\tctg1\tctg2\n"; for s in blood heart; do printf "%s\t%s/%s.p_utg.gfa\t%s/%s.hap1.p_ctg.gfa\t%s/%s.hap2.p_ctg.gfa\n" "$s" "$PWD" "$s" "$PWD" "$s" "$PWD" "$s"; done; } > samples.ctg.tsv
```

```bash
liftasm collapse -t 16 -i samples.ctg.tsv
```

To add variants, include a `vcf` column. Every row must still contain the same number of fields; use `.` for samples without a VCF:

```text
sample    utg                  ctg1                         ctg2                         vcf
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa         blood.vcf.gz
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa         .
```

Run gap filling on the final CTG-mode graph:

```bash
liftasm gapfill -t 16 -g out.iter3.collapse.gfa
```

`gapfill` writes haplotype-specific GFAs for each input tissue or sample, primary haplotype GFAs, primary-coordinate bubble VCFs for hap1 and hap2, and reports named `out.gapfill.tsv`, `out.gapfill.relocations.tsv`, and `out.gapfill.html`.

To extract the reads of gaps and low-confidence regions for local re-assembly:

```bash
liftasm msreads -t 16 -g out.iter3.collapse.gfa -i samples.ctg.tsv -m out.*.map
```

After assembling the reads of each region without a complete sample (for example with hifiasm), patch the graph. `coasm.tsv` has the columns `locus`, `ctg1` and `ctg2`, the hap1 and hap2 p_ctg GFA of each region:

```bash
liftasm msfix -t 16 -g out.iter3.collapse.gfa -l out.msreads.loci.tsv -a coasm.tsv
```

## Main commands

### `collapse`

This is the central command. It searches graph bubbles and longer homologous paths, then merges supported equivalent sequence into shared nodes.

The most useful controls are `--iterations` (how many rounds to run), `--min_match` and `--min_ali_ratio` (how strict alignments must be), `--min_mapq` (minimum alignment confidence), `--min_eq` (minimum exact-match length used to create segment cut points), `--max_depth` and `--max_paths` (how broadly bubbles are explored), and `--ctg_min_len` (ignore short contigs in CTG mode). The default `--min_eq 1000,3,3` uses a conservative first round, then allows shorter exact matches in later rounds to refine the graph.

### `msreads`

Uses the collapsed graph to find gaps and low-confidence regions, then extracts the reads of every sample in each region without a complete sample from its unitigs, for downstream local co-assembly.

### `msfix`

Replaces the low-confidence stretches of each msreads region and collapses the co-assembled contigs into the graph, as bridges for `gapfill`.

### `gapfill`

This command is intended for the final graph from CTG-mode `collapse`. A real spanning contig first establishes the connection and trusted shared-node boundaries; the gap sequence is then chosen by a source-aware node walk rather than copied from that contig. `--full_phase` lists samples with chromosome-scale phase information. Their haplotypes may be paired across a gap using local bubble phase, and only listed full-phase samples can support those connections. Other samples are joined within each haplotype.

Before filling gaps, long low-support contig ends are checked against trusted haplotypes from other components. `--misasm_haps` sets the support threshold per component, and `--min_jaccard` requires one other component to cover the end by itself.

### `file2map` and `liftover`

`liftover` moves BED intervals through one or more map files. Maps can come from `collapse`, `file2map`, or `deoverlap`.

```bash
liftasm liftover \
  -t 8 \
  -m out.iter1.collapse.map out.iter2.collapse.map out.iter3.collapse.map \
  -b regions.bed \
  -o regions.lifted.bed
```

To lift between assemblies or to a reference, first convert a `minimap2` PAF. Generate PAF with `-c` so that it contains CIGAR information.

```bash
minimap2 -cx asm5 --secondary=no -o aln.paf reference.fa assembly.fa
liftasm file2map -i aln.paf -o aln.paf.map

liftasm liftover \
  -t 8 \
  -m graph.map aln.paf.map \
  --paf aln.paf \
  -b regions.bed -o regions.reference.bed
```

### `mapq_boost`

`mapq_boost` is used when reads are aligned to their own diploid genome and homologous sequence between haplotypes causes MAPQ to fall to 0. It uses a homology map to correct this homology-driven ambiguity. The input must contain all secondary alignments for each read, either as separate secondary records or in alternative-alignment tags such as BWA's `XA`. Alignments for the same read must be adjacent; use `samtools sort -n` if necessary.

```bash
# Align hap2 to hap1 and convert the PAF to a homology map
minimap2 -t8 --eqx -cx asm5 --secondary=no hap1.fa hap2.fa -o hap1_hap2.paf
liftasm file2map -i hap1_hap2.paf -o hap1_hap2.map

# Sort the read alignments by read name, then boost MAPQ
samtools sort -n -@ 8 -o reads.namesort.bam reads.bam
liftasm mapq_boost \
  -t 8 --io_threads 8 --name_check \
  -m hap1_hap2.map \
  -i reads.namesort.bam \
  -o reads.boosted.bam
```

It only changes alignments at or below `--mapq_low` (default: 3), never raises them beyond `--mapq_cap` (default: 60), and leaves unsupported ambiguous mappings unchanged.

### `deoverlap`

Use `deoverlap` when you need a non-overlap GFA as a standalone output, for another tool, or for inspection. It is not a prerequisite for UTG-mode `collapse`.

```bash
liftasm deoverlap \
  -t 16 \
  -g blood.p_utg.gfa \
  -n blood
```

## Further reading

[`docs/USAGE.md`](docs/USAGE.md) provides a detailed introduction to every `liftasm` subcommand and its parameters.

## Limitations

The complexity of a collapsed graph depends strongly on the original assembly graph. When multiple `p_utg` graphs are merged, some regions may form tangles. Improving these complex regions is ongoing work.

## License

MIT
