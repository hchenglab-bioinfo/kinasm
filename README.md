# liftasm

`liftasm` merges the [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs of several tissues or samples of one individual into one graph, where the sequence they share becomes shared nodes. On that graph it finds the regions that no sample assembled well and extracts their reads, so you can re-assemble them, for example with hifiasm. It then brings these assemblies into the graph and fills the gaps in each sample's contigs with sequence the other samples support.

The main pipeline:

1. `collapse` merges the graphs.
2. `msreads` finds the low-confidence and gap regions and lists their reads.
3. You assemble the reads of each region, for example with hifiasm.
4. `msfix` brings these co-assemblies into the graph.
5. `gapfill` fills the contig gaps and writes the final haplotypes.

For a family with trio-binned children, run `collapse` with `--repeat_mask 0,0,0`, skip `msreads` and `msfix`, and run `gapfill --trio PAT,MAT --full_phase CHILD` on `out.iter3.collapse.gfa.gz`, with the sample names of the input table.

`collapse` also writes coordinate maps between the input contigs and the merged graph. Use them with `liftover` to move BED intervals, or with `mapq_boost` to fix the MAPQ of reads aligned to a diploid genome.

## Installation

liftasm requires Linux, GCC 12.2 or newer, CMake 3.20 or newer, zlib, bzip2, liblzma, and POSIX threads. `libcurl` is optional.

```bash
git clone https://github.com/hchenglab-bioinfo/liftasm.git
cd liftasm
git submodule update --init --recursive
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

The executable is `build/liftasm`. On a dedicated machine, add `-DLIFTASM_ENABLE_NATIVE=ON` to the CMake command for CPU-specific optimization. Add `-DLIFTASM_ENABLE_CURL=OFF` to turn off remote URL access.

To complete subcommands with <kbd>Tab</kbd>, add these lines to `~/.bashrc`, with `/path/to/liftasm` replaced by the path of this repository, then run `source ~/.bashrc`:

```bash
export PATH="/path/to/liftasm/build:$PATH"
_liftasm_completion_file="/path/to/liftasm/completion/liftasm.bash"
if [[ -f "$_liftasm_completion_file" ]]; then
    source "$_liftasm_completion_file"
fi
unset _liftasm_completion_file
```

## Quick start

This example has two tissues, `blood` and `heart`. Each has a hifiasm `p_utg` graph and its hap1 and hap2 `p_ctg` graphs.

### 1. Collapse the graphs

List the graphs in a table with a header line:

```text
sample    utg                  ctg1                         ctg2
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa
```

```bash
liftasm collapse -t 16 -i samples.ctg.tsv
```

The merged graph is `out.iter3.collapse.gfa.gz`, from the last of three rounds. The `out.*.collapse.map.gz` files link it to the input contigs, and `out.<sample>.reads.map.gz` to the reads. `collapse` can need about 5 GB of memory per thread.

### 2. Find the regions to re-assemble

```bash
liftasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.ctg.tsv -m out.*.map.gz
```

`out.msreads.regions.tsv` lists the regions. `out.msreads.reads.tsv` lists the reads of each region that needs re-assembly, from all samples (columns `region`, `sample`, `read`). A region where some sample already has a complete copy needs no reads. If no region is found, still run `msfix` (step 4) with a `coasm.tsv` that has only its header line.

### 3. Co-assemble each region

Assemble the reads of each region from all samples together, and list the hap1 and hap2 `p_ctg` graphs of each region in `coasm.tsv`. For example, with seqkit and hifiasm:

```bash
mkdir -p coasm && printf "region\tctg1\tctg2\n" > coasm.tsv
for L in $(awk -F'\t' 'NR > 1 { print $1 }' out.msreads.reads.tsv | sort -nu); do
    awk -F'\t' -v L=$L 'NR > 1 && $1 == L { print $3 }' out.msreads.reads.tsv > coasm/region$L.names
    seqkit grep -f coasm/region$L.names blood.reads.fq.gz heart.reads.fq.gz -o coasm/region$L.fq.gz
    hifiasm -t 16 -o coasm/region$L coasm/region$L.fq.gz
    printf "%s\t%s\t%s\n" $L $PWD/coasm/region$L.bp.hap1.p_ctg.gfa $PWD/coasm/region$L.bp.hap2.p_ctg.gfa >> coasm.tsv
done
```

### 4. Patch the graph

```bash
liftasm msfix -t 16 -g out.iter3.collapse.gfa.gz -r out.msreads.regions.tsv -a coasm.tsv
```

`msfix` replaces low-confidence stretches, where it can, with the haplotype of a complete sample, or else with a co-assembled contig, and writes the patched graph `out.msfix.gfa.gz`. If you changed `--min_contig`, `--haploid_overlap`, `--haploid_dup` or `--misplaced_overlap` in `msreads`, give `msfix` the same values, and `gapfill` the same `--min_contig`.

### 5. Fill the gaps

```bash
liftasm gapfill -t 16 -g out.msfix.gfa.gz
```

The main outputs:

- `out.<sample>.hap1.gapfill.gfa.gz` and `hap2`: the gap-filled haplotypes of each sample.
- `out.primary.hap1.gapfill.gfa.gz` and `hap2`: one assembly that takes, for each chromosome, the haplotypes of the best sample. Their variants are in `out.primary.hap1.gapfill.bubbles.vcf.gz` and `hap2`.
- `out.gapfill.tsv` and `out.gapfill.html`: which gaps were filled, and how.

## The input table

`collapse -i` reads a table with a header line. Columns may come in any order, separated by tabs or spaces. Lines starting with `#` are ignored.

| Column | Meaning |
| --- | --- |
| `sample` | Sample name, unique in the table. |
| `utg` | The sample's `p_utg` GFA. |
| `ctg1`, `ctg2` | The sample's hap1 and hap2 `p_ctg` GFAs. |
| `vcf` | Optional, CTG mode only: a VCF of the sample's variants, added to its graph. Use `.` for a sample without one. |

With `sample` and `utg` only, `collapse` runs in UTG mode. With `ctg1` and `ctg2` as well, it runs in CTG mode, which the main pipeline needs.

## Other uses

### Families with trio-binned children

Collapse the family with `--repeat_mask 0,0,0`, then run `gapfill` directly, with the sample names of the input table:

```bash
liftasm collapse -t 16 -i family.tsv --repeat_mask 0,0,0
liftasm gapfill -t 16 -g out.iter3.collapse.gfa.gz --trio PAT,MAT --full_phase CHILD
```

With `--trio`, `gapfill` writes no `out.primary.*` files, and the variants are in `out.CHILD.hap1.gapfill.bubbles.vcf.gz` and `hap2`. With two or more children, there is no VCF unless `--vcf_sample` names a sample.

### Collapse `p_utg` graphs only

```text
sample    utg
blood     blood.p_utg.gfa
heart     heart.p_utg.gfa
```

```bash
liftasm collapse -t 16 -i samples.utg.tsv
```

The original overlap graphs can be given directly; `collapse` removes the overlaps itself. `deoverlap` does this alone, when you need a non-overlap GFA for another tool:

```bash
liftasm deoverlap -t 16 -g blood.p_utg.gfa -n blood
```

### Move BED intervals with `liftover`

`liftover` moves BED intervals through one or more `.map` files, for example between the input contigs and the merged graph:

```bash
liftasm liftover -t 8 -m out.*.collapse.map.gz -b regions.bed -o regions.lifted.bed
```

### Fix MAPQ with `mapq_boost`

When reads are aligned to a diploid genome (hap1 + hap2), reads from sequence the two haplotypes share get MAPQ 0. `mapq_boost` uses a map between the haplotypes to raise the MAPQ of these reads. The input must keep all secondary alignments of each read, as separate records or as tags like BWA's `XA`, with the alignments of a read next to each other (`samtools sort -n`).

```bash
minimap2 -t 8 --eqx -cx asm5 --secondary=no hap1.fa hap2.fa -o hap1_hap2.paf
liftasm file2map -i hap1_hap2.paf -o hap1_hap2.map
samtools sort -n -@ 8 -o reads.namesort.bam reads.bam
liftasm mapq_boost -t 8 --name_check -m hap1_hap2.map -i reads.namesort.bam -o reads.boosted.bam
```

Only alignments with MAPQ at most 3 are raised, to at most 60 (`--mapq_low`, `--mapq_cap`).

## Help and documentation

`liftasm <command> -h` shows the main options of a command, and `-H` shows all of them. The [liftasm documentation](https://liftasm.readthedocs.io) explains each command and the options worth changing.

## Limitations

How clean the merged graph is depends on the input assemblies. When many `p_utg` graphs are merged, some regions can stay tangled; improving them is ongoing work.

## License

MIT
