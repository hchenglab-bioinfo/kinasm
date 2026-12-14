# kinasm

`kinasm` merges the [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs of related genomes into one graph, where the sequence they share becomes shared nodes. Its main use is a family trio. It fills the gaps in a child's haplotypes with sequence from the parent each came from, writes the child's variants, and checks which of them are de novo. It also works on several tissues or samples of one person: it finds the regions no sample assembled well and lists their reads for re-assembly, brings the new assemblies into the graph, and fills each sample's contig gaps with sequence the other samples support.

For a family trio:

1. `collapse` merges the graphs.
2. `gapfill` fills the gaps and writes the child's variants.
3. `denovo` checks the de novo candidates against the parents' assemblies and reads.

For several tissues:

1. `collapse` merges the graphs.
2. `msreads` finds the low-confidence and gap regions and lists their reads.
3. `coasm` co-assembles the reads of each region with hifiasm.
4. `msfix` brings these co-assemblies into the graph.
5. `gapfill` fills the contig gaps and writes the final haplotypes.

`kinasm trio` and `kinasm samples` run these steps in one command.

`collapse` also writes coordinate maps between the input contigs and the merged graph. Use them with `mapq_boost` to fix the MAPQ of reads aligned to a diploid genome, or with `liftover` to move BED intervals.

## Installation

### From source

```bash
git clone --recursive https://github.com/hchenglab-bioinfo/kinasm.git
cd kinasm
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

The executable is `build/kinasm`. On a dedicated machine, add `-DKINASM_ENABLE_NATIVE=ON` to the CMake command for CPU-specific optimization. Add `-DKINASM_ENABLE_CURL=OFF` to turn off remote URL access.

To complete subcommands with <kbd>Tab</kbd>, add these lines to `~/.bashrc`, with `/path/to/kinasm` replaced by the path of this repository, then run `source ~/.bashrc`:

```bash
export PATH="/path/to/kinasm/build:$PATH"
_kinasm_completion_file="/path/to/kinasm/completion/kinasm.bash"
if [[ -f "$_kinasm_completion_file" ]]; then
    source "$_kinasm_completion_file"
fi
unset _kinasm_completion_file
```

### Bioconda

```bash
conda create -n kinasm -c conda-forge -c bioconda kinasm
conda activate kinasm
```

## Quick start: a family trio

This example has a child, NA12877, and the parents NA12889 (father) and NA12890 (mother). Each person has a hifiasm `p_utg` graph and hap1 and hap2 `p_ctg` graphs. The child must be a hifiasm trio-binned assembly.

List the graphs, roles and HiFi reads in `family.tsv`, with a header line:

```text
sample     role     utg                  ctg1                      ctg2                      hifi
NA12877    child    NA12877.p_utg.gfa    NA12877.hap1.p_ctg.gfa    NA12877.hap2.p_ctg.gfa    NA12877.fq.gz
NA12889    pat      NA12889.p_utg.gfa    NA12889.hap1.p_ctg.gfa    NA12889.hap2.p_ctg.gfa    NA12889.fq.gz
NA12890    mat      NA12890.p_utg.gfa    NA12890.hap1.p_ctg.gfa    NA12890.hap2.p_ctg.gfa    NA12890.fq.gz
```

`denovo` also takes two optional files.

`hprc_panel.txt`, for `--panel` (`--denovo_panel` in `kinasm trio`), lists unrelated haplotypes, one FASTA path per line. Recommended: alleles found in these haplotypes are not de novo, which removes many false positives. Mapping each variant window to every haplotype takes about 6.5 seconds per haplotype with 32 threads (50 minutes for 460).

```text
hprc/HG00438.hap1.fa.gz
hprc/HG00438.hap2.fa.gz
hprc/HG00621.hap1.fa.gz
hprc/HG00621.hap2.fa.gz
```

`offspring.tsv`, for `--offspring` (`--denovo_offspring` in `kinasm trio`), lists the child's own children, with a header line. `parent` is the child's name in `family.tsv`. `denovo` reports which calls each of them inherited; this does not change the calls. `hifi` or `hifi_bam` is optional; without reads, inheritance is judged from the assembly alone, which is less reliable. With reads, each offspring takes time: about 50 minutes with 32 threads for 30x HiFi.

```text
sample     parent     ctg1                      ctg2                      hifi
NA12879    NA12877    NA12879.hap1.p_ctg.gfa    NA12879.hap2.p_ctg.gfa    NA12879.fq.gz
NA12881    NA12877    NA12881.hap1.p_ctg.gfa    NA12881.hap2.p_ctg.gfa    NA12881.fq.gz
```

### One command

```bash
kinasm trio -t 32 -i family.tsv -o family --denovo_ref GRCh38.fa \
    --denovo_panel hprc_panel.txt --denovo_offspring offspring.tsv
```

A 30x CEPH trio with a 460-haplotype panel and five offspring took about 10 hours with 32 threads (collapse 1.6 h, gapfill 10 min, denovo 8.4 h). Without the panel and offspring, denovo is much shorter.

Or run the steps one by one:

### 1. Collapse the family

```bash
kinasm collapse -t 16 -i family.tsv
```

The merged graph is `out.iter3.collapse.gfa.gz`.

### 2. Find the child's variants

```bash
kinasm gapfill -t 16 -i family.tsv -g out.iter3.collapse.gfa.gz --vcf_coord original
```

The `pat`, `mat` and `child` roles make this a trio run. Each child haplotype takes gap sequence only from the parent it came from. The child's variants are in `out.NA12877.hap1.bubbles.vcf.gz` and `hap2`, on its own hifiasm contigs (`--vcf_coord original`). `gapfill` also writes each person's gap-filled haplotypes, `out.<sample>.hap1.gapfill.gfa.gz` and `hap2`.

### 3. Check the de novo candidates

```bash
kinasm denovo -t 16 -i family.tsv --ref GRCh38.fa \
    --panel hprc_panel.txt --offspring offspring.tsv \
    --vcf out.NA12877.hap1.bubbles.vcf.gz out.NA12877.hap2.bubbles.vcf.gz
```

`denovo` checks each candidate against both parents' assemblies and HiFi reads, and keeps de novo SNVs and indels under 50 bp. `--ref` places the calls on a reference. `--panel` and `--offspring` are the optional files above.

The calls are in `out.NA12877.denovo.vcf.gz`, and `out.NA12877.denovo.tsv` and `.html` show how each candidate was judged. `out.NA12877.denovo.fa` and `.bam` hold each call's window and the reads used there. To view a call in IGV, load the `.fa` as the genome and the `.bam` as a track, then go to the call's ID and the first number after `allele=` in its FASTA header, e.g. `h1_83438_0_1:20001`. In IGV, group the alignments by the `RG` tag to see whose reads they are (`1_child_`, `2_mat_`, `3_pat_`, `4_offspring_`).

## Quick start: several tissues

This example has two tissues, `blood` and `heart`. Each has a hifiasm `p_utg` graph and its hap1 and hap2 `p_ctg` graphs.

List the graphs and HiFi reads in `samples.tsv`, with a header line:

```text
sample    utg                  ctg1                         ctg2                         hifi
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa         blood.fq.gz
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa         heart.fq.gz
```

### One command

```bash
kinasm samples -t 32 -i samples.tsv -o donor \
    --hifiasm 'hifiasm -t {threads} -o {out} {hifi}' \
    --haploid_ref chm13v2.0.chrXY.fa
```

The gap-filled haplotypes are in `donor/04-gapfill`. `--hifiasm` is the command that co-assembles each region. It runs hifiasm on every gap region, which takes a long time; if you do not need the co-assembly, leave out `--hifiasm` and `samples` skips it. If `hifiasm` is not in your `PATH`, give its full path, e.g. `'/path/to/hifiasm -t {threads} -o {out} {hifi}'`. Run the same command again to resume a stopped run.

Or run the steps one by one:

### 1. Collapse the graphs

```bash
kinasm collapse -t 16 -i samples.tsv
```

The merged graph is `out.iter3.collapse.gfa.gz`, from the last of three rounds. The `out.*.collapse.map.gz` files link it to the input contigs, and `out.<sample>.reads.map.gz` to the reads.

### 2. Find the regions to re-assemble

```bash
kinasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.tsv -m out.*.map.gz
```

`out.msreads.regions.tsv` lists the regions. `out.msreads.reads.tsv` lists the reads of each region that needs re-assembly, from all samples (columns `region`, `sample`, `read`, `source`). A region where some sample already has a complete copy needs no reads.

### 3. Co-assemble each region

```bash
kinasm coasm -t 16 -i samples.tsv --msreads out \
    --hifiasm 'hifiasm -t {threads} -o {out} {hifi}'
```

`coasm` runs hifiasm on the reads of each region from all samples together, and lists the hap1 and hap2 graphs of each region in `out.coasm.tsv`. `{hifi}` and `{ont}` are the region's reads.

### 4. Patch the graph

```bash
kinasm msfix -t 16 -g out.iter3.collapse.gfa.gz \
    -r out.msreads.regions.tsv -a out.coasm.tsv
```

`msfix` replaces low-confidence stretches, where it can, with the haplotype of a complete sample, or else with a co-assembled contig, and writes the patched graph `out.msfix.gfa.gz`. If you changed `--min_contig`, `--haploid_overlap`, `--haploid_dup` or `--misplaced_overlap` in `msreads`, give `msfix` the same values, and `gapfill` the same `--min_contig`.

### 5. Fill the gaps

```bash
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz \
    --haploid_ref chm13v2.0.chrXY.fa
```

The main outputs:

- `out.<sample>.hap1.gapfill.gfa.gz` and `hap2`: the gap-filled haplotypes of each sample.
- `out.primary.hap1.gapfill.gfa.gz` and `hap2`: one assembly that takes, for each chromosome, the haplotypes of the best sample. Their variants are in `out.primary.hap1.gapfill.bubbles.vcf.gz` and `hap2`.
- `out.gapfill.tsv` and `out.gapfill.html`: which gaps were filled, and how.

## The input table

`collapse`, `msreads`, `coasm`, `gapfill`, `denovo`, `trio` and `samples` read the same `-i` table, with a header line, and each uses the columns it needs. Columns may come in any order, separated by tabs or spaces. Lines starting with `#` are ignored.

| Column | Used by | Meaning |
| --- | --- | --- |
| `sample` | all | Sample name, unique in the table. |
| `role` | `collapse`, `gapfill`, `denovo` | `pat`, `mat` or `child`, for a trio. |
| `utg` | `collapse`, `msreads` | The sample's `p_utg` GFA. |
| `ctg1` | `collapse`, `denovo` | The sample's hap1 `p_ctg` GFA. |
| `ctg2` | `collapse`, `denovo` | The sample's hap2 `p_ctg` GFA. |
| `vcf` | `collapse` | Optional, needs `ctg1` and `ctg2`: a VCF of the sample's variants, added to its graph. Use `.` for a sample without one. |
| `hifi` | `coasm`, `denovo` | HiFi reads. |
| `hifi_bam` | `coasm`, `denovo` | HiFi reads as a BAM aligned to the sample's own `ctg1` and `ctg2`, sorted and indexed. |
| `ont` | `coasm` | ONT reads. |
| `ont_bam` | `coasm` | ONT reads as a BAM aligned to the sample's own `ctg1` and `ctg2`, sorted and indexed. With HiFi reads, the ONT reads aligned in each region are added. |
| `hic_r1` | `coasm` | Hi-C read 1. |
| `hic_r2` | `coasm` | Hi-C read 2. |

`a,b` lists several read files in one cell. When both the reads and their BAM are given, the BAM is used.

## Other uses

### Fill Hi-C phased samples with `--part_phase`

`--part_phase` lists the Hi-C or Pore-C phased samples (`all` for every sample and co-assembly). Their gaps are filled only from the contigs of other `--part_phase` samples:

```bash
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz \
    --haploid_ref chm13v2.0.chrXY.fa --part_phase all
```

### Scaffold with `--scaffold_n`

`gapfill` scaffolds by default: it puts 100 N's between neighbouring contigs of one haplotype that no fill joins. To turn it off:

```bash
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz \
    --haploid_ref chm13v2.0.chrXY.fa --scaffold_n 0
```

### Fix MAPQ with `mapq_boost`

When reads are aligned to a diploid genome (hap1 + hap2), reads from sequence the two haplotypes share get a low MAPQ. `mapq_boost` uses a map between the haplotypes to recalculate the MAPQ of these reads. The input must keep all secondary alignments of each read, as separate records or as tags like BWA's `XA`, with the alignments of a read next to each other (`samtools sort -n`).

```bash
minimap2 -t 8 --eqx -cx asm5 --secondary=no hap1.fa hap2.fa -o hap1_hap2.paf
kinasm file2map -i hap1_hap2.paf -o hap1_hap2.map
samtools sort -n -@ 8 -o reads.namesort.bam reads.bam
kinasm mapq_boost -t 8 --name_check -m hap1_hap2.map \
    -i reads.namesort.bam -o reads.boosted.bam
```

Only alignments with MAPQ at most 3 get a new MAPQ, at most 60 (`--mapq_low`, `--mapq_cap`).

### Move BED intervals with `liftover`

`liftover` moves BED intervals through one or more `.map` files, for example between the input contigs and the merged graph:

```bash
kinasm liftover -t 8 -m out.*.collapse.map.gz -b regions.bed -o regions.lifted.bed
```

## Documentation

See the [documentation](https://kinasm.readthedocs.io) for details.

## License

MIT
