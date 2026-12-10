# kinasm

`kinasm` merges the [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs of related genomes into one graph, where the sequence they share becomes shared nodes. Its main use is a family trio. It fills the gaps in a child's haplotypes with sequence from the parent each came from, and writes the child's variants. You then filter them with [denovocall](https://github.com/duzezhen/denovocall). It also works on several tissues or samples of one person: it finds the regions no sample assembled well and lists their reads for re-assembly, brings the new assemblies into the graph, and fills each sample's contig gaps with sequence the other samples support.

For a family trio:

1. `collapse` merges the graphs.
2. `gapfill --trio` fills the gaps and writes the child's variants.
3. `denovocall` filters the de novo candidates.

For several tissues:

1. `collapse` merges the graphs.
2. `msreads` finds the low-confidence and gap regions and lists their reads.
3. Co-assemble the reads of each region, for example with hifiasm.
4. `msfix` brings these co-assemblies into the graph.
5. `gapfill` fills the contig gaps and writes the final haplotypes.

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

### Bioconda (beta)

```bash
conda create -n kinasm -c conda-forge -c bioconda kinasm
conda activate kinasm
```

## Quick start: a family trio

This example has a child, NA12877, and the parents NA12889 (father) and NA12890 (mother). Each person has a hifiasm `p_utg` graph and hap1 and hap2 `p_ctg` graphs. The child must be a hifiasm trio-binned assembly.

### 1. Collapse the family

List the graphs in `family.tsv`, with a header line:

```text
sample     utg                  ctg1                      ctg2
NA12877    NA12877.p_utg.gfa    NA12877.hap1.p_ctg.gfa    NA12877.hap2.p_ctg.gfa
NA12889    NA12889.p_utg.gfa    NA12889.hap1.p_ctg.gfa    NA12889.hap2.p_ctg.gfa
NA12890    NA12890.p_utg.gfa    NA12890.hap1.p_ctg.gfa    NA12890.hap2.p_ctg.gfa
```

```bash
kinasm collapse -t 16 -i family.tsv --repeat_mask 0,0,0
```

`--repeat_mask 0,0,0` keeps each person's own alleles in tandem repeats. The merged graph is `out.iter3.collapse.gfa.gz`.

### 2. Find the child's variants

```bash
kinasm gapfill -t 16 -g out.iter3.collapse.gfa.gz \
    --trio NA12889,NA12890 --full_phase NA12877 --vcf_coord original
```

`--trio` takes the father and then the mother, and `--full_phase` the child, with the names from the table. Each child haplotype takes gap sequence only from the parent it came from. The child's variants are in `out.NA12877.hap1.bubbles.vcf.gz` and `hap2`, on its own hifiasm contigs (`--vcf_coord original`). `gapfill` also writes each person's gap-filled haplotypes, `out.<sample>.hap1.gapfill.gfa.gz` and `hap2`, but no `out.primary.*` files. With two or more children, give `--vcf_sample` the child to check; otherwise no VCF is written.

### 3. Filter the candidates with denovocall

The VCFs list the child's variants. [denovocall](https://github.com/duzezhen/denovocall) checks them against both parents' assemblies and reads, and keeps de novo SNVs and indels under 50 bp. Install it from its repository:

```bash
git clone https://github.com/duzezhen/denovocall.git
cd denovocall
conda env create -f environment.yml
conda activate denovocall
denovocall -h
```

Then run it where you ran `gapfill`, with the child's two VCFs, a reference genome, and for each person the HiFi reads and the hap1 and hap2 contigs given to `collapse`, as FASTA:

```bash
denovocall --out trio --reference GRCh38.fa \
    --vcf out.NA12877.hap1.bubbles.vcf.gz out.NA12877.hap2.bubbles.vcf.gz \
    --child NA12877 NA12877.h1.fa NA12877.h2.fa --child-hifi NA12877.fq.gz \
    --father NA12889 NA12889.h1.fa NA12889.h2.fa --father-hifi NA12889.fq.gz \
    --mother NA12890 NA12890.h1.fa NA12890.h2.fa --mother-hifi NA12890.fq.gz \
    --panel hprc_panel.txt
```

Use the sample names from the table, and give the VCFs and FASTAs in hap1, hap2 order. `--panel` is optional: it drops alleles found in HPRC haplotypes, listed in `hprc_panel.txt` as one FASTA path per line. The final calls are in `trio/06-results/calls.vcf.gz`, on the reference, and `trio/06-results/report.html` shows how each candidate was filtered.

## Quick start: several tissues

This example has two tissues, `blood` and `heart`. Each has a hifiasm `p_utg` graph and its hap1 and hap2 `p_ctg` graphs.

### 1. Collapse the graphs

List the graphs in `samples.tsv`, with a header line:

```text
sample    utg                  ctg1                         ctg2
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa
```

```bash
kinasm collapse -t 16 -i samples.tsv
```

The merged graph is `out.iter3.collapse.gfa.gz`, from the last of three rounds. The `out.*.collapse.map.gz` files link it to the input contigs, and `out.<sample>.reads.map.gz` to the reads.

### 2. Find the regions to re-assemble

```bash
kinasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.tsv -m out.*.map.gz
```

`out.msreads.regions.tsv` lists the regions. `out.msreads.reads.tsv` lists the reads of each region that needs re-assembly, from all samples (columns `region`, `sample`, `read`, `source`). A region where some sample already has a complete copy needs no reads. If no region is found, still run `msfix` (step 4) with a `coasm.tsv` that has only its header line.

### 3. Co-assemble each region

Assemble the reads of each region from all samples together, and list the hap1 and hap2 `p_ctg` graphs of each region in `coasm.tsv`. For example, with seqkit and hifiasm:

```bash
mkdir -p coasm && printf "region\tctg1\tctg2\n" > coasm.tsv
for L in $(awk -F'\t' 'NR > 1 { print $1 }' out.msreads.reads.tsv | sort -nu); do
    for S in blood heart; do
        awk -F'\t' -v L=$L -v S=$S 'NR > 1 && $1 == L && $2 == S { print $3 }' out.msreads.reads.tsv > coasm/region$L.$S.names
        seqkit grep -f coasm/region$L.$S.names $S.reads.fq.gz
    done | gzip > coasm/region$L.fq.gz
    hifiasm -t 16 -o coasm/region$L coasm/region$L.fq.gz
    printf "%s\t%s\t%s\n" $L $PWD/coasm/region$L.bp.hap1.p_ctg.gfa $PWD/coasm/region$L.bp.hap2.p_ctg.gfa >> coasm.tsv
done
```

### 4. Patch the graph

```bash
kinasm msfix -t 16 -g out.iter3.collapse.gfa.gz -r out.msreads.regions.tsv -a coasm.tsv
```

`msfix` replaces low-confidence stretches, where it can, with the haplotype of a complete sample, or else with a co-assembled contig, and writes the patched graph `out.msfix.gfa.gz`. If you changed `--min_contig`, `--haploid_overlap`, `--haploid_dup` or `--misplaced_overlap` in `msreads`, give `msfix` the same values, and `gapfill` the same `--min_contig`.

### 5. Fill the gaps

```bash
kinasm gapfill -t 16 -g out.msfix.gfa.gz --haploid_ref chm13v2.0.chrXY.fa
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
| `vcf` | Optional, needs `ctg1` and `ctg2`: a VCF of the sample's variants, added to its graph. Use `.` for a sample without one. |

## Other uses

### Fill Hi-C phased samples with `--part_phase`

`--part_phase` lists the Hi-C or Pore-C phased samples (`all` for every sample and co-assembly). Their gaps are filled only from the contigs of other `--part_phase` samples:

```bash
kinasm gapfill -t 16 -g out.msfix.gfa.gz --haploid_ref chm13v2.0.chrXY.fa --part_phase all
```

### Scaffold with `--scaffold_n`

`gapfill` scaffolds by default: it puts 100 N's between neighbouring contigs of one haplotype that no fill joins. To turn it off:

```bash
kinasm gapfill -t 16 -g out.msfix.gfa.gz --haploid_ref chm13v2.0.chrXY.fa --scaffold_n 0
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
