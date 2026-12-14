# kinasm

kinasm merges the [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs of related genomes into one graph. Sequence they share becomes shared nodes. Its main use is a family trio: it fills the gaps in a child's haplotypes with sequence from its parents, writes the child's variants, and checks which of them are de novo. It also merges several tissues or samples of one person and fills the gaps in each sample's contigs.

## Family trio

List the child NA12877, its father NA12889 and its mother NA12890 in `family.tsv`, with their roles and HiFi reads ([the input table](inputs.md#the-input-table)). Optionally, list unrelated haplotypes in `hprc_panel.txt` and the child's own children in `offspring.tsv` ([panel and offspring files](inputs.md#panel-and-offspring-files)). Then run:

```bash
kinasm trio -t 32 -i family.tsv -o family --denovo_ref GRCh38.fa \
    --denovo_panel hprc_panel.txt --denovo_offspring offspring.tsv
```

or the steps one by one:

```bash
# 1. merge the family's graphs
kinasm collapse -t 16 -i family.tsv
# 2. fill the gaps and write the child's variants on its hifiasm contigs
kinasm gapfill -t 16 -i family.tsv -g out.iter3.collapse.gfa.gz --vcf_coord original
# 3. check the de novo candidates
kinasm denovo -t 16 -i family.tsv --ref GRCh38.fa \
    --panel hprc_panel.txt --offspring offspring.tsv \
    --vcf out.NA12877.hap1.bubbles.vcf.gz out.NA12877.hap2.bubbles.vcf.gz
```

[Families with trio-binned children](phasing.md#families-with-trio-binned-children) has the full example.

## Several tissues

List each sample's `p_utg` graph, its hap1 and hap2 `p_ctg` graphs and its HiFi reads in `samples.tsv` ([the input table](inputs.md#the-input-table)), then run:

```bash
kinasm samples -t 32 -i samples.tsv -o donor \
    --hifiasm 'hifiasm -t {threads} -o {out} {hifi}' \
    --haploid_ref chm13v2.0.chrXY.fa
```

or the steps one by one:

```bash
# 1. merge the graphs
kinasm collapse -t 16 -i samples.tsv
# 2. find low-confidence and gap regions and list their reads
kinasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.tsv -m out.*.map.gz
# 3. co-assemble each region's reads with hifiasm
kinasm coasm -t 16 -i samples.tsv --msreads out \
    --hifiasm 'hifiasm -t {threads} -o {out} {hifi}'
# 4. add the co-assemblies to the graph
kinasm msfix -t 16 -g out.iter3.collapse.gfa.gz \
    -r out.msreads.regions.tsv -a out.coasm.tsv
# 5. fill the gaps and write the final haplotypes
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz \
    --haploid_ref chm13v2.0.chrXY.fa
```

[Several tissues](pipeline.md) has the full example. [Output files](outputs.md) lists what each step writes.

## Installation

From Bioconda:

```{include} ../README.md
:start-after: "### Bioconda"
:end-before: "## Quick start: a family trio"
```

`conda activate kinasm` also turns on Tab completion in Bash. To build kinasm yourself, see [Build from source](source-build.md).

## Other uses

- Hi-C or Pore-C phased samples, or haploid chromosomes such as chrX/chrY: [Families, Hi-C and haploid chromosomes](phasing.md)
- Only `p_utg` graphs: [UTG mode](pipeline.md#utg-mode)
- Fix the MAPQ of SAM/BAM reads aligned to a diploid genome, or move BED intervals: [Coordinate maps](coordinate-maps.md)
- Graph tools and advanced commands: [Other commands](other-commands.md)

## Getting help

`kinasm -H` lists every command. `kinasm <command> -h` shows its main options, and `-H` all of them. [Options](options.md) explains the pipeline options worth changing, and [Changelog](changelog.md) lists what changed in each version.

```{toctree}
:hidden:

source-build
inputs
phasing
pipeline
outputs
options
coordinate-maps
other-commands
changelog
```
