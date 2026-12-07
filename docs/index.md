# kinasm

kinasm merges the [hifiasm](https://github.com/chhylp123/hifiasm) assembly graphs of related genomes into one graph. Sequence they share becomes shared nodes. Its main use is a family trio: it fills the gaps in a child's haplotypes with sequence from its parents and writes the child's variants, which you then filter with [denovocall](https://github.com/duzezhen/denovocall). It also merges several tissues or samples of one person and fills the gaps in each sample's contigs.

## Family trio

List the child NA12877, its father NA12889 and its mother NA12890 in `family.tsv` ([the input table](pipeline.md#the-input-table)), then run:

```bash
# 1. merge the family's graphs
kinasm collapse -t 16 -i family.tsv --repeat_mask 0,0,0
# 2. fill the gaps and write the child's variants on its hifiasm contigs
kinasm gapfill -t 16 -g out.iter3.collapse.gfa.gz \
    --trio NA12889,NA12890 --full_phase NA12877 --vcf_coord original
# 3. filter out.NA12877.hap1.bubbles.vcf.gz and hap2 with denovocall
```

[Families with trio-binned children](phasing.md#families-with-trio-binned-children) has the full example, with the denovocall step.

## Several tissues

List each sample's `p_utg` graph and its hap1 and hap2 `p_ctg` graphs in `samples.ctg.tsv` ([the input table](pipeline.md#the-input-table)), then run:

```bash
# 1. merge the graphs
kinasm collapse -t 16 -i samples.ctg.tsv
# 2. find low-confidence and gap regions and list their reads
kinasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.ctg.tsv -m out.*.map.gz
# 3. assemble each region's reads (e.g. hifiasm); list the assemblies in coasm.tsv
# 4. add the co-assemblies to the graph
kinasm msfix -t 16 -g out.iter3.collapse.gfa.gz -r out.msreads.regions.tsv -a coasm.tsv
# 5. fill the gaps and write the final haplotypes
kinasm gapfill -t 16 -g out.msfix.gfa.gz --haploid_ref chm13v2.0.chrXY.fa
```

[Several tissues](pipeline.md) has the full example, with a script for [step 3](pipeline.md#3-co-assemble-each-region). [Output files](outputs.md) lists what each step writes.

## Installation

From Bioconda (beta):

```{include} ../README.md
:start-after: "### Bioconda (beta)"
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
phasing
pipeline
outputs
options
coordinate-maps
other-commands
changelog
```
