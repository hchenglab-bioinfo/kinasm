# Families, Hi-C and haploid chromosomes

## Families with trio-binned children

```{include} ../README.md
:start-after: "## Quick start: a family trio"
:end-before: "## Quick start: several tissues"
```

In the child's VCFs from step 2, `denovo` in the `MT` field marks the possible de novo alleles. In a trio run, leave `--mosaic_freq`, `--haploid_overlap` and `--misplaced_overlap` at 0, and do not use `--haploid_ref` or `--part_phase all`.

## Hi-C or Pore-C phased samples

List the Hi-C or Pore-C phased samples with `--part_phase`, or give `coasm` for the co-assemblies phased the same way, or `all` for every sample and co-assembly:

```bash
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz --part_phase all
```

A gap then takes a copy of another `--part_phase` sample's contig, and joined contigs move onto one haplotype.

## Haploid chromosomes

`--haploid_ref` takes a FASTA of the haploid chromosomes with their PARs, one unmasked record each, e.g. chrX then chrY of T2T-CHM13v2.0. In a sample carrying all of them, the 1st, 3rd ... records go on hap1 and the 2nd, 4th ... on hap2:

```bash
kinasm gapfill -t 16 -i samples.tsv -g out.msfix.gfa.gz \
    --haploid_ref chm13v2.0.chrXY.fa
```
