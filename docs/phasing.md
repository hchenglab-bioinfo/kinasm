# Families, Hi-C and haploid chromosomes

[Options](options.md#gapfill) lists the `gapfill` options used here.

## Families with trio-binned children

```{include} ../README.md
:start-after: "### Families with trio-binned children"
:end-before: "### Collapse `p_utg` graphs only"
```

Each child haplotype takes only its parent's sequence, and the child's VCFs mark de novo alleles with the `MT` tag. With `--trio`, leave `--mosaic_freq`, `--haploid_overlap` and `--misplaced_overlap` at 0, and do not use `--haploid_ref` or `--part_phase all`.

## Hi-C or Pore-C phased samples

List the Hi-C or Pore-C phased samples with `--part_phase`, or give `coasm` for the co-assemblies phased the same way, or `all` for every sample and co-assembly:

```bash
liftasm gapfill -t 16 -g out.msfix.gfa.gz --part_phase all
```

A gap then takes a copy of another `--part_phase` sample's contig, and joined contigs move onto one haplotype.

## Haploid chromosomes

`--haploid_ref` takes a FASTA of the haploid chromosomes with their PARs, one unmasked record each, e.g. chrX then chrY of T2T-CHM13v2.0. In a sample carrying all of them, the 1st, 3rd ... records go on hap1 and the 2nd, 4th ... on hap2:

```bash
liftasm gapfill -t 16 -g out.msfix.gfa.gz --haploid_ref chrX_chrY.fa
```
