# Using liftasm

`liftasm <command> -h` lists the options and defaults; `-H` adds the advanced ones. `-t` sets the threads of every command; `collapse` may need about 5 GB RAM per thread. `bubble`, `deoverlap` and `split` take one sample name (`-n`) per GFA, in the same order. The graph tools and advanced commands have one line each in `liftasm -H`.

## Which command to start with

| Input | Command | What it does |
| --- | --- | --- |
| `p_utg` and hap1/hap2 `p_ctg` GFAs of several tissues or samples | `collapse -i samples.ctg.tsv` | CTG mode: merges the contigs into one graph |
| hifiasm `p_utg` GFAs | `collapse -i samples.utg.tsv` | UTG mode: collapses the shared sequence into one graph |
| The CTG-mode graph | `msreads`, `msfix`, `gapfill` | patch low-confidence regions, then fill contig gaps |
| SAM/BAM | `mapq_boost -m` | raises MAPQ lowered only by sequence the two haplotypes share |
| BED intervals | `liftover -m -b` | moves intervals through `.map` files |
| A non-overlap GFA for another tool | `deoverlap -g` | removes the overlaps and writes a map |

## `collapse`

Replaces the sequence the input graphs share with shared nodes. Each round writes a `.map.gz` back to the input coordinates.

The input table has a header line, then one sample per line; spaces or tabs separate the fields, and `#` lines are comments.

| Column | Mode | Content |
| --- | --- | --- |
| `sample` | UTG, CTG | sample name |
| `utg` | UTG, CTG | `p_utg` GFA |
| `ctg1`, `ctg2` | CTG | hap1 and hap2 `p_ctg` GFAs |
| `vcf` | CTG, optional | the sample's VCF, `.` for none |

```text
sample    utg                  ctg1                         ctg2
blood     blood.p_utg.gfa      blood.hap1.p_ctg.gfa         blood.hap2.p_ctg.gfa
heart     heart.p_utg.gfa      heart.hap1.p_ctg.gfa         heart.hap2.p_ctg.gfa
```

```bash
liftasm collapse -t 16 -i samples.ctg.tsv
```

Outputs: `out.iter3.collapse.{gfa,noseq.gfa,map}.gz`; in CTG mode also each sample's collapsed graph and `out.<sample>.reads.map.gz` (its reads on its contigs and unitigs, for `msreads`).

| Option | What it controls |
| --- | --- |
| `--iterations INT` `[3]` | collapse rounds; CTG: `0` stops once the samples are merged |
| `--min_match FLOAT[,..]` `[0.9]` | matching-base fraction of an alignment |
| `--min_ali_ratio FLOAT[,..]` `[0.05,0.01,0.001]` | aligned fraction of the shorter sequence |
| `--min_mapq INT` `[30]` | mapping quality of an alignment |
| `--min_cov FLOAT[,..]` `[0.8]` | shared fraction of the shorter sequence to align or merge two sequences |
| `--min_eq INT[,..]` `[1000,3,3]` | shortest exact match merged |
| `--max_depth INT` `[100000]` | most nodes walked in a bubble |
| `--max_paths INT\|auto` `[auto]` | most paths kept per bubble; `auto`: two per sample, at least 20 |
| `--ctg_min_len INT` `[2Mb]` | CTG: drop shorter contigs that merge with no other; `0` disables |
| `--keep_ends` | CTG: keep the unshared ends of contigs under `--ctg_min_len` |
| `--ctg_side INT` `[2Mb]` | CTG: also align divergent contig stretches longer than this; `0` disables |
| `--anchor_only` | CTG: align paired hap1 and hap2 contigs only where they share reads |
| `--repeat_mask INT,INT,INT` `[24,6,2]` | tandem repeats: UTG leaves them unmerged; CTG: contigs in a bubble alone in a repeat take the alleles of `--repeat_sample`; `0,0,0` disables (use it for a family graph) |
| `--repeat_sample STR ...` `[all, by contig N50]` | CTG: samples to take repeat alleles from, most trusted first |
| `--resume` | continue a stopped run |

A list option takes one value per round; the last repeats. In UTG mode, `--no_cx` also merges complex regions, which is less reliable. For other `--repeat_mask` or `--repeat_sample` values a CTG graph needs only its last round again: delete `out.iter3.collapse.gfa.gz` and rerun with `--resume`.

## `msreads`

Finds the gaps and low-confidence regions of the CTG-mode graph and lists each sample's reads there for co-assembly.

```bash
liftasm msreads -t 16 -g out.iter3.collapse.gfa.gz -i samples.ctg.tsv -m out.*.map.gz
```

Outputs: `out.msreads.regions.tsv` (the regions), `out.msreads.samples.tsv`, `out.msreads.unitigs.tsv` and `out.msreads.reads.tsv` (read names per region and sample).

| Option | What it controls |
| --- | --- |
| `--min_haps INT\|auto` `[auto]` | a node or link has low support when fewer haplotypes pass through it |
| `--win` `[5kb]`, `--step` `[1kb]`, `--frac` `[0.2]` | window size and step along each contig, and the low-support share that makes a window low-confidence |
| `--min_contig INT` `[1Mb]` | shortest contig used; give `msfix` and `gapfill` the same value |
| `--flank INT` `[1Mb]` | up to this much shared sequence added to each side of a region needing reads |
| `--haploid_overlap FLOAT` `[0.5]` | moves a component's shorter haplotype into the longer when less than this share of it overlaps (e.g. a chrX/chrY split over both); give `msfix` the same value |
| `--haploid_dup FLOAT` `[0.999]` | removes or trims the duplicates that move leaves; give `msfix` the same value |
| `--misplaced_overlap FLOAT` `[0.9]` | moves a contig on the wrong haplotype into a gap of the other; give `msfix` the same value |

## `msfix`

Adds the co-assembled contigs to the graph and replaces low-confidence stretches, where it can, with the haplotype of a sample complete over the region, or else with a co-assembled contig.

```bash
liftasm msfix -t 16 -g out.iter3.collapse.gfa.gz -r out.msreads.regions.tsv -a coasm.tsv
```

Outputs: `out.msfix.{gfa,noseq.gfa}.gz` (for `gapfill`), `out.msfix.{collapse.map,paf,all.paf}.gz` and `out.msfix.tsv` (each stretch and what replaced it).

| Option | What it controls |
| --- | --- |
| `-a FILE` | table with `region`, `ctg1` and `ctg2`: the hap1 and hap2 `p_ctg` GFAs co-assembled for each region |
| `--min_cov FLOAT` `[0.8]` | aligned fraction a co-assembled contig needs to be merged |
| `--ali_flank INT` `[2Mb]` | how far from its region a co-assembled contig is aligned |
| `--ctg_side INT` `[500kb]` | also align to divergent stretches longer than this; `0` disables |
| `-z INT` `[400]` | z-drop of the alignments |
| `--min_match` `[0.9]`, `--min_ali_ratio` `[0.001]`, `--min_ali_len` `[10kb]`, `--min_mapq` `[30]` | alignment filters |
| `--min_eq INT` `[3]` | shortest exact match merged |
| `--pair_flank INT` `[50kb]` | how far around a region the replacing haplotypes are compared with the replaced ones |
| `--genotype_tol INT,FLOAT` `[50,0.01]` | length change above which a complete sample's replacement must turn a unique genotype into a shared one |

## `gapfill`

Fills each sample's contig gaps with contigs that span them and writes the final haplotypes. Takes the graph from CTG-mode `collapse` or `msfix`.

```bash
liftasm gapfill -t 16 -g out.msfix.gfa.gz
```

Outputs: `out.gapfill.{tsv,relocations.tsv,html}` (filled and scaffolded gaps, moved contig ends, report), the haplotype GFAs of each sample and of the primary (the best sample per component, a graph part of about a chromosome; `lowQ`: its low-quality contigs), and the VCFs `out.primary.hap{1,2}.gapfill.bubbles.vcf.gz`.

For a family, build the graph with `collapse --repeat_mask 0,0,0`, skip `msreads` and `msfix`, and run `gapfill --trio PAT,MAT --full_phase CHILD` on `out.iter3.collapse.gfa.gz`, e.g. `--trio NA12889,NA12890 --full_phase NA12877`. Each child haplotype takes only its parent's sequence; the VCFs go on the child, with de novo alleles marked (MT tag), and no `out.primary.*` files are written.

| Option | What it controls |
| --- | --- |
| `--trio PAT,MAT` | father and mother of the `--full_phase` children |
| `--full_phase STR ...` | trio-binned samples; needs `--trio` |
| `--part_phase STR ...` | Hi-C or Pore-C phased samples, `coasm`: the co-assemblies phased the same way, `all`: every sample and co-assembly; a gap takes a copy of another `--part_phase` sample's contig, and joined contigs move onto one haplotype |
| `--phase_prob FLOAT` `[0.9]` | join `--part_phase` contigs only where, at each end, at least this share of the phase sites agree with the bridge (`phase_prob` in `out.gapfill.tsv`); `0` disables |
| `--phase_guides INT` `[1]` | join `--part_phase` contigs only where bridges from at least this many other `--part_phase` samples pass `--phase_prob` (a `--haploid_ref` chromosome: any one bridge, no `--phase_prob` check) |
| `--utg_votes INT` `[2]` | join two primary phase blocks where at least this many unitigs of other samples link them and none disagrees; swaps stretches between primary hap1 and hap2 and writes the phase block ends in PB tags (not in lowQ); `0` disables (no PB); off on `--haploid_ref` chromosomes and where the primary is a `--part_phase` sample |
| `--min_contig INT` `[1Mb]` | shortest contig used |
| `--max_gap INT` `[2Mb]` | largest gap filled; `msfix` co-assemblies may bridge larger ones |
| `--scaffold_n INT` `[100]` | N's between neighbouring contigs that no fill joins and that overlap by at most `--max_overlap`; `0` disables |
| `--vcf_sample STR` `[primary]` | sample whose contigs are the VCF reference (`out.STR.hap{1,2}.gapfill.bubbles.vcf.gz`); `--trio`: the child (give it with two or more children) |
| `--vcf_coord STR` `[gapfill]` | VCF positions after gap filling, or on the input contigs (`original`: `out.<sample>.hap{1,2}.bubbles.vcf.gz`) |
| `--mosaic_freq FLOAT` `[0]` | mark alleles carried by at most this share of the samples as mosaic (MT, TF) and write a mosaic GFA; `0` disables, not with `--trio` |
| `--haploid_overlap`, `--misplaced_overlap` `[0]` | move contigs as `msreads` does; set e.g. `0.5` and `0.9` on a graph not from `msfix`; not with `--trio` |
| `--haploid_ref FILE` | FASTA of the haploid chromosomes with their PARs, e.g. chrX then chrY of T2T-CHM13v2.0, one missing in non-carriers; in a sample carrying all of them, the 1st, 3rd ... go on hap1, the 2nd, 4th ... on hap2, a PAR on the haplotype without a copy; not with `--trio` |
| `--haploid_ratio FLOAT` `[0.7]` | share of a contig on one `--haploid_ref` record to put it there |
| `--max_depth` `[100000]`, `--max_states` `[1000000]` | search limits of a bubble or a trio haplotype's gap walk |
| `--max_discard INT` `[200kb]` | most sequence cut from either contig of a gap |
| `--max_overlap FLOAT` `[0.1]` | largest overlap of the two contigs of a gap |
| `--min_shared INT` `[1Mb]` | shared sequence a bridging contig needs with each side |
| `--span_sim FLOAT` `[0.7]` | prefer joins the sample's other haplotype also spans |
| `--phase_len INT` `[10]`, `--phase_win INT` `[500kb]`, `--phase_sites INT` `[1000]` | use bubbles whose paths are at most `--phase_len` bp: within `--phase_win` of each end to rank the bridges of a gap (phase score), the nearest `--phase_sites` phase sites at each end to judge `--part_phase` joins |
| `--dedup_sim FLOAT` `[0.95]` | treat a contig as a copy when this much of it matches a filled gap or larger contigs |
| `--dedup_len INT` `[10Mb]` | a primary component up to this size goes on the haplotype that lacks it; it goes to lowQ instead when that haplotype already has it, or when it lies inside a component with large contigs on the other haplotype only (e.g. male chrY) |
| `--repeat_mask INT,INT,INT` `[18,6,2]` | `--trio`: a child allele that differs from a parent allele only inside one tandem repeat is not de novo; `0,0,0` disables |
| `--misasm_len INT` `[10Mb]`, `--min_haps INT\|auto` `[auto]`, `--min_cov FLOAT` `[0.7]`, `--ctg_side INT` `[2Mb]` | a contig end with at least `--misasm_len` bp of low support (`--min_haps`) is cut off and moved to the one component covering `--min_cov` of it (also to divergent stretches over `--ctg_side`); no check with `--trio` |
| `--min_match` `[0.9]`, `--min_ali_ratio` `[0.05]`, `--min_mapq` `[30]` | alignment filters for moves and deduplication |

## `file2map` and `liftover`

`file2map` makes a `.map` from a PAF (minimap2 `-c`) or GFA A-lines; `collapse` and `deoverlap` write maps themselves. `liftover` moves BED intervals through maps. PAF reference and query names must differ and cannot contain `:`, `-` or `+`.

```bash
minimap2 -cx asm5 --secondary=no reference.fa assembly.fa > assembly.paf
liftasm file2map -i assembly.paf -o assembly.paf.map
liftasm liftover -t 8 -m out.*.collapse.map.gz assembly.paf.map --paf assembly.paf -b intervals.bed -o intervals.reference.bed
```

| Option | What it controls |
| --- | --- |
| `file2map --min_ali_len INT` `[50kb]`, `--min_mapq INT` `[5]` | PAF alignments kept |
| `liftover -m FILE ...` | maps, in any order that connects |
| `liftover --min_frac FLOAT` `[0.9]` | fraction of an interval that must map |
| `liftover --lift_hops INT` `[8]` | most map records chained |
| `liftover --regex STR` | keep only destinations matching it |
| `liftover --check -r FASTA` | check the maps: lift windows of FASTA and compare the bases |

## `mapq_boost`

Raises the MAPQ of reads aligned to their own diploid genome when their other placements are linked to the best one by the map. Keep all secondary alignments of a read (as records or tags like `XA`), next to each other as aligners write them; sort a coordinate-sorted BAM by read name first.

```bash
minimap2 -t 8 --eqx -cx asm5 --secondary=no hap1.fa hap2.fa -o hap1_hap2.paf
liftasm file2map -i hap1_hap2.paf -o hap1_hap2.map
samtools sort -n -@ 8 -o reads.namesort.bam reads.bam
liftasm mapq_boost -t 8 --name_check -m hap1_hap2.map -i reads.namesort.bam -o reads.boosted.bam
```

| Option | What it controls |
| --- | --- |
| `--mapq_low INT` `[3]` | alignments at or below this MAPQ may be raised |
| `--mapq_cap INT` `[60]` | highest MAPQ given |
| `--name_check` | stop if the input is not sorted by read name |
| `--sub_ovlp_frac FLOAT` `[0.95]` | read overlap for two alignments to be compared |
| `--lift_hops INT` `[8]` | most map records chained |
| `--io_threads INT` `[4]` | input/output threads |
| `-g FASTA -e MOTIF ... --rc` | restriction sites for Hi-C, Pore-C or CiFi reads; `^` marks the cut |

## `deoverlap`

Writes a non-overlap graph and its map (`.deoverlap.{gfa,noseq.gfa,map}.gz`), for programs that need one.

```bash
liftasm deoverlap -t 16 -g blood.p_utg.gfa -n blood
```
