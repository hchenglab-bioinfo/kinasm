# Options

These are the options worth changing; `liftasm <command> -H` shows all of them. `-t` sets the threads of every command [4]; `collapse` can need about 5 GB of memory per thread.

## collapse

`-i FILE`
: the input table, see [The input table](pipeline.md#the-input-table).

`--iterations INT` [3]
: number of collapse rounds; in CTG mode, `0` stops after merging the samples.

`--ctg_min_len INT` [2Mb]
: CTG mode: drop unmerged and trim merged contigs under INT bp; `0` disables; `--keep_ends` keeps their unshared ends.

`--repeat_mask INT,INT,INT` [24,6,2]
: tandem repeats (min length, max period, max mismatches): in UTG mode they stay unmerged, in CTG mode their bubbles take the alleles of `--repeat_sample`; `0,0,0` disables, as for a family graph.

`--repeat_sample STR ...` [all, by contig N50]
: CTG mode: samples to take repeat alleles from, best first.

`--resume`
: continue a stopped run from the step it stopped in. For other `--repeat_mask` or `--repeat_sample` values, a CTG run needs only its last round again: delete the last round's graph (`out.iter3.collapse.gfa.gz` by default) and rerun with `--resume`.

## msreads

`-m FILE ...`
: all `.map.gz` files from `collapse`, including the `out.<sample>.reads.map.gz` files.

`--min_contig INT` [1Mb]
: leave out contigs shorter than INT bp; give `msfix` and `gapfill` the same value.

`--haploid_overlap FLOAT` [0.5]
: move a component's shorter haplotype into the longer when less than FLOAT of it overlaps, e.g. a chrX/chrY split over both; `0` disables.

`--haploid_dup FLOAT` [0.999]
: remove the duplicates that move leaves, at least FLOAT similar; `0` disables.

`--misplaced_overlap FLOAT` [0.9]
: move a contig that overlaps its haplotype by FLOAT into a gap of the other; `0` disables.

## msfix

`-a FILE`
: co-assembly table with the columns `region`, `ctg1` and `ctg2`: each region's hap1 and hap2 `p_ctg` GFAs.

Give `--min_contig` [1Mb], `--haploid_overlap` [0.5], `--haploid_dup` [0.999] and `--misplaced_overlap` [0.9] the values used in [msreads](#msreads).

## gapfill

`-g FILE`
: graph from CTG-mode `collapse` or `msfix`; with `--trio`, the whole collapse graph.

### Phase options

`--trio PAT,MAT`
: parents of the `--full_phase` children; needs `collapse --repeat_mask 0,0,0`.

`--full_phase STR ...`
: trio-binned children, each haplotype from one parent; needs `--trio`.

`--part_phase STR ...`
: Hi-C or Pore-C phased samples, `coasm` for such co-assemblies, or `all`.

`--phase_prob FLOAT` [0.9]
: a `--part_phase` join needs FLOAT of the phase sites to agree; `0` disables.

`--phase_guides INT` [1]
: a `--part_phase` join needs INT other samples' bridges to pass `--phase_prob`.

`--utg_votes INT` [2]
: join two primary phase blocks when at least INT unitigs of other samples link them and none disagrees; `0` disables.

### Gap options

`--min_contig INT` [1Mb]
: use contigs of at least INT bp for gaps, and move shorter primary ones to lowQ; give the value used in `msreads`.

`--max_gap INT` [2Mb]
: fill gaps of at most INT bp; `msfix` co-assemblies may bridge larger ones.

`--scaffold_n INT` [100]
: put INT N's between neighbouring contigs that no fill joins; `0` disables.

### Mutation options

`--vcf_sample STR` [primary]
: use the contigs of sample STR as the VCF reference; with `--trio` the default is the child, and with two or more children there is no VCF unless STR is given.

`--vcf_coord STR` [gapfill]
: VCF positions after gap filling, or on the input contigs (`original`, not for the primary).

`--mosaic_freq FLOAT` [0]
: mark VCF alleles carried by at most FLOAT of the samples as mosaic; `0` disables.

### Misplaced contig options

`--haploid_overlap FLOAT` [0], `--misplaced_overlap FLOAT` [0]
: move contigs as `msreads` does; on a graph not from `msfix`, set e.g. `0.5` and `0.9`; not with `--trio`.

`--haploid_ref FILE`
: FASTA of the haploid chromosomes, see [Haploid chromosomes](phasing.md#haploid-chromosomes).

## file2map

`--min_ali_len INT` [50kb], `--min_mapq INT` [5]
: use only PAF records of at least `--min_ali_len` bp with mapping quality at least `--min_mapq`.

## mapq_boost

`--mapq_low INT` [3]
: only alignments with MAPQ at most INT get a new MAPQ.

`--mapq_cap INT` [60]
: cap the new MAPQ at INT.

`--name_check`
: stop with an error if the input is not sorted by read name.

`-g FILE`, `-e STR ...`, `--rc`
: for enzyme-cut data such as Hi-C, Pore-C or CiFi: the reference FASTA of the alignments, the restriction sites with the cut marked `^` (e.g. `G^AATTC`), and also their reverse complements.

## liftover

`-m FILE ...`
: the `.map` files, in any order that connects.

`--paf FILE`
: also lift directly through this PAF, made with minimap2 `-c`.

`--min_frac FLOAT` [0.9]
: report a map hit only if it covers at least FLOAT of the interval.

`--regex STR`
: keep only hits whose contig name matches STR.

`--check`, `-r FILE`
: check the maps instead: lift windows of each sequence in the FASTA/FASTQ of the source and target contigs and compare the bases; no BED is needed, and the summary goes to the log.
