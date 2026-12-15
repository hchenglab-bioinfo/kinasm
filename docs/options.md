# Options

These are the pipeline options worth changing. Every command uses 4 threads by default; change this with `-t`.

## collapse

`-i FILE`
: the input table, see [The input table](inputs.md#the-input-table).

`--iterations INT` [3]
: number of collapse rounds; in CTG mode, `0` stops after merging the samples.

`--ctg_min_len INT` [2Mb]
: CTG mode: drop unmerged and trim merged contigs under INT bp; `0` disables; `--keep_ends` keeps their unshared ends.

`--repeat_mask INT,INT,INT` [24,6,2]
: tandem repeats (min length, max period, max mismatches): in UTG mode they stay unmerged, in CTG mode their bubbles take the alleles of `--repeat_sample`; `0,0,0` disables, the default with `pat` and `mat` roles in `-i`.

`--repeat_sample STR ...` [all, by contig N50]
: CTG mode: samples to take repeat alleles from, best first.

`--resume`
: continue a stopped run from the step it stopped in. A step runs again when its inputs or options changed. `msreads`, `coasm`, `msfix`, `gapfill` and `denovo` have it too.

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

## coasm

`--msreads STR`
: the `msreads` output prefix, e.g. `out`.

`--hifiasm STR`
: the hifiasm command for each region, quoted. `{hifi}` and `{ont}` are the region's reads (left out when a region has none, with its option such as `--ul` if it has one), `{hic_r1}` and `{hic_r2}` the whole Hi-C files, `{threads}` is `--hifiasm_threads` (at most `-t`) and `{out}` the output prefix, e.g. `'hifiasm -t {threads} -o {out} --ul {ont} --h1 {hic_r1} --h2 {hic_r2} {hifi}'`.

`--hifiasm_threads INT` [4]
: threads of each hifiasm run; `-t / INT` regions run at once.

## msfix

`-a FILE`
: co-assembly table with the columns `region`, `ctg1` and `ctg2`: each region's hap1 and hap2 `p_ctg` GFAs.

Give `--min_contig`, `--haploid_overlap`, `--haploid_dup` and `--misplaced_overlap` the values used in [msreads](#msreads).

## gapfill

`-i FILE`
: the input table; `pat`, `mat` and `child` rows in its `role` column make a trio run, on a graph from `collapse` with the same table.

`-g FILE`
: graph from CTG-mode `collapse` or `msfix`; in a trio run, the whole collapse graph.

### Phase options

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
: use contigs of at least INT bp for gaps, and move shorter primary ones to lowQ.

`--max_gap INT` [2Mb]
: fill gaps of at most INT bp; `msfix` co-assemblies may bridge larger ones.

`--scaffold_n INT` [100]
: put INT N's between neighbouring contigs of one haplotype that no fill joins; `0` disables.

### Mutation options

`--vcf_sample STR ...` [primary]
: use the contigs of sample STR as the VCF reference; in a trio run, the children by default; see [Families](phasing.md#families-with-trio-binned-children).

`--vcf_coord STR` [gapfill]
: VCF positions after gap filling, or on the input contigs (`original`, not for the primary).

`--mosaic_freq FLOAT` [0]
: mark VCF alleles carried by at most FLOAT of the samples as mosaic; `0` disables.

### Misplaced contig options

`--haploid_overlap FLOAT` [0], `--misplaced_overlap FLOAT` [0]
: move contigs as `msreads` does; on a graph not from `msfix`, set e.g. `0.5` and `0.9`; not in a trio run.

`--haploid_ref FILE`
: FASTA of the haploid chromosomes, see [Haploid chromosomes](phasing.md#haploid-chromosomes).

## denovo

`--vcf FILE ...`
: each child's VCF from `gapfill --vcf_coord original`, or its hap1 and hap2 VCFs, in `-i` order.

`--ref FILE`
: a reference such as GRCh38; a call needs a unique place on it.

`--panel FILE`
: unrelated haplotypes, as FASTA or a list of FASTA paths, one per line; alleles found there are not de novo. Recommended: it removes many false positives. Takes about 6.5 seconds per haplotype with 32 threads.

`--offspring FILE`
: the child's children, with the columns `sample`, `parent` (the child's name in `-i`), `ctg1`, `ctg2` and optionally `hifi` or `hifi_bam`, to see which calls they inherited; the calls do not change. With reads, about 50 minutes per offspring with 32 threads for 30x HiFi.

`--child_reads INT,FLOAT` [3,0.2]
: the child needs INT reads of the new allele, at least FLOAT of its depth.

`--parent_reads INT,INT,FLOAT` [4,1,0.05]
: each parent needs INT reads of the other allele, and at most INT reads and FLOAT of the new one.

`--max_len INT` [50]
: check SNVs and indels with both alleles shorter than INT bp.

## trio and samples

These run the steps above in one command and take their options. Some carry the step name in front, e.g. `--denovo_ref` for `denovo --ref`; shared ones such as `--min_contig` go to every step that has them. `kinasm trio -H` and `kinasm samples -H` list them all. `-o DIR` is the output folder: each step writes `out.*` in its own numbered folder, and running the same command again resumes a stopped run.
