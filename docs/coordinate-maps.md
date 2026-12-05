# Coordinate maps

`.map` files link the coordinates of assemblies and graphs. `collapse`, `msfix`, `augment` and `deoverlap` write them, and `file2map` makes them from other alignments. `msreads`, `mapq_boost` and `liftover` use them.

## file2map

`file2map` converts a PAF from minimap2 `-c`, with one alignment per region, or the read placements (A lines) of a GFA. The reference and query names of the PAF must differ and must not contain `:`, `-` or `+`.

```bash
minimap2 -t 8 --eqx -cx asm5 --secondary=no reference.fa query.fa -o aln.paf
kinasm file2map -i aln.paf -o aln.map
```

`--min_ali_len INT` [50kb], `--min_mapq INT` [5]
: use only PAF records of at least `--min_ali_len` bp with mapping quality at least `--min_mapq`.

## mapq_boost

```{include} ../README.md
:start-after: "### Fix MAPQ with `mapq_boost`"
:end-before: "### Move BED intervals with `liftover`"
```

`--name_check`
: stop with an error if the input is not sorted by read name.

`-g FILE`, `-e STR ...`, `--rc`
: for enzyme-cut reads such as Hi-C, Pore-C or CiFi, give the reference FASTA of the alignments with `-g` and the restriction sites with `-e`, the cut marked `^` (e.g. `G^AATTC`); add `--rc` to also search their reverse complements.

## liftover

```{include} ../README.md
:start-after: "### Move BED intervals with `liftover`"
:end-before: "## Help and documentation"
```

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
