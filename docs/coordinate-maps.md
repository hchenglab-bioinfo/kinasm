# Coordinate maps

`.map` files link the coordinates of assemblies and graphs. `collapse`, `msfix`, `augment` and `deoverlap` write them, and `file2map` makes them from other alignments. `msreads`, `mapq_boost` and `liftover` use them.

## file2map

`file2map` converts a PAF from minimap2 `-c`, with one alignment per region, or the read placements (A lines) of a GFA. The reference and query names of the PAF must differ and must not contain `:`, `-` or `+`.

```bash
minimap2 -t 8 --eqx -cx asm5 --secondary=no reference.fa query.fa -o aln.paf
liftasm file2map -i aln.paf -o aln.map
```

Give the `.map` file to `liftover -m` or `mapq_boost -m`.

## mapq_boost

```{include} ../README.md
:start-after: "### Fix MAPQ with `mapq_boost`"
:end-before: "## Help and documentation"
```

## liftover

```{include} ../README.md
:start-after: "### Move BED intervals with `liftover`"
:end-before: "### Fix MAPQ with `mapq_boost`"
```
