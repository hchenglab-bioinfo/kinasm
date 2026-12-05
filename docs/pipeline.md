# Several tissues

## Quick start

```{include} ../README.md
:start-after: "## Quick start: several tissues"
:end-before: "The main outputs:"
```

The final haplotypes are `out.<sample>.hap{1,2}.gapfill.gfa.gz` for each sample and `out.primary.hap{1,2}.gapfill.gfa.gz` for the best sample per component; [Output files](outputs.md#gapfill) lists everything `gapfill` writes.

## The input table

```{include} ../README.md
:start-after: "## The input table"
:end-before: "## Other uses"
```

## UTG mode

With only the `sample` and `utg` columns, `collapse` merges the `p_utg` graphs alone:

```bash
kinasm collapse -t 16 -i samples.utg.tsv
```

The original overlap graphs can be given directly; `collapse` removes the overlaps itself.
