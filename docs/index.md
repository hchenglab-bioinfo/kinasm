# liftasm

```{include} ../README.md
:start-after: "# liftasm"
:end-before: "For a family with trio-binned children"
```

## Which page to read

- Several tissues or samples, each with a `p_utg` GFA and hap1/hap2 `p_ctg` GFAs: [Main pipeline](pipeline.md).
- A family with trio-binned children, Hi-C or Pore-C phased samples, or haploid chromosomes such as chrX/chrY: [Families, Hi-C and haploid chromosomes](phasing.md).
- hifiasm `p_utg` GFAs only: [UTG mode](pipeline.md#utg-mode).
- What the main pipeline writes: [Output files](outputs.md).
- SAM/BAM aligned to a diploid genome, or BED intervals to move: [Coordinate maps](coordinate-maps.md).
- The graph tools and advanced commands: [Other commands](other-commands.md).
- The options worth changing: [Options](options.md).
- What changed in each version: [Changelog](changelog.md).

## Installation

```{include} ../README.md
:start-after: "## Installation"
:end-before: "## Quick start"
```

## Getting help

`liftasm -H` lists every command. `liftasm <command> -h` shows the main options of a command, and `-H` shows all of them.

## Limitations

```{include} ../README.md
:start-after: "## Limitations"
:end-before: "## License"
```

```{toctree}
:hidden:

pipeline
phasing
outputs
coordinate-maps
other-commands
options
changelog
```
