# Changelog

## v0.3.3 (one-command trio and samples) (2026-12-13)

### Added

- `kinasm trio` and `kinasm samples` run all steps in one command, each step in a numbered folder under `-o`. Run the same command again to resume.
- `coasm` co-assembles the reads of each `msreads` region with hifiasm and writes the table for `msfix -a`. Before, you wrote this step yourself.
- `denovo` checks the child's de novo candidates against the parents' assemblies and HiFi reads. Before, this needed denovocall.
- The input table takes `role`, `hifi`, `hifi_bam`, `ont`, `ont_bam`, `hic_r1` and `hic_r2` columns. `collapse`, `msreads`, `coasm`, `gapfill` and `denovo` read the same table.
- `msreads`, `msfix` and `gapfill` have `--resume`. A step reruns when its inputs or options changed; its `.done` files are plain text, one line per option, input and output.

### Changed

- `gapfill` needs `-i`, the table given to `collapse`. It finds a trio from the `role` column (`pat`, `mat`, `child`); `--trio` and `--full_phase` are gone. With these roles, `collapse` uses `--repeat_mask 0,0,0` by default.
- Input files and option values are checked before a run starts, with one message saying what to fix.
- `seq --path` and `align --paf` have no short `-p` any more; `-p` is the output prefix in every other command.
- Errors exit with a code that tells their kind (1 command line, 2 input file, 3 reading or writing, 4 memory, 5 another program, 6 internal). Before, most exited with 1.

## v0.3.2 (genotypes inside large bubbles) (2026-12-10)

### Fixed

- `gapfill` and `bubble` write the genotypes of VCF records that lie inside larger records. Before, these were left as `.`.

## v0.3.1 (faster VCF writing) (2026-12-09)

### Fixed

- `gapfill` and `bubble` write the VCF quickly when the graph has large bubbles. Before, writing one VCF could take about an hour.
