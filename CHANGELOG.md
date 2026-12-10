# Changelog

## v0.3.2 (genotypes inside large bubbles) (2026-12-10)

### Fixed

- `gapfill` and `bubble` write the genotypes of VCF records that lie inside larger records. Before, these were left as `.`.

## v0.3.1 (faster VCF writing) (2026-12-09)

### Fixed

- `gapfill` and `bubble` write the VCF quickly when the graph has large bubbles. Before, writing one VCF could take about an hour.
