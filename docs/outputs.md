# Output files

The pipeline commands name their outputs with the `-p` prefix, `out` by default. Their GFA, `.map`, PAF and VCF files are compressed (`.gz`), and each GFA also comes without sequences as `.noseq.gfa.gz`.

## collapse

- `out.iterN.collapse.{gfa,noseq.gfa,map}.gz`: the graph and map of each round; the last round (`out.iter3` by default) is the merged graph.
- CTG mode: `out.<sample>.collapse.{gfa,noseq.gfa,map}.gz`, each sample's collapsed graph; `out.<sample>.reads.map.gz`, its reads on its contigs and unitigs; `*.paf.gz` and `*.all.paf.gz`, the kept and all contig alignments.

## msreads

- `out.msreads.regions.tsv`: the regions and their boundaries, for `msfix -r`.
- `out.msreads.reads.tsv`: the read names of each region needing reads, per sample, for co-assembly (columns `region`, `sample`, `read`, `source`).
- `out.msreads.samples.tsv` and `out.msreads.unitigs.tsv`: where those reads come from, and the unitigs used.

## msfix

- `out.msfix.{gfa,noseq.gfa}.gz`: the patched graph, with co-assemblies, for `gapfill`.
- `out.msfix.{collapse.map,paf,all.paf}.gz`: the co-assembly map and alignments, if any.
- `out.msfix.tsv`: each low-confidence stretch, its replacement and status.

## gapfill

- `out.<sample>.hap{1,2}.gapfill.{gfa,noseq.gfa}.gz`: each sample's filled haplotypes.
- `out.primary.hap{1,2}.gapfill.{gfa,noseq.gfa}.gz`: one assembly with the haplotypes of the best sample in each component (a graph part of about a chromosome); `out.primary.hap{1,2}.lowQ.gapfill.{gfa,noseq.gfa}.gz`: its low-quality contigs.
- `out.gapfill.tsv`, `out.gapfill.relocations.tsv` and `out.gapfill.html`: the joins, the moved contig ends, and a report of which gaps were filled and how.
- `out.primary.hap{1,2}.gapfill.bubbles.vcf.gz`: the variants on the primary; with `--vcf_sample STR`, on STR instead: `out.STR.hap{1,2}.gapfill.bubbles.vcf.gz`, or `out.STR.hap{1,2}.bubbles.vcf.gz` with `--vcf_coord original`.
- With a non-zero `--mosaic_freq`, a graph around the mosaic sites next to each VCF, e.g. `out.primary.hap1.gapfill.mosaic.gfa.gz`.
- With `--trio`: see [Families with trio-binned children](phasing.md#families-with-trio-binned-children).
