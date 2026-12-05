# Other commands

`bubble`, `deoverlap` and `split` can take a sample name per GFA with `-n`, in the same order; without it they use the names inside a kinasm GFA, else the file name prefix.

## Graph tools

- `clean`: remove UTG links joining unitigs whose reads lie on different contigs (beta).
- `stat`: print the node, link, path and read placement counts of GFA files.
- `seq`: extract sequences along paths from a GFA.
- `bubble`: find bubbles in a GFA and write them as GFA, and as VCF with `--vcf_sample`.
- `augment`: add the ALT alleles of a VCF to a GFA as bubbles.

## Advanced

- `deoverlap`: remove the overlaps between linked nodes, e.g. of hifiasm `p_utg`; writes `out.deoverlap.{gfa,noseq.gfa,map}.gz`.
- `gfa2fa`: write GFA nodes to FASTA (stdout, or the `-o` file, compressed if it ends in `.gz`); `--min_len` pads short nodes with linked-node sequence.
- `depth`: compute the read depth of each GFA node.
- `align`: align reads to the node sequences of a GFA (beta).
- `ressit`: find restriction sites in a genome.
- `split`: write each connected component of a graph to its own GFA.
