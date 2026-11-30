# Other commands

`liftasm <command> -h` shows the main options of each, and `-H` all of them. `bubble`, `deoverlap` and `split` take one sample name (`-n`) per GFA, in the same order.

## Graph tools

- `clean`: remove UTG links joining unitigs whose reads lie on different contigs (beta).
- `stat`: print the node, link, path and read placement counts of GFA files.
- `seq`: extract sequences along paths from a GFA.
- `bubble`: find bubbles in a GFA and write them as GFA (and VCF).
- `augment`: add the ALT alleles of a VCF to a GFA as bubbles.

## Advanced

- `deoverlap`: remove the overlaps between linked nodes, e.g. of hifiasm `p_utg`; writes `out.deoverlap.{gfa,noseq.gfa,map}.gz`.
- `gfa2fa`: write GFA nodes to FASTA, padding short nodes with linked-node sequence.
- `depth`: compute the read depth of each GFA node.
- `align`: align reads to the node sequences of a GFA (beta).
- `ressit`: find restriction sites in a genome.
- `split`: write each connected component of a graph to its own GFA.
