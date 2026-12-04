# Examples

`6UVO.pdb`: crystal structure of Fab 3G12 (chains H, L) bound to the RSV G central conserved domain (chain D), from the RCSB PDB.

```bash
mkdir -p results
csppi all examples/6UVO.pdb --g1 H L --g2 D --out results/6UVO
```

Pre-computed outputs are in `6UVO_output/`.
