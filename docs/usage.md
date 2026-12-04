# Usage notes

## Choosing chains
`--g1` and `--g2` take chain IDs. All reported interactions are between g1 and g2 only. With two g1 chains and one g2 chain,
`csppi ladder` draws the combined layout (g1[0] | g2 | g1[1]); otherwise it draws one panel per chain pair.

## Output files (prefix `--out`)
| File | Content |
|---|---|
| `_hbonds.csv` | donor/acceptor residues and atoms, mean distance, occupancy |
| `_hydrophobic.csv`, `_contacts.csv` | residue pairs with occupancy |
| `_summary.txt` | frames, buried surface area, counts |
| `_2D.png` | residue-network diagram |
| `_ladder.png` | PDBsum-style interface diagram |
| `_3D.html` | interactive viewer (needs internet to load 3Dmol.js) |
| `.png`, `.pse` | PyMOL snapshot and session |

## Residue numbering
Residue numbers are those in the input PDB. Complementarity-determining region (CDR) assignment is not performed; renumber the
antibody with an antibody numbering tool (for example Kabat or IMGT) if you need CDR labels.

## Example figures
`docs/images/` holds example figures made from a simulation snapshot. Replace them with figures from public data before release.
