# csPPI

**c**ustom **s**tandalone **P**rotein–**P**rotein **I**nteraction analysis

csPPI is a small, dependency-light Python tool that characterises the interface between two groups of chains
(for example antibody chains versus an antigen peptide) in a PDB file or an MD-derived PDB snapshot. It works
offline, with no web server, and produces tables and publication-style figures.

| Output | Description |
|---|---|
| Interaction tables (CSV) | hydrogen bonds with distances, hydrophobic pairs, residue contacts, with per-frame occupancy for multi-frame input |
| Summary | buried surface area (Shrake–Rupley), counts of each interaction type |
| Residue-network diagram | 2D diagram: group 1 chains left and right, group 2 in the middle |
| PDBsum-style interface diagram | residue-to-residue ladder coloured by residue type |
| Interactive 3D viewer | single HTML file (3Dmol.js): rotate, zoom, hover labels, H-bonds as dashed cylinders |
| PyMOL-style snapshot | ray-traced PNG and optional `.pse` session (needs `pymol-open-source`) |

<p align="center"><img src="docs/images/example_ladder.png" width="48%"> <img src="docs/images/example_snapshot.png" width="48%"></p>

## Installation

```bash
git clone https://github.com/HelmiLeh/csPPI.git
cd csPPI
pip install .                 # core: numpy, scipy, matplotlib
pip install ".[snapshot]"     # optional: adds pymol-open-source for ray-traced snapshots
```

Python 3.9 or newer.

**PyMOL is optional.** `analyze` and `ladder` work without it. If `pip install ".[snapshot]"` fails with a
`GLIBCXX` error (common inside Miniconda), either install PyMOL from conda-forge
(`conda install -c conda-forge pymol-open-source`), use a plain `python -m venv` environment, or skip the snapshot.
With PyMOL missing, `csppi all` prints a message and still writes all other outputs.

Conda users can also create the full environment with `conda env create -f environment.yml`.

## Quick start

```bash
# antibody chains A and B versus antigen chain C
csppi analyze  complex.pdb --g1 A B --g2 C --out results/run1
csppi ladder   complex.pdb --g1 A B --g2 C --out results/run1
csppi snapshot complex.pdb --g1 A B --g2 C --out results/run1 --session
csppi all      complex.pdb --g1 A B --g2 C --out results/run1
```

For a multi-frame PDB (for example from `gmx trjconv -o traj.pdb`), add `--min-occ 0.5` to keep only
contacts present in at least 50% of frames. Extract every n-th frame first for long trajectories.

## Detection criteria

| Interaction | Definition |
|---|---|
| Hydrogen bond | N/O donor carrying H and N/O acceptor on the other group; donor–acceptor ≤ 3.5 Å, H···acceptor ≤ 2.5 Å, donor–H···acceptor angle ≥ 120° |
| Salt bridge | Arg (NH1, NH2, NE) or Lys (NZ) to Asp (OD1, OD2) or Glu (OE1, OE2) within 4.0 Å |
| Hydrophobic contact | side-chain carbons of Ala, Val, Leu, Ile, Met, Phe, Trp, Pro, Tyr within 4.5 Å |
| Other contact | any heavy-atom pair within 4.5 Å |
| Buried surface area | Shrake–Rupley, 1.4 Å probe, 200 points per atom: SASA(group 1) + SASA(group 2) − SASA(complex) |

Thresholds are set in `csppi/core.py` (`analyse`) and can be changed there.

## Limitations

- Hydrogens must be present for hydrogen-bond detection (typical for MD output; add them to crystal structures with, for example, `reduce` or PDB2PQR).
- π-stacking, cation–π and halogen bonds are not detected.
- Atomic radii for the surface area are simple element-based values, so treat the number as approximate.
- The detection rules follow common conventions but are not identical to PLIP, PDBsum or PDBePISA. For publication, validate against one of these tools.
- Contacts show geometry in a simulated or modelled structure. They do not by themselves demonstrate binding affinity or functional activity.

## Repository layout

```
csPPI/
├── csppi/              # package: core analysis, diagrams, viewer, CLI
├── tests/              # pytest unit tests (synthetic complex)
├── docs/               # usage notes and example figures
├── pyproject.toml
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

## Testing

```bash
pip install ".[dev]"
pytest
```

## Citation

If you use csPPI, please cite the repository (see `CITATION.cff`) and the libraries it relies on:
NumPy (Harris et al., 2020), SciPy (Virtanen et al., 2020), Matplotlib (Hunter, 2007), the Shrake–Rupley
algorithm (Shrake & Rupley, 1973) and, for snapshots, PyMOL (Schrödinger, LLC).

## License

MIT, see `LICENSE`.
