"""Command-line interface:  csppi analyze | ladder | snapshot | all"""
import argparse, sys
from . import __version__


def _common(p):
    p.add_argument("pdb", help="PDB file (single frame or multi-MODEL; hydrogens required for H-bonds)")
    p.add_argument("--g1", nargs="+", required=True, help="chain IDs of group 1, e.g. antibody: A B")
    p.add_argument("--g2", nargs="+", required=True, help="chain IDs of group 2, e.g. antigen: C")
    p.add_argument("--out", default="csppi_out", help="output prefix (default: csppi_out)")
    p.add_argument("--hbond-mode", choices=["auto", "geometry", "distance"], default="auto", help="auto: full H-bond geometry if hydrogens are present, otherwise heavy-atom N/O distance (2.5-3.5 A)")
    p.add_argument("--min-occ", type=float, default=0.0, help="multi-frame input: keep contacts with occupancy >= value (0-1)")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="csppi", description="csPPI: custom standalone protein-protein interaction analysis")
    ap.add_argument("--version", action="version", version=f"csPPI {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    _common(sub.add_parser("analyze", help="tables (CSV), summary, 2D network diagram and interactive 3D HTML"))
    _common(sub.add_parser("ladder", help="PDBsum-style residue-residue interface diagram"))
    sp = sub.add_parser("snapshot", help="PyMOL-style ray-traced snapshot (needs pymol-open-source)"); _common(sp)
    sp.add_argument("--session", action="store_true", help="also save a PyMOL session (.pse)")
    _common(sub.add_parser("all", help="run analyze + ladder + snapshot"))
    a = ap.parse_args(argv)

    if a.cmd in ("analyze", "all"):
        from .core import read_frames, analyse, write_csv
        from .network2d import plot2d
        from .viewer3d import viewer3d
        atoms, X = read_frames(a.pdb); res = analyse(atoms, X, a.g1, a.g2, hb_mode=a.hbond_mode)
        write_csv(res, a.out); plot2d(res, a.g1, a.g2, a.out, a.min_occ); viewer3d(a.pdb, atoms, X, res, a.g1, a.g2, a.out)
        print(open(a.out + "_summary.txt").read())
    if a.cmd in ("ladder", "all"):
        from .ladder import run_ladder
        print("wrote", run_ladder(a.pdb, a.g1, a.g2, a.out, a.min_occ, a.hbond_mode))
    if a.cmd in ("snapshot", "all"):
        try:
            from .snapshot import run_snapshot
            run_snapshot(a.pdb, a.g1, a.g2, a.out, a.min_occ, session=getattr(a, "session", a.cmd == "all"), hb_mode=a.hbond_mode)
            print("wrote", a.out + ".png")      # PyMOL quits the process after rendering; keep this last
        except ImportError as e:
            print("Snapshot skipped: PyMOL could not be imported "
                  "(try: conda install -c conda-forge pymol-open-source, or use a plain venv).\n", e)
            return 1 if a.cmd == "snapshot" else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
