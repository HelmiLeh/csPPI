"""Tests on a minimal synthetic complex: one N-H...O hydrogen bond across chains A and C."""
import numpy as np
from csppi.core import read_frames, analyse

def _atom(i, name, res, ch, num, xyz, el):
    return f"ATOM  {i:5d} {name:<4s} {res:>3s} {ch}{num:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           {el}\n"

def make_pdb(tmp_path, dist=2.9):
    lines = [_atom(1, "N", "ASN", "A", 1, (0, 0, 0), "N"), _atom(2, "H", "ASN", "A", 1, (1.0, 0, 0), "H"),
             _atom(3, "O", "GLY", "C", 1, (dist, 0, 0), "O")]
    p = tmp_path / "toy.pdb"; p.write_text("".join(lines) + "END\n"); return str(p)

def test_hbond_detected(tmp_path):
    atoms, X = read_frames(make_pdb(tmp_path))
    res = analyse(atoms, X, ["A"], ["C"])
    assert len(res["hb"]) == 1
    assert abs(list(res["hbd"].values())[0] - 2.9) < 0.01

def test_hbond_too_far(tmp_path):
    atoms, X = read_frames(make_pdb(tmp_path, dist=4.2))
    assert len(analyse(atoms, X, ["A"], ["C"])["hb"]) == 0
