"""PyMOL-style snapshot (requires pymol-open-source)."""
import re
import numpy as np
from .core import read_frames, analyse


def run_snapshot(pdb, g1, g2, out, min_occ=0.0, session=False, w=2400, h=1600, hb_mode="auto"):
    """Ray-traced PNG: antigen cartoon + interacting residues as sticks, H-bonds/hydrophobic/salt-bridge lines."""
    atoms, X = read_frames(pdb); res = analyse(atoms, X, g1, g2, hb_mode=hb_mode)
    key = {(x["ch"], x["num"], x["name"]): i for i, x in enumerate(atoms)}
    parse = lambda s: (s.split(":")[0], int(re.search(r"-?\d+", s.split(":")[1]).group()))
    x0 = X[0]

    import pymol; from pymol import cmd
    pymol.finish_launching(["pymol", "-qc"])
    cmd.load(pdb, "cplx", state=1); cmd.hide("everything"); cmd.bg_color("white")
    cmd.set("antialias", 2); cmd.set("ray_opaque_background", 1); cmd.set("depth_cue", 0); cmd.set("ray_shadows", 0)

    # residues involved in any listed interaction
    def sel(c, n): return f"(cplx and chain {c} and resi {n})"
    inter = set()
    for k, v in list(res["hb"].items()) + list(res["hp"].items()) + list(res["sb"].items()):
        if v < min_occ: continue
        for r in (k[0], k[2]) if len(k) == 4 else k: inter.add(parse(r))
    g2sel = " or ".join(f"chain {c}" for c in g2)
    cmd.show("cartoon", f"cplx and ({g2sel})"); cmd.color("lightorange", f"cplx and ({g2sel})"); cmd.set("cartoon_tube_radius", 0.25)
    cmd.set("cartoon_fancy_helices", 1)
    for c, n in inter:
        s = sel(c, n); cmd.show("sticks", s)
        cmd.color("marine" if c not in g2 else "orange", s)
        cmd.util.cnc(s)                                   # colour heteroatoms N blue, O red
    cmd.set("stick_radius", 0.18); cmd.hide("everything", "hydro")

    def at(i):                                            # robust selection by chain/resi/atom name
        x = atoms[i]; return f"(cplx and chain {x['ch']} and resi {x['num']} and name {x['name']})"
    def dist(name, i, j, color, dashed=True):
        cmd.distance(name, at(i), at(j))
        cmd.color(color, name); cmd.hide("labels", name)
        cmd.set("dash_gap", 0.3 if dashed else 0, name); cmd.set("dash_width", 2.5, name); cmd.set("dash_radius", 0.06, name)

    n = 0
    for (r1, a1, r2, a2), v in res["hb"].items():
        if v < min_occ: continue
        (c1, n1), (c2, n2) = parse(r1), parse(r2); n += 1
        dist(f"hb{n}", key[(c1, n1, a1)], key[(c2, n2, a2)], "blue", dashed=False)
    for (r1, a1, r2, a2), v in res["sb"].items():
        if v < min_occ: continue
        (c1, n1), (c2, n2) = parse(r1), parse(r2); n += 1
        dist(f"sb{n}", key[(c1, n1, a1)], key[(c2, n2, a2)], "yellow")
    for (r1, r2), v in res["hp"].items():                  # closest apolar carbon pair
        if v < min_occ: continue
        (c1, n1), (c2, n2) = parse(r1), parse(r2)
        I = [i for i, x in enumerate(atoms) if x["ch"] == c1 and x["num"] == n1 and x["el"] == "C" and x["name"] not in ("C", "CA")]
        J = [i for i, x in enumerate(atoms) if x["ch"] == c2 and x["num"] == n2 and x["el"] == "C" and x["name"] not in ("C", "CA")]
        d = np.linalg.norm(x0[I][:, None] - x0[J][None], axis=2); p, q = np.unravel_index(d.argmin(), d.shape); n += 1
        dist(f"hp{n}", I[p], J[q], "grey60")

    view = f"(cplx and ({g2sel})) or " + " or ".join(sel(c, n) for c, n in inter) if inter else "cplx"
    cmd.orient(view); cmd.zoom(view, 1, complete=1)
    cmd.png(out + ".png", w, h, dpi=300, ray=1)
    if session: cmd.save(out + ".pse")
    cmd.quit()

    return out + ".png"
