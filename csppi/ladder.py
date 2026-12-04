"""
PDBsum-style residue-residue interface diagram (panel 'd' layout):
two columns of residues coloured by type, joined by lines:
  blue solid = hydrogen bond, red solid = salt bridge, orange dashed = non-bonded contact (<=4.5 A)
One figure per antibody chain vs antigen chain(s).  Needs ppi_interface.py in the same folder.
  python interface_ladder.py FILE.pdb --g1 A B --g2 C --out name
"""
import argparse, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from .core import read_frames, analyse

COL = {}  # PDBsum residue-type colours
for r in "ARG LYS HIS".split(): COL[r] = "#2E9BE0"                 # positive
for r in "ASP GLU".split(): COL[r] = "#E8403C"                    # negative
for r in "SER THR GLN ASN".split(): COL[r] = "#2E9E5B"            # neutral
for r in "ALA VAL LEU ILE MET".split(): COL[r] = "#8C8C8C"        # aliphatic
for r in "PHE TYR TRP".split(): COL[r] = "#B07CC6"                # aromatic
for r in "PRO GLY".split(): COL[r] = "#F29A2E"                    # Pro/Gly
COL["CYS"] = "#F2D22E"
num = lambda r: int(re.search(r"-?\d+", r.split(":")[1]).group())
rn = lambda r: re.search(r"[A-Z]{3}", r.split(":")[1]).group()

LEG = ([Line2D([], [], color="#2E86C1", lw=1.6, label="Hydrogen bond"), Line2D([], [], color="#C0392B", lw=1.8, label="Salt bridge"), Line2D([], [], color="#F29A2E", lw=.8, ls=(0, (2, 2)), label="Non-bonded contact")] +
       [Line2D([], [], marker="o", ls="", mfc=c, mec="#555", label=n) for n, c in [("Positive", "#2E9BE0"), ("Negative", "#E8403C"), ("Neutral", "#2E9E5B"), ("Aliphatic", "#8C8C8C"), ("Aromatic", "#B07CC6"), ("Pro/Gly", "#F29A2E"), ("Cys", "#F2D22E")]])

def ladder(res, chA, chB, ax, min_occ=0.0):
    ok = lambda k: k[0][0] != k[1][0] and {k[0][0], k[1][0]} == {chA, chB}
    hb = {(k[0], k[2]) for k, v in res["hb"].items() if v >= min_occ and {k[0][0], k[2][0]} == {chA, chB}}
    sb = {(k[0], k[2]) for k, v in res["sb"].items() if v >= min_occ and {k[0][0], k[2][0]} == {chA, chB}}
    ct = {k for k, v in res["ct"].items() if v >= min_occ and ok(k)}
    pairs = []
    for a, b in list(hb) + list(sb) + list(ct):
        a, b = (a, b) if a[0] == chA else (b, a); pairs.append((a, b))
    L = sorted({a for a, b in pairs}, key=num); R = sorted({b for a, b in pairs}, key=num)
    if not L: ax.axis("off"); return
    pos = {}
    for side, S, x in (("L", L, 0.3), ("R", R, 0.7)):
        for i, r in enumerate(S): pos[(side, r)] = (x, 1 - (i + .5) / len(S))
    def draw(pset, **kw):
        for a, b in pset:
            a, b = (a, b) if a[0] == chA else (b, a)
            ax.plot([pos[("L", a)][0], pos[("R", b)][0]], [pos[("L", a)][1], pos[("R", b)][1]], zorder=1, **kw)
    draw(ct, color="#F29A2E", lw=.8, ls=(0, (2, 2))); draw(hb, color="#2E86C1", lw=1.6); draw(sb, color="#C0392B", lw=1.8)
    for (side, r), (x, y) in pos.items():
        ax.add_patch(Ellipse((x, y), .13, min(.9 / len(L if side == "L" else R), .04), fc=COL.get(rn(r), "#999"), ec="#555", lw=.6, zorder=3))
        ax.text(x + (-.09 if side == "L" else .09), y, f"{rn(r).title()}{num(r)}", ha="right" if side == "L" else "left", va="center", fontsize=8)
    ax.text(.3, 1.04, f"Chain {chA}", ha="center", color="#C0392B", fontweight="bold"); ax.text(.7, 1.04, f"Chain {chB}", ha="center", color="#1B8EBF", fontweight="bold")
    ax.set_xlim(0, 1); ax.set_ylim(-.02, 1.08); ax.axis("off")
    ax.text(.5, -.04, f"{len(hb)} H-bonds | {len(sb)} salt bridges | {len({p for p in ct})} contact pairs", ha="center", fontsize=8)

def ladder3(res, chA, chB, chC, ax, min_occ=0.0):
    """Combined layout: chain A | chain C (shared middle) | chain B."""
    ok = lambda p, q: {p[0], q[0]} == {chX, chC}
    edges = []   # (side, antibody_res, C_res, type)
    for chX, side in ((chA, "L"), (chB, "R")):
        t = {}
        for k, v in res["ct"].items():
            if v >= min_occ and {k[0][0], k[1][0]} == {chX, chC}: t[frozenset(k)] = "ct"
        for k, v in res["hb"].items():
            if v >= min_occ and {k[0][0], k[2][0]} == {chX, chC}: t[frozenset((k[0], k[2]))] = "hb"
        for k, v in res["sb"].items():
            if v >= min_occ and {k[0][0], k[2][0]} == {chX, chC}: t[frozenset((k[0], k[2]))] = "sb"
        for fs, ty in t.items():
            a, c = sorted(fs, key=lambda r: r[0] == chC); edges.append((side, a, c, ty))
    Ls = sorted({a for s_, a, c, t in edges if s_ == "L"}, key=num); Rs = sorted({a for s_, a, c, t in edges if s_ == "R"}, key=num)
    Cs = sorted({c for s_, a, c, t in edges}, key=num)
    pos = {}
    for key, S, x in (("L", Ls, .12), ("C", Cs, .5), ("R", Rs, .88)):
        for i, r in enumerate(S): pos[(key, r)] = (x, 1 - (i + .5) / len(S))
    sty = {"ct": dict(color="#F29A2E", lw=.8, ls=(0, (2, 2))), "hb": dict(color="#2E86C1", lw=1.8), "sb": dict(color="#C0392B", lw=2)}
    for order in ("ct", "hb", "sb"):
        for s_, a, c, t in edges:
            if t == order: ax.plot([pos[(s_, a)][0], pos[("C", c)][0]], [pos[(s_, a)][1], pos[("C", c)][1]], zorder=1, **sty[t])
    for (key, r), (x, y) in pos.items():
        n = len(Ls if key == "L" else Rs if key == "R" else Cs)
        ax.add_patch(Ellipse((x, y), .1, min(.9 / n, .035), fc=COL.get(rn(r), "#999"), ec="#555", lw=.6, zorder=3))
        ax.text(x, y, f"{rn(r).title()}{num(r)}", ha="center", va="center", fontsize=7.5, zorder=4)
    for x, t, c in ((.12, f"Chain {chA}", "#C0392B"), (.5, f"Chain {chC}", "#1B8EBF"), (.88, f"Chain {chB}", "#C0392B")):
        ax.text(x, 1.04, t, ha="center", color=c, fontweight="bold")
    cnt = lambda s_, ty: len({(a, c) for q, a, c, t in edges if q == s_ and t == ty})
    ax.text(.12, -.035, f"{cnt('L','hb')} H-bonds | {cnt('L','sb')} salt bridges", ha="center", fontsize=8)
    ax.text(.88, -.035, f"{cnt('R','hb')} H-bonds | {cnt('R','sb')} salt bridges", ha="center", fontsize=8)
    ax.set_xlim(0, 1); ax.set_ylim(-.05, 1.08); ax.axis("off")


def run_ladder(pdb, g1, g2, out, min_occ=0.0, hb_mode="auto"):
    atoms, X = read_frames(pdb); res = analyse(atoms, X, g1, g2, hb_mode=hb_mode)
    if len(g1) == 2 and len(g2) == 1:            # combined A | C | B layout
        fig, ax = plt.subplots(figsize=(8, 9), dpi=200); ladder3(res, g1[0], g1[1], g2[0], ax, min_occ)
        fig.legend(handles=LEG, loc="lower center", ncol=5, frameon=False, fontsize=8)
    else:
        pairs = [(x, y) for x in g1 for y in g2]
        fig, axs = plt.subplots(1, len(pairs), figsize=(4.5 * len(pairs), 8), dpi=200, squeeze=False)
        for ax, (x, y) in zip(axs[0], pairs): ladder(res, x, y, ax, min_occ)
        fig.legend(handles=LEG, loc="lower center", ncol=5, frameon=False, fontsize=8)
    plt.tight_layout(rect=(0, .07, 1, 1)); plt.savefig(out + "_ladder.png", facecolor="white", bbox_inches="tight"); plt.close(fig)
    return out + "_ladder.png"
