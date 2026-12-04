"""Residue-network 2D diagram (matplotlib)."""
import collections, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D


def plot2d(res, g1, g2, out, min_occ=0.0, title_left=None, title_right=None):
    hb = [(k[0],k[2],res["hbd"][k],v) for k,v in res["hb"].items() if v >= min_occ]
    hp = [(k[0],k[1]) for k,v in res["hp"].items() if v >= min_occ]
    nodes = {n for a,b,_,_ in hb for n in (a,b)} | {n for p in hp for n in p}
    num = lambda r: int(re.search(r"-?\d+", r.split(":")[1]).group())
    mid = [n for n in nodes if n[0] in g2]; left = [n for n in nodes if n[0] == g1[0]]
    right = [n for n in nodes if n[0] in g1[1:]] if len(g1) > 1 else []
    used = {frozenset((a,b)) for a,b,_,_ in hb} | {frozenset(p) for p in hp}
    extra = [k for k,v in res["ct"].items() if k[0] in nodes and k[1] in nodes and v >= min_occ and frozenset(k) not in used]
    pos = {}
    def place(L, x):
        for i, r in enumerate(L): pos[r] = (x, 1-(i+.5)/len(L) if len(L) > 1 else .5)
    mid.sort(key=num); place(mid, .5)
    links = [(a,b) for a,b,_,_ in hb] + hp + extra
    def bary(r):
        ys = [pos[o][1] for a,b in links for o in ((b,) if a==r else (a,) if b==r else ()) if o in pos]
        return -sum(ys)/len(ys) if ys else 0
    place(sorted(left, key=bary), .08); place(sorted(right, key=bary), .92)
    fig, ax = plt.subplots(figsize=(10, 9), dpi=200); ax.set_xlim(0,1); ax.set_ylim(-.04,1.08); ax.axis("off")
    for a,b in extra: ax.plot(*zip(pos[a],pos[b]), color="#bbb", lw=.8, zorder=1)
    for a,b in hp: ax.plot(*zip(pos[a],pos[b]), color="#d9534f", lw=1.6, ls=(0,(1,1.5)), zorder=2)
    g = collections.OrderedDict()
    for a,b,d,o in hb: g.setdefault((a,b),[]).append((d,o))
    for (a,b),L in g.items():
        (x1,y1),(x2,y2) = pos[a],pos[b]; ax.plot([x1,x2],[y1,y2], color="#1e8e3e", lw=2, ls="--", zorder=3)
        txt = "/".join(f"{d:.2f}" + (f" ({o*100:.0f}%)" if res["nf"] > 1 else "") for d,o in L)
        ax.text((x1+x2)/2,(y1+y2)/2, txt, fontsize=8, color="#1e8e3e", ha="center", va="center", bbox=dict(fc="white", ec="none", pad=.8), zorder=4)
    col = {"L":"#cfe3f6","R":"#fde6c8","M":"#d9f0d9"}; edge = {"L":"#2b6cb0","R":"#c77700","M":"#2f855a"}
    for r,(x,y) in pos.items():
        k = "M" if r[0] in g2 else ("L" if r[0] == g1[0] else "R"); rn = re.search(r"[A-Z]{3}", r).group()
        ax.add_patch(FancyBboxPatch((x-.065,y-.017), .13, .034, boxstyle="round,pad=0.004,rounding_size=0.012", fc=col[k], ec=edge[k], lw=1.4, zorder=5))
        ax.text(x, y, f"{rn.title()}{num(r)}", ha="center", va="center", fontsize=9.5, fontweight="bold", zorder=6)
    for x,t,k in [(.08, title_left or f"Chain {g1[0]}", "L"), (.5, f"Chain {''.join(g2)}", "M"), (.92, title_right or (f"Chain {g1[1]}" if len(g1)>1 else ""), "R")]:
        ax.text(x, 1.06, t, ha="center", fontsize=11, fontweight="bold", color=edge[k])
    ax.legend(handles=[Line2D([],[],color="#1e8e3e",ls="--",lw=2,label="Hydrogen bond (Å)"), Line2D([],[],color="#d9534f",ls=(0,(1,1.5)),lw=1.6,label="Hydrophobic (C–C ≤ 4.5 Å)"), Line2D([],[],color="#bbb",lw=1,label="Other contact (≤ 4.5 Å)")], loc="lower center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(.5,-.05))
    plt.savefig(out+"_2D.png", bbox_inches="tight", facecolor="white"); plt.close()

