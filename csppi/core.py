"""Core geometry analysis: hydrogen bonds, salt bridges, hydrophobic contacts, contacts and BSA."""
import collections, re
import numpy as np
from scipy.spatial import cKDTree

# ---------------------------------------------------------------- parsing
def read_frames(path):
    atoms, frames, cur = [], [], []
    first = True
    for l in open(path):
        if l.startswith("ENDMDL"):
            frames.append(np.array(cur)); cur = []; first = False
        elif l.startswith(("ATOM", "HETATM")):
            if first:
                n = l[12:16].strip()
                el = "H" if (n[0] == "H" or (n[0].isdigit() and n[1:2] == "H")) else n[0]
                atoms.append(dict(name=n, res=l[17:20].strip(), ch=l[21], num=int(l[22:26]), el=el))
            cur.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if cur: frames.append(np.array(cur))
    return atoms, np.array(frames)

def angle(a, b, c):
    v1, v2 = a - b, c - b
    return np.degrees(np.arccos(np.clip(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))

# ---------------------------------------------------------------- analysis
POS = {("ARG","NH1"),("ARG","NH2"),("ARG","NE"),("LYS","NZ")}
NEG = {("ASP","OD1"),("ASP","OD2"),("GLU","OE1"),("GLU","OE2")}
APOLAR = {"ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO","TYR"}
RAD = {"C":1.7,"N":1.55,"O":1.52,"S":1.8}

def analyse(atoms, X, g1, g2, hb_d=3.5, hb_h=2.5, hb_ang=120, sb_d=4.0, hp_d=4.5, hb_mode="auto"):
    """hb_mode: "geometry" (needs H), "distance" (heavy-atom N/O...N/O 2.5-3.5 A) or "auto" (geometry if H present, else distance)."""
    ch = np.array([a["ch"] for a in atoms])
    lab = lambda i: f"{atoms[i]['ch']}:{atoms[i]['res']}{atoms[i]['num']}"
    heavy = [i for i, a in enumerate(atoms) if a["el"] != "H"]
    Hs = [i for i, a in enumerate(atoms) if a["el"] == "H"]
    X0 = X[0]; hv = np.array(heavy)
    par = {}
    for h in Hs:                                   # parent heavy atom of each H
        d = np.linalg.norm(X0[hv] - X0[h], axis=1); j = d.argmin()
        if d[j] < 1.25: par[h] = heavy[j]
    acc = [i for i in heavy if atoms[i]["el"] in "NO"]
    if hb_mode == "auto": hb_mode = "geometry" if Hs else "distance"
    in1 = lambda i: ch[i] in g1; in2 = lambda i: ch[i] in g2
    cross = lambda a, b: (in1(a) and in2(b)) or (in2(a) and in1(b))
    C = [i for i in heavy if atoms[i]["el"] == "C" and atoms[i]["res"] in APOLAR and atoms[i]["name"] not in ("C","CA")]
    P = [i for i in heavy if (atoms[i]["res"], atoms[i]["name"]) in POS]
    N = [i for i in heavy if (atoms[i]["res"], atoms[i]["name"]) in NEG]
    hb, sb, hp, ct = (collections.Counter() for _ in range(4)); hbd = collections.defaultdict(list)
    nf = len(X)
    for f in range(nf):
        x = X[f]
        if hb_mode == "distance":                      # heavy-atom only: N/O pairs 2.5-3.5 A (candidate H-bonds)
            tN = cKDTree(x[acc])
            for i, j in tN.query_pairs(hb_d):
                a, b = acc[i], acc[j]
                if not cross(a, b) or np.linalg.norm(x[a]-x[b]) < 2.5: continue
                if not in1(a): a, b = b, a
                dd = np.linalg.norm(x[a]-x[b]); key = (lab(a), atoms[a]["name"], lab(b), atoms[b]["name"]); hb[key] += 1; hbd[key].append(dd)
        for h, d in (par.items() if hb_mode == "geometry" else []):
            if atoms[d]["el"] not in "NO": continue
            for a in acc:
                if not cross(d, a): continue
                dd = np.linalg.norm(x[a]-x[d])
                if dd <= hb_d and np.linalg.norm(x[a]-x[h]) <= hb_h and angle(x[d], x[h], x[a]) >= hb_ang:
                    key = (lab(d), atoms[d]["name"], lab(a), atoms[a]["name"]); hb[key] += 1; hbd[key].append(dd)
        for p in P:
            for n in N:
                if cross(p, n) and np.linalg.norm(x[p]-x[n]) <= sb_d: sb[(lab(p), atoms[p]["name"], lab(n), atoms[n]["name"])] += 1
        t = cKDTree(x[C]); seen = set()
        for i, j in t.query_pairs(hp_d):
            a, b = C[i], C[j]
            if cross(a, b):
                k = tuple(sorted((lab(a), lab(b)), key=lambda s: s[0] in g2)); seen.add(k)
        for k in seen: hp[k] += 1
        tt = cKDTree(x[heavy]); seen = set()
        for i, j in tt.query_pairs(4.5):
            a, b = heavy[i], heavy[j]
            if cross(a, b): seen.add(tuple(sorted((lab(a), lab(b)), key=lambda s: s[0] in g2)))
        for k in seen: ct[k] += 1
    # buried surface area (Shrake-Rupley) on first frame
    def sasa(idx, x):
        pts = np.random.RandomState(0).normal(size=(200,3)); pts /= np.linalg.norm(pts, axis=1)[:,None]
        Pp = x[idx]; R = np.array([RAD.get(atoms[i]["el"],1.7)+1.4 for i in idx]); t = cKDTree(Pp); s = 0
        for n in range(len(idx)):
            q = Pp[n] + R[n]*pts; ex = np.zeros(200, bool)
            for m in t.query_ball_point(Pp[n], R[n]+R.max()):
                if m != n: ex |= np.linalg.norm(q-Pp[m], axis=1) < R[m]
            s += 4*np.pi*R[n]**2*(1-ex.mean())
        return s
    H = lambda S: [i for i in heavy if ch[i] in S]
    bsa = sasa(H(g1), X0) + sasa(H(g2), X0) - sasa(H(g1+g2), X0)
    occ = lambda c: {k: v/nf for k, v in c.items()}
    return dict(hb_mode=hb_mode, hb=occ(hb), hbd={k: float(np.mean(v)) for k, v in hbd.items()}, sb=occ(sb), hp=occ(hp), ct=occ(ct), bsa=bsa, nf=nf)

# ---------------------------------------------------------------- outputs
def write_csv(res, out):
    with open(out+"_hbonds.csv","w") as f:
        f.write("res1,atom1,res2,atom2,mean_dist_A,occupancy\n")
        for k,v in sorted(res["hb"].items(), key=lambda kv:-kv[1]): f.write(",".join(k)+f",{res['hbd'][k]:.2f},{v:.3f}\n")
    with open(out+"_hydrophobic.csv","w") as f:
        f.write("res1,res2,occupancy\n")
        for k,v in sorted(res["hp"].items(), key=lambda kv:-kv[1]): f.write(f"{k[0]},{k[1]},{v:.3f}\n")
    with open(out+"_contacts.csv","w") as f:
        f.write("res1,res2,occupancy\n")
        for k,v in sorted(res["ct"].items(), key=lambda kv:-kv[1]): f.write(f"{k[0]},{k[1]},{v:.3f}\n")
    with open(out+"_summary.txt","w") as f:
        f.write(f"H-bond mode: {res['hb_mode']}\nframes: {res['nf']}\nBSA (A2, frame 1): {res['bsa']:.0f}\nH-bonds: {len(res['hb'])}\n"
                f"salt bridges: {len(res['sb'])}\nhydrophobic residue pairs: {len(res['hp'])}\n")

