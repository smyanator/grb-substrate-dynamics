import csv, math, os
import numpy as np
import os
HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "source-data")
B = os.path.join(HERE, "..", "analysis_500ns", "runs", "runs")
HOLO = [f"holo_tip3p_r{r}" for r in (1, 2, 3)]
APO  = [f"apo_tip3p_r{r}"  for r in (1, 2, 3)]
N = 226

def xvg(path, col=1, scale=1.0):
    out = []
    for line in open(path):
        if not line or line[0] in "#@": continue
        a = line.split()
        if len(a) > col: out.append(float(a[col]) * scale)
    return np.array(out)

def rank(v):
    v = np.asarray(v, float)
    order = np.argsort(v, kind="mergesort")
    r = np.empty(len(v)); r[order] = np.arange(len(v))
    for u in np.unique(v):
        m = v == u
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def spearman(x, y):
    rx, ry = rank(x), rank(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    return float((rx @ ry) / math.sqrt((rx @ rx) * (ry @ ry)))

res = []
for line in open(os.path.join(B, HOLO[0], "average.pdb")):
    if line.startswith(("ATOM","HETATM")) and line[12:16].strip() == "CA":
        res.append((line[22:26].strip(), line[26].strip(), line[17:20].strip()))
res = res[:N]
idx = {(a, b): i for i, (a, b, _) in enumerate(res)}

rmsf = {r: xvg(os.path.join(B, r, "rmsf_ca.xvg"), 1, 10.0) for r in HOLO + APO}
d_per_rep = np.array([rmsf[APO[k]] - rmsf[HOLO[k]] for k in range(3)])
d_mean = d_per_rep.mean(0)

def contact(run, cut):
    v = np.zeros(N)
    with open(os.path.join(B, run, f"contact_freq_{cut}.csv")) as fh:
        for x in csv.DictReader(fh):
            k = (x["resid"], x["insertion_code"])
            if k in idx: v[idx[k]] = float(x["contact_frequency"])
    return v

cf40 = np.mean([contact(r, "0p40") for r in HOLO], axis=0)

def seq_distance(cm, thr, strict=True):
    c = np.where(cm > thr if strict else cm >= thr)[0]
    return np.array([min(abs(i - j) for j in c) for i in range(N)]), c

print("thr   n(>thr)  rho(>)      n(>=thr)  rho(>=)")
for thr in (0.90, 0.75, 0.50, 0.25, 0.10):
    sd_s, c_s = seq_distance(cf40, thr, True)
    sd_i, c_i = seq_distance(cf40, thr, False)
    print(f"{thr:4.2f}  {len(c_s):5d}  {spearman(sd_s, d_mean): .5f}   {len(c_i):7d}  {spearman(sd_i, d_mean): .5f}")

# per-replicate, strict
print("\nper replicate (strict >), 4.0 A")
for k in range(3):
    cfk = contact(HOLO[k], "0p40")
    dk = d_per_rep[k]
    row = []
    for thr in (0.50, 0.25, 0.10):
        sd, c = seq_distance(cfk, thr, True)
        row.append(f"thr {thr:.2f}: n={len(c):3d} rho={spearman(sd, dk): .4f}")
    print(f"  r{k+1}  " + "   ".join(row))

# three-replicate mean contacts vs replicate-1 dRMSF etc. not needed

print("\nhigh precision, three-replicate mean, 4.0 A")
for thr in (0.50, 0.75, 0.90, 0.25, 0.10):
    sd, c = seq_distance(cf40, thr, True)
    print(f"  thr {thr:.2f}  n={len(c):3d}  rho={spearman(sd, d_mean):.8f}")
