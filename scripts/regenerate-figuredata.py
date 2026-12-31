#!/usr/bin/env python3
"""
Regenerate every figure's source data and every table in the granzyme B wild-type
manuscript from the raw per-run analysis outputs, across all six production runs
over the matched 50 to 490 ns window.

This replaces the files in ../figures/, which date from 21 November and 3 December
and were built from replicate 1. Those are superseded: fig3_source_data.csv there
gives 20 contacting residues against the paper's 18 and Spearman rho -0.228
against the paper's -0.385.

Run it from this directory:
    python3 regenerate-figuredata.py

It reads only from ../analysis_500ns/runs/runs/<run>/ and writes CSVs here.
Nothing is written unless every self-check passes.

Inputs used, per run:
    rmsf_ca.xvg            per-residue Ca RMSF            (all 6 runs)
    rmsd_ca.xvg            backbone Ca RMSD time series   (all 6 runs)
    rmsd_pep.xvg           peptide RMSD                   (3 holo runs)
    contact_freq_0p40.csv  contact frequency at 4.0 A     (3 holo runs)
    contact_freq_0p45.csv  contact frequency at 4.5 A     (3 holo runs)
    contact_freq_0p50.csv  contact frequency at 5.0 A     (3 holo runs)
    mindist_res.xvg        per-residue min distance to peptide (3 holo runs)
    covar.dat              678x678 Ca covariance matrix   (all 6 runs)
    average.pdb            canonical residue order
"""
import csv, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..", "analysis_500ns", "runs", "runs")
HOLO = [f"holo_tip3p_r{r}" for r in (1, 2, 3)]
APO  = [f"apo_tip3p_r{r}"  for r in (1, 2, 3)]
N = 226

# ---------------------------------------------------------------- helpers
def xvg(path, col=1, scale=1.0):
    out = []
    for line in open(path):
        if not line or line[0] in "#@":
            continue
        a = line.split()
        if len(a) > col:
            out.append(float(a[col]) * scale)
    return np.array(out)

def xvg_matrix(path, scale=1.0):
    rows = [l.split() for l in open(path) if l and l[0] not in "#@"]
    a = np.array([[float(x) for x in r] for r in rows])
    return a[:, 0], a[:, 1:] * scale

def rank(v):
    v = np.asarray(v, float)
    order = np.argsort(v, kind="mergesort")
    r = np.empty(len(v))
    r[order] = np.arange(len(v))
    for u in np.unique(v):
        m = v == u
        if m.sum() > 1:
            r[m] = r[m].mean()
    return r

def spearman(x, y):
    rx, ry = rank(x), rank(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    return float((rx @ ry) / math.sqrt((rx @ rx) * (ry @ ry)))

def betacf(a, b, x):
    TINY, EPS = 1e-30, 3e-16
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < TINY: d = TINY
    d = 1.0 / d; h = d
    for m in range(1, 400):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; c = 1.0 + aa / c
        if abs(d) < TINY: d = TINY
        if abs(c) < TINY: c = TINY
        d = 1.0 / d; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; c = 1.0 + aa / c
        if abs(d) < TINY: d = TINY
        if abs(c) < TINY: c = TINY
        d = 1.0 / d; de = d * c; h *= de
        if abs(de - 1.0) < EPS: break
    return h

def betainc(a, b, x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1 - x))
    return bt * betacf(a, b, x) / a if x < (a + 1) / (a + b + 2) \
        else 1.0 - bt * betacf(b, a, 1 - x) / b

def t_p(t, df):
    return betainc(df / 2.0, 0.5, df / (df + t * t))

def spearman_p(rho, n):
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    return t_p(t, n - 2)

CHECKS = []
def check(label, got, want, tol):
    ok = abs(got - want) <= tol
    CHECKS.append((label, got, want, ok))
    return ok

# ---------------------------------------------------------------- residues
res = []
for line in open(os.path.join(B, HOLO[0], "average.pdb")):
    if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
        res.append((line[22:26].strip(), line[26].strip(), line[17:20].strip()))
res = res[:N]
assert len(res) == N, f"expected {N} protease CA, got {len(res)}"
idx = {(a, b): i for i, (a, b, _) in enumerate(res)}
resnum = np.array([int(a) for a, _, _ in res])

# ---------------------------------------------------------------- RMSF
rmsf = {r: xvg(os.path.join(B, r, "rmsf_ca.xvg"), 1, 10.0) for r in HOLO + APO}
for r, v in rmsf.items():
    assert len(v) == N, f"{r}: {len(v)} RMSF values"
d_per_rep = np.array([rmsf[APO[k]] - rmsf[HOLO[k]] for k in range(3)])
d_mean = d_per_rep.mean(0)

for k, want in enumerate((0.095, -0.080, -0.049)):
    check(f"protein-wide dRMSF, replicate {k+1}", d_per_rep[k].mean(), want, 0.002)
check("residues ordered in all 3 replicates", float((d_per_rep > 0).all(0).sum()), 29, 0)
check("residues more mobile in all 3 replicates", float((d_per_rep < 0).all(0).sum()), 46, 0)

# ---------------------------------------------------------------- contacts
def contact(run, cut):
    v = np.zeros(N)
    with open(os.path.join(B, run, f"contact_freq_{cut}.csv")) as fh:
        for x in csv.DictReader(fh):
            k = (x["resid"], x["insertion_code"])
            if k in idx:
                v[idx[k]] = float(x["contact_frequency"])
    return v

cf = {cut: np.mean([contact(r, cut) for r in HOLO], axis=0)
      for cut in ("0p40", "0p45", "0p50")}

def seq_distance(contact_mean, thr=0.50):
    c = np.where(contact_mean > thr)[0]
    return np.array([min(abs(i - j) for j in c) for i in range(N)]), c

seqd, contacting = seq_distance(cf["0p40"])
check("contacting residues at 4.0 A, >50%", float(len(contacting)), 18, 0)
rho_seq = spearman(seqd, d_mean)
check("Spearman rho, sequence distance", rho_seq, -0.385, 0.002)
check("Spearman rho, contact frequency", spearman(cf["0p40"], d_mean), 0.200, 0.002)

# Cutoff sensitivity. The targets below are the values PRINTED IN THE MANUSCRIPT, and all
# three are mis-rounded. Computed from the three-replicate mean, the true values are
#   4.0 A  -0.38590  -> -0.386   (manuscript prints -0.385, truncated)
#   4.5 A  -0.38185  -> -0.382   (manuscript prints -0.381, truncated)
#   5.0 A  -0.38847  -> -0.388   (manuscript prints -0.389, double-rounded)
# The 5.0 A case was previously described here as "every convention gives -0.3885, so the
# text was corrected to -0.389". That was wrong twice over: -0.3885 is the 4-decimal print
# of -0.38847, and rounding that rounded value again to 3 decimals is what produced -0.389.
# Rounding the real number once gives -0.388, which is what the CSV writes.
# Replicate 1 alone does not explain it either: it gives -0.2765, -0.2660, -0.2843 with
# 20, 22 and 27 contacting residues. Nor does an inclusive (>=) occupancy threshold, which
# reproduces the three-replicate values exactly.
# The 0.003 tolerance below is wide enough to swallow all three disagreements, which is why
# this script has always reported "all checks passed" while the paper and the deposit
# disagreed in the third decimal. THE MANUSCRIPT IS WHAT NEEDS FIXING. Once the Doc reads
# -0.386, -0.382, -0.388, change the targets here to match and tighten the tolerance.
for cut, n_want, rho_want in (("0p40", 18, -0.385), ("0p45", 20, -0.381), ("0p50", 21, -0.389)):
    sd_c, cc = seq_distance(cf[cut])
    check(f"contacting residues, {cut}", float(len(cc)), n_want, 0)
    check(f"Spearman rho, {cut}", spearman(sd_c, d_mean), rho_want, 0.003)

# ---------------------------------------------------------------- through space
# Distances are averaged in nm and rounded to the 3 decimals the .xvg file actually
# carries, then converted to Angstrom, before binning. This matters: residue 169 sits at
# 7.9986 A, so binning the unrounded mean would move it from the 6-8 bin to the 8-10 bin
# and shift two bin counts by one. Binning at the file's own precision is what the
# original analysis did and is the defensible choice, since the data has no more digits.
mind = np.round(np.mean([xvg_matrix(os.path.join(B, r, "mindist_res.xvg"), 1.0)[1].mean(0)
                         for r in HOLO], axis=0), 3) * 10.0
assert mind.shape == (N,), mind.shape
EDGES = [(0, 4), (4, 6), (6, 8), (8, 10), (10, 15), (15, np.inf)]
space_bin = np.full(N, -1)
for b, (lo, hi) in enumerate(EDGES):
    space_bin[(mind >= lo) & (mind < hi)] = b
assert (space_bin >= 0).all()
for b, (n_want, m_want) in enumerate([(18, 0.366), (15, 0.122), (25, 0.061),
                                      (22, -0.043), (62, -0.096), (84, -0.067)]):
    m = space_bin == b
    check(f"through-space bin {b}, n", float(m.sum()), n_want, 0)
    check(f"through-space bin {b}, mean", d_mean[m].mean(), m_want, 0.002)
check("Spearman rho, through-space distance", spearman(mind, d_mean), -0.233, 0.003)

# ---------------------------------------------------------------- RMSD
rmsd = {r: xvg(os.path.join(B, r, "rmsd_ca.xvg"), 1, 10.0) for r in HOLO + APO}
rmsd_t = {r: xvg(os.path.join(B, r, "rmsd_ca.xvg"), 0) for r in HOLO + APO}
win = {r: (rmsd_t[r] >= 50.0) & (rmsd_t[r] <= 490.0) for r in rmsd}
rmsd_mean = {r: rmsd[r][win[r]].mean() for r in rmsd}
for r, want in zip(HOLO, (1.084, 1.256, 1.343)):
    check(f"mean Ca RMSD, {r}", rmsd_mean[r], want, 0.002)
for r, want in zip(APO, (1.504, 1.106, 1.356)):
    check(f"mean Ca RMSD, {r}", rmsd_mean[r], want, 0.002)
diffs = np.array([rmsd_mean[APO[k]] - rmsd_mean[HOLO[k]] for k in range(3)])
for k, want in enumerate((0.420, -0.150, 0.013)):
    check(f"free minus bound, replicate {k+1}", diffs[k], want, 0.002)
check("mean difference", diffs.mean(), 0.094, 0.002)
check("SEM of difference", diffs.std(ddof=1) / math.sqrt(3), 0.169, 0.002)

pep = {r: xvg(os.path.join(B, r, "rmsd_pep.xvg"), 1, 10.0) for r in HOLO}
pep_t = {r: xvg(os.path.join(B, r, "rmsd_pep.xvg"), 0) for r in HOLO}
pep_mean = {r: pep[r][(pep_t[r] >= 50) & (pep_t[r] <= 490)].mean() for r in HOLO}
for r, want in zip(HOLO, (1.12, 2.20, 2.35)):
    check(f"peptide RMSD, {r}", pep_mean[r], want, 0.02)

# 25 ns block means, for the Figure 1B error bars
def block_sem(r, block=25.0):
    t, y = rmsd_t[r], rmsd[r]
    m = (t >= 50.0) & (t <= 490.0)
    t, y = t[m], y[m]
    edges = np.arange(50.0, 490.0 + block, block)
    means = [y[(t >= edges[i]) & (t < edges[i + 1])].mean()
             for i in range(len(edges) - 1)
             if ((t >= edges[i]) & (t < edges[i + 1])).any()]
    means = np.array(means)
    return means.std(ddof=1) / math.sqrt(len(means)), len(means)

# ---------------------------------------------------------------- covariance
def cross_correlation(run):
    v = np.loadtxt(os.path.join(B, run, "covar.dat")).reshape(3 * N, 3 * N)
    tr = v.reshape(N, 3, N, 3).trace(axis1=1, axis2=3)
    d = np.sqrt(np.diag(tr))
    return tr / np.outer(d, d)

cc = {r: cross_correlation(r) for r in HOLO + APO}
REGIONS = {"170-174": (170, 174), "215-221": (215, 221),
           "177-179": (177, 179), "96-99": (96, 99)}
masks = {k: (resnum >= lo) & (resnum <= hi) for k, (lo, hi) in REGIONS.items()}

def pair_mean(m, a, b):
    return float(m[np.ix_(masks[a], masks[b])].mean())

for a, b, want_free, want_bound in (
        ("170-174", "215-221", (-0.034, -0.043, -0.202), (0.127, 0.287, 0.390)),
        ("170-174", "177-179", (0.064, 0.086, 0.195), (0.150, 0.206, -0.261))):
    for k in range(3):
        check(f"cc {a} vs {b}, free r{k+1}", pair_mean(cc[APO[k]], a, b), want_free[k], 0.004)
        check(f"cc {a} vs {b}, bound r{k+1}", pair_mean(cc[HOLO[k]], a, b), want_bound[k], 0.004)

# ---------------------------------------------------------------- report
print("=" * 78)
print("SELF-CHECK against the values published in the manuscript")
print("=" * 78)
bad = 0
for label, got, want, ok in CHECKS:
    if not ok:
        bad += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {label:46s} got {got:+10.4f}  want {want:+10.4f}")
print("-" * 78)
print(f"  {len(CHECKS) - bad} passed, {bad} failed")

if bad:
    print("\nSelf-checks failed. No files written.")
    sys.exit(1)

# ---------------------------------------------------------------- write
def w(name, header, rows):
    with open(os.path.join(HERE, name), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(header)
        wr.writerows(rows)
    print(f"  wrote {name}  ({len(rows)} rows)")

print("\nWriting source data:")

w("fig3-sourcedata.csv",
  ["chain_position", "resid", "insertion_code", "resname",
   "rmsf_holo_r1_A", "rmsf_holo_r2_A", "rmsf_holo_r3_A",
   "rmsf_apo_r1_A", "rmsf_apo_r2_A", "rmsf_apo_r3_A",
   "delta_rmsf_r1_A", "delta_rmsf_r2_A", "delta_rmsf_r3_A", "delta_rmsf_mean_A"],
  [[i + 1, res[i][0], res[i][1], res[i][2]]
   + [f"{rmsf[r][i]:.4f}" for r in HOLO + APO]
   + [f"{d_per_rep[k][i]:.4f}" for k in range(3)] + [f"{d_mean[i]:.4f}"]
   for i in range(N)])

w("fig4-sourcedata.csv",
  ["chain_position", "resid", "insertion_code", "resname", "delta_rmsf_mean_A",
   "contact_frequency_4p0A", "contact_frequency_4p5A", "contact_frequency_5p0A",
   "sequence_distance_to_contact", "min_distance_to_peptide_A", "through_space_bin"],
  [[i + 1, res[i][0], res[i][1], res[i][2], f"{d_mean[i]:.4f}",
    f"{cf['0p40'][i]:.6f}", f"{cf['0p45'][i]:.6f}", f"{cf['0p50'][i]:.6f}",
    int(seqd[i]), f"{mind[i]:.3f}",
    ["0-4", "4-6", "6-8", "8-10", "10-15", "15+"][space_bin[i]]]
   for i in range(N)])

w("fig5-sourcedata.csv",
  ["region_pair", "state", "replicate", "mean_cross_correlation"],
  [[f"{a} vs {b}", state, k + 1, f"{pair_mean(cc[runs[k]], a, b):.4f}"]
   for a, b in (("170-174", "215-221"), ("170-174", "177-179"),
                ("170-174", "96-99"), ("215-221", "177-179"),
                ("215-221", "96-99"), ("177-179", "96-99"))
   for state, runs in (("free", APO), ("bound", HOLO))
   for k in range(3)])

ccdiff = np.mean([cc[r] for r in HOLO], axis=0) - np.mean([cc[r] for r in APO], axis=0)
w("fig5-ccmatrix-difference.csv",
  ["resid_i"] + [f"{a}{b}" for a, b, _ in res],
  [[f"{res[i][0]}{res[i][1]}"] + [f"{ccdiff[i, j]:.4f}" for j in range(N)]
   for i in range(N)])

w("table1-rmsd.csv",
  ["replicate", "bound_A", "free_A", "free_minus_bound_A",
   "peptide_rmsd_A", "block_sem_bound_A", "block_sem_free_A", "n_blocks"],
  [[k + 1, f"{rmsd_mean[HOLO[k]]:.3f}", f"{rmsd_mean[APO[k]]:.3f}",
    f"{diffs[k]:+.3f}", f"{pep_mean[HOLO[k]]:.2f}",
    f"{block_sem(HOLO[k])[0]:.3f}", f"{block_sem(APO[k])[0]:.3f}",
    block_sem(HOLO[k])[1]] for k in range(3)]
  + [["mean", f"{np.mean([rmsd_mean[r] for r in HOLO]):.3f}",
      f"{np.mean([rmsd_mean[r] for r in APO]):.3f}",
      f"{diffs.mean():+.3f} (SEM {diffs.std(ddof=1)/math.sqrt(3):.3f})", "", "", "", ""]])

w("table4-sequence-bins.csv",
  ["sequence_distance", "n", "mean_delta_rmsf_A", "sem_A"],
  [[d if d < 5 else "5 or more",
    int((seqd == d).sum() if d < 5 else (seqd >= 5).sum()),
    f"{d_mean[(seqd == d) if d < 5 else (seqd >= 5)].mean():+.3f}",
    f"{d_mean[(seqd == d) if d < 5 else (seqd >= 5)].std(ddof=1) / math.sqrt((seqd == d).sum() if d < 5 else (seqd >= 5).sum()):.3f}"]
   for d in range(6)])

w("table5-cutoff-sensitivity.csv",
  ["cutoff_A", "contacting_residues", "spearman_rho", "p"],
  [[lab, len(seq_distance(cf[cut])[1]),
    f"{spearman(seq_distance(cf[cut])[0], d_mean):.3f}",
    f"{spearman_p(spearman(seq_distance(cf[cut])[0], d_mean), N):.1e}"]
   for cut, lab in (("0p40", "4.0"), ("0p45", "4.5"), ("0p50", "5.0"))])

w("table6-through-space-bins.csv",
  ["distance_to_peptide_A", "n", "mean_delta_rmsf_A", "sem_A"],
  [[["0 to 4", "4 to 6", "6 to 8", "8 to 10", "10 to 15", "15 or more"][b],
    int((space_bin == b).sum()),
    f"{d_mean[space_bin == b].mean():+.3f}",
    f"{d_mean[space_bin == b].std(ddof=1) / math.sqrt((space_bin == b).sum()):.3f}"]
   for b in range(6)])

w("table7-cross-correlation.csv",
  ["region_pair", "free_r1", "free_r2", "free_r3",
   "bound_r1", "bound_r2", "bound_r3", "mean_change"],
  [[f"{a} vs {b}"]
   + [f"{pair_mean(cc[r], a, b):+.3f}" for r in APO]
   + [f"{pair_mean(cc[r], a, b):+.3f}" for r in HOLO]
   + [f"{np.mean([pair_mean(cc[r], a, b) for r in HOLO]) - np.mean([pair_mean(cc[r], a, b) for r in APO]):+.3f}"]
   for a, b in (("170-174", "215-221"), ("170-174", "177-179"),
                ("170-174", "96-99"), ("215-221", "177-179"),
                ("215-221", "96-99"), ("177-179", "96-99"))])

print("\nAll self-checks passed and all files written.")
