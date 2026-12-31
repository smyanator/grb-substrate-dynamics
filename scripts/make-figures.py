#!/usr/bin/env python3
"""
Draw Figures 1, 3, 4 and 5 of the granzyme B wild-type manuscript from the verified
source data in this folder. Figure 2 (peptide pose clustering) is unchanged and lives
in ../analysis_500ns/clustering/.

    python3 make-figures.py

Writes fig1.png/.pdf, fig3.png/.pdf, fig4.png/.pdf, fig5.png/.pdf here, at ACS
(JCIM) double-column width, 300 dpi, with fonts embedded as TrueType.

Colour mapping, fixed for the whole paper:
    #D95F02  orange   substrate-bound / contacting the substrate
    #7570B3  purple   free enzyme
    #4D4D4D  grey30   a difference or a combined quantity, which belongs to neither state
Diverging matrices use PuOr, the same two hues, orange positive.
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "analysis_500ns", "runs", "runs")
MM = 1 / 25.4
ACS2 = 178 * MM          # ACS double column
BOUND, FREE, DIFF, REF, STRIP = "#D95F02", "#7570B3", "#4D4D4D", "#8C8C8C", "#D9D9D9"
HOLO = [f"holo_tip3p_r{r}" for r in (1, 2, 3)]
APO  = [f"apo_tip3p_r{r}"  for r in (1, 2, 3)]

plt.rcParams.update({
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 6.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 7,
    "axes.grid": False, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "xtick.minor.size": 1.4, "ytick.minor.size": 1.4,
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    "svg.fonttype": "none", "savefig.dpi": 300, "figure.dpi": 150,
})

def strip_title(ax, text):
    ax.set_title(text, pad=3, bbox=dict(facecolor=STRIP, edgecolor="#4D4D4D",
                                        linewidth=0.5, boxstyle="square,pad=0.30"))

def tag(ax, letter, dx=-0.17, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=8,
            fontweight="bold", va="bottom", ha="left")

def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"{stem}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {stem}.png and {stem}.pdf")

def read_csv(name):
    with open(os.path.join(HERE, name)) as fh:
        return list(csv.DictReader(fh))

def xvg(path, col=1, scale=1.0):
    out = []
    for line in open(path):
        if not line or line[0] in "#@":
            continue
        a = line.split()
        if len(a) > col:
            out.append(float(a[col]) * scale)
    return np.array(out)

def runmean(t, y, w):
    return t[w - 1:], np.convolve(y, np.ones(w) / w, mode="valid")

print("Drawing figures:")

# =====================================================================  FIGURE 1
# Shows: Backbone Ca RMSD null control. A: time course, 0 to 490 ns across, RMSD up,
# Shows: substrate-bound and free enzyme, one panel per replicate, laid out two by two so
# Shows: each replicate panel is readable on screen. B: free minus bound per
# Shows: replicate, +0.42, -0.15, +0.01 A, mean +0.09 A, and zero lies inside every error bar.
# Methods:
# 1. Read backbone Ca RMSD from gmx rms output for all six runs, each Protease_CA least-squares fitted to Protease_BB, and converted nm to Angstrom.
# 2. Drew the full trajectory from 0 ns so the approach to equilibrium is visible. A dotted
#    vertical line marks 50 ns, the start of the matched analysis window used throughout the
#    paper. Everything quantitative, panel B included, still uses 50 to 490 ns only.
# 3. Drew the raw 10 ps data faintly with a 1 ns running mean over it, so the trend is readable at print size. No data were removed.
# 4. For panel B, took each run's window mean and subtracted bound from free.
# 5. Error bars are the standard error of eighteen 25 ns block means within each run, combined in quadrature for the two runs entering each difference.
# 6. The grey point is the mean across the three replicates with its standard error; the dashed line marks no difference.
t = {r: xvg(os.path.join(RUNS, r, "rmsd_ca.xvg"), 0) for r in HOLO + APO}
y = {r: xvg(os.path.join(RUNS, r, "rmsd_ca.xvg"), 1, 10.0) for r in HOLO + APO}
win  = {r: (t[r] >= 50.0) & (t[r] <= 490.0) for r in t}   # analysis window, used for all statistics
disp = {r: t[r] <= 490.0 for r in t}                      # displayed range in panel A only

def block_sem(r, block=25.0):
    tt, yy = t[r][win[r]], y[r][win[r]]
    edges = np.arange(50.0, 490.0 + block, block)
    m = [yy[(tt >= edges[i]) & (tt < edges[i + 1])].mean() for i in range(len(edges) - 1)
         if ((tt >= edges[i]) & (tt < edges[i + 1])).any()]
    m = np.array(m)
    return m.std(ddof=1) / np.sqrt(len(m))

fig = plt.figure(figsize=(ACS2, 104 * MM), constrained_layout=True)
gs = fig.add_gridspec(2, 2)
axA = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0])]
axB = fig.add_subplot(gs[1, 1])
for j, r in enumerate((1, 2, 3)):
    ax = axA[j]
    ax.axvline(50.0, color=REF, lw=0.7, ls=(0, (1, 2)), zorder=1)
    for key, col in ((f"holo_tip3p_r{r}", BOUND), (f"apo_tip3p_r{r}", FREE)):
        tt, yy = t[key][disp[key]], y[key][disp[key]]
        ax.plot(tt, yy, color=col, lw=0.3, alpha=0.20, zorder=2, rasterized=True)
        ts, ys = runmean(tt, yy, 100)
        ax.plot(ts, ys, color=col, lw=0.8, zorder=3, solid_capstyle="round")
    ax.set_xlim(0, 490); ax.set_ylim(0, 2.4)
    ax.set_xticks([0, 100, 200, 300, 400]); ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
    if j == 1: ax.set_yticklabels([])
    strip_title(ax, f"Replicate {r}")
    ax.set_xlabel("Time (ns)")
axA[0].set_ylabel("Backbone C$\\alpha$ RMSD (\u00c5)")
axA[2].set_ylabel("Backbone C$\\alpha$ RMSD (\u00c5)")
tag(axA[0], "A", dx=-0.155)

diffs = np.array([y[APO[k]][win[APO[k]]].mean() - y[HOLO[k]][win[HOLO[k]]].mean()
                  for k in range(3)])
err = np.array([np.hypot(block_sem(HOLO[k]), block_sem(APO[k])) for k in range(3)])
axB.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=1)
axB.errorbar([1, 2, 3], diffs, yerr=err, fmt="o", ms=4, mfc="none", mec=DIFF,
             mew=0.9, ecolor=DIFF, elinewidth=0.9, capsize=0, zorder=3)
axB.errorbar([4], [diffs.mean()], yerr=[diffs.std(ddof=1) / np.sqrt(3)], fmt="s", ms=4.5,
             mfc=DIFF, mec=DIFF, mew=0.9, ecolor=DIFF, elinewidth=0.9, capsize=0, zorder=3)
axB.set_xlim(0.4, 4.6); axB.set_xticks([1, 2, 3, 4])
axB.set_xticklabels(["r1", "r2", "r3", "mean"])
axB.set_ylim(-0.45, 0.75); axB.set_yticks([-0.25, 0, 0.25, 0.5])
axB.set_ylabel("Free \u2212 bound RMSD (\u00c5)")
strip_title(axB, "Window mean")
tag(axB, "B", dx=-0.155)
fig.legend([Line2D([], [], color=BOUND, lw=1.2), Line2D([], [], color=FREE, lw=1.2)],
           ["substrate-bound", "free enzyme"], loc="outside upper center", ncol=2,
           columnspacing=2.0, handlelength=1.8, handletextpad=0.6)
save(fig, "fig1")

# =====================================================================  FIGURE 3
# Shows: Per-residue change in Ca RMSF on binding, free minus bound. A: profile across all
# Shows: 226 residues, mean of three replicates with the replicate range as a band, four
# Shows: regions shaded. B: those four regions residue by residue, one marker per replicate.
# Methods:
# 1. Read per-residue Ca RMSF from gmx rmsf output for all six runs and converted nm to Angstrom.
# 2. Formed delta RMSF as free minus bound for each matched replicate pair, so positive means more ordered when the substrate is present.
# 3. Panel A plots the mean of the three replicate differences; the band spans the lowest to the highest of the three at each residue.
# 4. Shaded columns mark the four regions examined in panel B; the dashed line marks no change.
# 5. Panel B shows each replicate separately, as circle, square and triangle, with the three-replicate mean as a filled grey marker.
# 6. The x axis is position along the chain; six residues carry insertion codes and so share a residue number with their neighbour.
rows = read_csv("fig3-sourcedata.csv")
pos = np.arange(1, 227)
resid = np.array([int(r["resid"]) for r in rows])
icode = [r["insertion_code"] for r in rows]
dreps = np.array([[float(r[f"delta_rmsf_r{k}_A"]) for r in rows] for k in (1, 2, 3)])
dmean = np.array([float(r["delta_rmsf_mean_A"]) for r in rows])
REGIONS = [("96-99", 96, 99), ("170-174", 170, 174), ("177-179", 177, 179), ("215-221", 215, 221)]

fig = plt.figure(figsize=(ACS2, 96 * MM), constrained_layout=True)
gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 0.95])
axA = fig.add_subplot(gs[0, :])
for _, lo, hi in REGIONS:
    m = (resid >= lo) & (resid <= hi)
    axA.axvspan(pos[m][0] - 0.5, pos[m][-1] + 0.5, color="#000000", alpha=0.055, lw=0, zorder=1)
axA.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=2)
axA.fill_between(pos, dreps.min(0), dreps.max(0), color=DIFF, alpha=0.18, lw=0, zorder=3)
axA.plot(pos, dmean, color=DIFF, lw=0.9, zorder=4)
axA.set_xlim(1, 226); axA.set_ylim(-1.3, 2.6)
TICKRES = [25, 50, 75, 100, 125, 175, 200, 225]
ticks = [int(np.where(resid == v)[0][0]) + 1 for v in TICKRES]
axA.set_xticks(ticks); axA.set_xticklabels([str(resid[i - 1]) for i in ticks])
axA.set_xlabel("Residue (chymotrypsinogen numbering)")
axA.set_ylabel("$\\Delta$RMSF, free \u2212 bound (\u00c5)")
strip_title(axA, "All 226 residues")
tag(axA, "A", dx=-0.065, dy=1.05)

MARK = ("o", "s", "^")
for j, (lab, lo, hi) in enumerate(REGIONS):
    ax = fig.add_subplot(gs[1, j])
    m = (resid >= lo) & (resid <= hi)
    xs = np.arange(m.sum())
    ax.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=1)
    for k in range(3):
        ax.plot(xs, dreps[k][m], ls="none", marker=MARK[k], ms=3.2, mfc="none",
                mec=DIFF, mew=0.8, zorder=3)
    ax.plot(xs, dmean[m], ls="none", marker="_", ms=9, mec=DIFF, mew=1.5, zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{resid[i]}{icode[i]}" for i in np.where(m)[0]],
                       rotation=90, fontsize=5.8)
    ax.set_xlim(-0.6, m.sum() - 0.4); ax.set_ylim(-1.3, 2.9)
    ax.set_yticks([-1, 0, 1, 2])
    if j: ax.set_yticklabels([])
    else: ax.set_ylabel("$\\Delta$RMSF (\u00c5)")
    strip_title(ax, lab)
    if j == 0: tag(ax, "B", dx=-0.30, dy=1.05)
fig.legend([Line2D([], [], ls="none", marker=MARK[k], ms=3.2, mfc="none", mec=DIFF, mew=0.8)
            for k in range(3)] + [Line2D([], [], ls="none", marker="_", ms=9, mec=DIFF, mew=1.5)],
           ["replicate 1", "replicate 2", "replicate 3", "mean of three"],
           loc="outside upper center", ncol=4, columnspacing=1.8, handletextpad=0.5)
save(fig, "fig3")

# =====================================================================  FIGURE 4
# Shows: Ordering against substrate contact. A: delta RMSF up, contact frequency across,
# Shows: residues contacting for over half the trajectory in orange, Spearman rho +0.200.
# Shows: B: mean delta RMSF by sequence distance to the nearest contacting residue, +0.366 A
# Shows: at the contact falling to +0.010 A three residues away.
# Methods:
# 1. Took the three-replicate mean delta RMSF per residue, as in Figure 3.
# 2. Took contact frequency as the fraction of frames with any heavy atom within 4.0 A of the peptide, averaged over the three bound replicates.
# 3. Classified residues contacting in more than half of frames as contacting, and coloured them orange in panel A.
# 4. For panel B, assigned every residue its sequence distance to the nearest contacting residue and averaged delta RMSF within each distance.
# 5. Error bars are the standard error across the residues in each bin; the dashed line marks no change.
rows = read_csv("fig4-sourcedata.csv")
dmean = np.array([float(r["delta_rmsf_mean_A"]) for r in rows])
cfreq = np.array([float(r["contact_frequency_4p0A"]) for r in rows])
seqd  = np.array([int(r["sequence_distance_to_contact"]) for r in rows])
is_c = cfreq > 0.50

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(ACS2, 62 * MM), constrained_layout=True)
ax1.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=1)
ax1.scatter(cfreq[~is_c] * 100, dmean[~is_c], s=11, facecolors="none",
            edgecolors="#9A9A9A", linewidths=0.7, zorder=3)
ax1.scatter(cfreq[is_c] * 100, dmean[is_c], s=13, facecolors="none",
            edgecolors=BOUND, linewidths=0.9, zorder=4)
ax1.set_xlim(-4, 104); ax1.set_xticks([0, 25, 50, 75, 100])
ax1.set_ylim(-1.3, 2.9); ax1.set_yticks([-1, 0, 1, 2])
ax1.set_xlabel("Substrate contact frequency (%)")
ax1.set_ylabel("$\\Delta$RMSF, free \u2212 bound (\u00c5)")
strip_title(ax1, "Ordering against contact")
tag(ax1, "A", dx=-0.16)

ds = np.arange(0, 10)
means = np.array([dmean[seqd == d].mean() for d in ds])
sems = np.array([dmean[seqd == d].std(ddof=1) / np.sqrt((seqd == d).sum()) for d in ds])
ax2.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=1)
ax2.errorbar(ds, means, yerr=sems, fmt="o", ms=3.8, mfc="none", mec=DIFF, mew=0.9,
             ecolor=DIFF, elinewidth=0.9, capsize=0, zorder=3)
ax2.set_xlim(-0.5, 9.5); ax2.set_xticks(ds)
ax2.set_ylim(-0.25, 0.58); ax2.set_yticks([-0.2, 0, 0.2, 0.4])
ax2.set_xlabel("Sequence distance to nearest contacting residue")
ax2.set_ylabel("Mean $\\Delta$RMSF (\u00c5)")
strip_title(ax2, "Propagation along the chain")
tag(ax2, "B", dx=-0.16)
fig.legend([Line2D([], [], ls="none", marker="o", ms=3.6, mfc="none", mec=BOUND, mew=0.9),
            Line2D([], [], ls="none", marker="o", ms=3.4, mfc="none", mec="#9A9A9A", mew=0.7)],
           ["contacts substrate (>50% of frames)", "does not contact"],
           loc="outside upper center", ncol=2, columnspacing=2.0, handletextpad=0.5)
save(fig, "fig4")

# =====================================================================  FIGURE 5
# Shows: Ca cross-correlation. A: 226 by 226 bound minus free difference matrix, orange where
# Shows: binding couples a pair and purple where it decouples, with 170-174 and 215-221 marked.
# Shows: B: mean cross-correlation for all six region pairs, free and bound, three replicates
# Shows: each; only 170-174 against 215-221 separates the two conditions with no overlap.
# Methods:
# 1. Read each run's 678 by 678 Ca covariance matrix from gmx covar.
# 2. Reduced it to a 226 by 226 residue matrix by taking the trace of each 3 by 3 block and normalising by the geometric mean of the two diagonal blocks.
# 3. Panel A is the mean of the three bound matrices minus the mean of the three free matrices, on a symmetric scale centred at zero.
# 4. Panel B averages the matrix over each pair of regions, one point per run, with the group mean as a short bar.
# 5. Conditions were compared with an exact permutation test over all twenty three-versus-three splits, as stated in the caption.
ccd = []
with open(os.path.join(HERE, "fig5-ccmatrix-difference.csv")) as fh:
    rd = csv.reader(fh); hdr = next(rd)
    for row in rd:
        ccd.append([float(x) for x in row[1:]])
ccd = np.array(ccd)
labels = hdr[1:]
rnum = np.array([int("".join(ch for ch in s if ch.isdigit())) for s in labels])

TICKRES5 = [v for v in (50, 100, 175, 225) if v in set(rnum.tolist())]  # fewer ticks: the matrix panel is narrow
pairs = [("170-174", "215-221"), ("170-174", "177-179"), ("170-174", "96-99"),
         ("215-221", "177-179"), ("215-221", "96-99"), ("177-179", "96-99")]
vals = {}
for r in read_csv("fig5-sourcedata.csv"):
    vals.setdefault((r["region_pair"], r["state"]), []).append(float(r["mean_cross_correlation"]))

fig = plt.figure(figsize=(ACS2, 76 * MM), constrained_layout=True)
gs = fig.add_gridspec(1, 2, width_ratios=[0.78, 1.0])
axA = fig.add_subplot(gs[0, 0])
lim = float(np.abs(ccd).max())
im = axA.imshow(ccd, cmap="PuOr_r", vmin=-lim, vmax=lim, origin="lower",
                interpolation="nearest", rasterized=True)
ticks = [int(np.where(rnum == v)[0][0]) for v in TICKRES5]
TICKRES5 = TICKRES5
axA.set_xticks(ticks); axA.set_xticklabels([str(rnum[i]) for i in ticks])
axA.set_yticks(ticks); axA.set_yticklabels([str(rnum[i]) for i in ticks])
for lo, hi in ((170, 174), (215, 221)):
    m = np.where((rnum >= lo) & (rnum <= hi))[0]
    for axis in ("x", "y"):
        axA.plot(*(([m[0], m[-1]], [-9, -9]) if axis == "x" else ([-9, -9], [m[0], m[-1]])),
                 color=DIFF, lw=2.6, solid_capstyle="butt", clip_on=False, zorder=5)
axA.set_xlabel("Residue"); axA.set_ylabel("Residue")
strip_title(axA, "Bound \u2212 free cross-correlation")
cb = fig.colorbar(im, ax=axA, fraction=0.046, pad=0.03)
cb.outline.set_linewidth(0.6); cb.ax.tick_params(width=0.6, size=2.5, labelsize=6.5)
cb.set_label("Difference", fontsize=7)
tag(axA, "A", dx=-0.20)

axB = fig.add_subplot(gs[0, 1])
axB.axhline(0, color=REF, lw=0.7, ls=(0, (4, 2)), zorder=1)
for i, (a, b) in enumerate(pairs):
    key = f"{a} vs {b}"
    for off, state, col in ((-0.17, "free", FREE), (0.17, "bound", BOUND)):
        v = np.array(vals[(key, state)])
        axB.plot(np.full(3, i + off) + np.linspace(-0.055, 0.055, 3), v, ls="none",
                 marker="o", ms=3.2, mfc="none", mec=col, mew=0.9, zorder=3)
        axB.plot([i + off - 0.11, i + off + 0.11], [v.mean()] * 2, color=col, lw=1.3,
                 solid_capstyle="butt", zorder=4)
axB.set_xlim(-0.5, 5.5); axB.set_xticks(range(6))
axB.set_xticklabels([f"{a}\nvs {b}" for a, b in pairs], fontsize=6)
axB.set_ylim(-0.75, 0.55); axB.set_yticks([-0.6, -0.3, 0, 0.3])
axB.set_ylabel("Mean C$\\alpha$ cross-correlation")
strip_title(axB, "Region pairs")
tag(axB, "B", dx=-0.13)
fig.legend([Line2D([], [], ls="none", marker="o", ms=3.4, mfc="none", mec=BOUND, mew=0.9),
            Line2D([], [], ls="none", marker="o", ms=3.4, mfc="none", mec=FREE, mew=0.9)],
           ["substrate-bound", "free enzyme"], loc="outside upper center", ncol=2,
           columnspacing=2.0, handletextpad=0.5)
save(fig, "fig5")
print("\nDone.")
