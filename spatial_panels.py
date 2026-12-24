#!/usr/bin/env python3
"""
spatial_panels.py -- the spatial panels of Figure 4 / Extended Figure 4, rebuilt from the raw
Zenodo CSVs, to check the versions Das generated from the images.

Panels produced
  Margin_distance   mean distance from the tumour margin, per cell type, days 7/14/21, M vs F
  Clark_Evans       Clark-Evans R per cell type (dashed line = CSR, R=1), same layout
  Ripley_Lself      L-self(r) - r at r = 200 um, per cell type, same layout
  Ripley_cross      L_AB(r) - r against distance for the three cross pairs, with the
                    label-shuffling envelope and the per-day significance triangles

Significance
  BLACK stars        male vs female at that day        (Mann-Whitney, two-sided)
  COLOURED stars     change between days within a sex  (Mann-Whitney, two-sided)
  * p<0.05   ** p<0.01   (5 vs 5 cannot reach p<0.001, so *** is never used)
  TRIANGLES under the cross-pair curves: that day's L differs from the label-shuffled null
  in >=3 of the 5 mice (up-triangle L>0 clustered, down-triangle L<0 avoided).

Null model
  CSR (complete spatial randomness): the same number of points placed uniformly at random
  inside the tissue mask. This is the null Das used, so the panels are directly comparable.

Usage, from ~/CD16_NK92_project/SPPARKS_Sex_Bias:
    nohup python3 ../spatial_panels.py zihai_data/Processed_Zihai_Data spatial_panels_out > sp.log 2>&1 &
    tail -f sp.log
Environment knobs:  NSHUF (default 99)   MAXA (default 2500 cells sampled per type)
"""
import sys, os, glob, csv
import numpy as np
from scipy import ndimage, stats
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "zihai_data/Processed_Zihai_Data"
OUT = sys.argv[2] if len(sys.argv) > 2 else "spatial_panels_out"
os.makedirs(OUT, exist_ok=True)
NSHUF = int(os.environ.get("NSHUF", 99))
MAXA = int(os.environ.get("MAXA", 2500))

BLUE, PINK = "#1f4db8", "#b81f5b"
DAYS = [7, 14, 21]
PX = 10.0                                   # grid for the tissue mask, um
RGRID = np.arange(50., 601., 50.)           # radii for Ripley, um
R_SELF = 200.                               # the radius Das plots for L-self
MIN_N = 20                                  # a type needs this many cells on a slide

TYPES = ["Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust", "CD4"]
NICE = {"Tex_prog": "Tex_prog", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhaust CD8+",
        "AR_Mature": "AR+ Mature CD8+", "AR_Exhaust": "AR+ Exhausted CD8+", "CD4": "CD4+"}
PAIRS = [("Tex_prog", "Mature_CD8"), ("Tex_prog", "Exhaust_CD8"), ("Mature_CD8", "Exhaust_CD8")]
rng = np.random.default_rng(11)


# --------------------------------------------------------------------------- read
def read_slide(path):
    with open(path, newline="") as fh:
        r = csv.reader(fh); h = next(r); ix = {c: i for i, c in enumerate(h)}
        X, Y, T, CD3, CD8, TIM, TCF, AR = ([] for _ in range(8))
        for row in r:
            X.append(float(row[ix["X Position"]])); Y.append(float(row[ix["Y Position"]]))
            T.append(row[ix["Tissue Category"]])
            CD3.append(row[ix["CD3"]] == "CD3+"); CD8.append(row[ix["CD8"]] == "CD8+")
            TIM.append(row[ix["Tim3"]] == "Tim3+"); TCF.append(row[ix["TCF1"]] == "TCF1+")
            AR.append(row[ix["AR"]] == "AR+")
    a = np.array
    return np.column_stack([X, Y]), a(T), a(CD3), a(CD8), a(TIM), a(TCF), a(AR)


def classify(T, cd3, cd8, tim, tcf, ar):
    """integer label per cell; -1 = not one of our types (cancer/stroma/glass)"""
    lab = np.full(len(T), -1)
    c8, c4 = cd3 & cd8, cd3 & ~cd8
    m = c8 & ~ar
    lab[m & tcf & ~tim] = 0
    lab[m & ~tcf & ~tim] = 1
    lab[m & tim] = 2
    lab[c8 & ar & ~tim] = 3
    lab[c8 & ar & tim] = 4
    lab[c4] = 5
    return lab


# --------------------------------------------------------------------------- one slide
def ripley(ptsA, ptsB, area, radii, same, selfpts=False):
    """L(r) - r for one ordered pair, from the pair counts. Returns array over radii."""
    if selfpts: ptsB = ptsA
    nA, nB = len(ptsA), len(ptsB)
    if nA < 3 or nB < 3: return np.full(len(radii), np.nan)
    tA, tB = cKDTree(ptsA), cKDTree(ptsB)
    cnt = tA.count_neighbors(tB, radii).astype(float)
    if same: cnt = cnt - nA                     # drop each point paired with itself
    denom = nA * nB - (nA if same else 0)
    if denom <= 0: return np.full(len(radii), np.nan)
    K = area * cnt / denom
    return np.sqrt(np.maximum(K, 0) / np.pi) - radii


def slide_metrics(path):
    xy, T, cd3, cd8, tim, tcf, ar = read_slide(path)
    keep = T != "glass"
    xy, T = xy[keep], T[keep]
    lab = classify(T, cd3[keep], cd8[keep], tim[keep], tcf[keep], ar[keep])

    # ---- tissue mask and distance from its edge (same recipe as model_clustering.py)
    g = ((xy - xy.min(0)) // PX).astype(int)
    NX, NY = g.max(0) + 3
    msk = np.zeros((NX, NY), bool); msk[g[:, 0] + 1, g[:, 1] + 1] = True
    msk = ndimage.binary_fill_holes(ndimage.binary_closing(msk, iterations=3))
    l_, _ = ndimage.label(msk); msk = l_ == (np.argmax(np.bincount(l_.ravel())[1:]) + 1)
    dt = ndimage.distance_transform_edt(msk) * PX
    area = float(msk.sum()) * PX * PX                      # um^2
    depth = np.where(msk[g[:, 0] + 1, g[:, 1] + 1], dt[g[:, 0] + 1, g[:, 1] + 1], 0.0)

    rec = {"area_mm2": area * 1e-6}
    pos = {}
    for k, t in enumerate(TYPES):
        m = lab == k
        n = int(m.sum()); rec[f"{t}_n"] = n
        if n: rec[f"{t}_margin_um"] = float(depth[m].mean())
        if n >= MIN_N:
            p = xy[m]
            pos[t] = p if n <= MAXA else p[rng.choice(n, MAXA, replace=False)]
            nnd, _ = cKDTree(p).query(p, k=2)
            rec[f"{t}_CE_R"] = float(nnd[:, 1].mean() / (0.5 / np.sqrt(n / area)))

    # ---- Ripley, observed
    obs = {}
    for t, p in pos.items():
        obs[("self", t)] = ripley(p, p, area, RGRID, True)
    for a, b in PAIRS:
        if a in pos and b in pos:
            obs[("cross", a, b)] = ripley(pos[a], pos[b], area, RGRID, False)

    # ---- CSR null: the same number of points, uniform at random inside the tissue mask
    mi, mj = np.nonzero(msk)
    org = xy.min(0)

    def csr(n):
        k = rng.integers(0, len(mi), n)
        return np.column_stack([(mi[k] - 1 + rng.random(n)) * PX + org[0],
                                (mj[k] - 1 + rng.random(n)) * PX + org[1]])

    null = {k: [] for k in obs}
    for _ in range(NSHUF):
        for key in obs:
            if key[0] == "self":
                n = len(pos[key[1]])
                null[key].append(ripley(csr(n), None, area, RGRID, True, selfpts=True))
            else:
                a, b = key[1], key[2]
                null[key].append(ripley(csr(len(pos[a])), csr(len(pos[b])), area, RGRID, False))

    for key, o in obs.items():
        N = np.array(null[key])
        tag = f"Lself_{key[1]}" if key[0] == "self" else f"Lcross_{key[1]}__{key[2]}"
        rec[tag + "_curve"] = o
        rec[tag + "_null_lo"] = np.nanpercentile(N, 2.5, axis=0)
        rec[tag + "_null_hi"] = np.nanpercentile(N, 97.5, axis=0)
        i200 = int(np.argmin(abs(RGRID - R_SELF)))
        rec[tag + "_at200"] = float(o[i200])
        # sign of the departure at 200 um, +1 / -1 / 0
        lo, hi = rec[tag + "_null_lo"][i200], rec[tag + "_null_hi"][i200]
        rec[tag + "_sig200"] = 1 if o[i200] > hi else (-1 if o[i200] < lo else 0)
    return rec


# --------------------------------------------------------------------------- all slides
rows = []
for p in sorted(glob.glob(os.path.join(DATA, "d*_*_*.csv"))):
    nm = os.path.basename(p)[:-4]
    day, sex, mouse = nm.split("_")
    r = {"slide": nm, "day": int(day[1:]), "sex": "male" if sex == "M" else "female"}
    r.update(slide_metrics(p))
    rows.append(r); print("done", nm, flush=True)
if not rows: sys.exit(f"no slides in {DATA}")


def vals(day, sex, col):
    return np.array([r[col] for r in rows if r["day"] == day and r["sex"] == sex and col in r], float)


def mwu(a, b):
    if len(a) < 2 or len(b) < 2: return float("nan")
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def stars(p):
    if p != p: return ""
    return "**" if p < 0.01 else ("*" if p < 0.05 else "")


# --------------------------------------------------------------------------- bar panel
def panel(ax, col, title, ylab, hline=None):
    top, bot, cent = -1e30, 1e30, {}
    for i, d in enumerate(DAYS):
        for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):
            v = vals(d, sex, col)
            if not len(v): continue
            x = i + (k - .5) * .34; cent[(d, sex)] = x
            mu = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
            ax.bar(x, mu, .3, color=c, alpha=.75, zorder=2)
            if se: ax.errorbar(x, mu, yerr=se, color="#333", lw=1, capsize=3, zorder=4)
            ax.scatter(np.full(len(v), x) + np.linspace(-.07, .07, len(v)), v, s=16,
                       facecolors="none", edgecolors=c, linewidths=.9, zorder=5)
            top = max(top, mu + se, v.max()); bot = min(bot, 0.0, v.min())
    if top <= bot: top, bot = 1.0, 0.0
    rngv = top - bot; pad = rngv * .06

    for i, d in enumerate(DAYS):
        s = stars(mwu(vals(d, "male", col), vals(d, "female", col)))
        if s:
            y = top + pad
            ax.plot([i - .17, i + .17], [y, y], color="#111", lw=.9)
            ax.text(i, y + pad * .12, s, ha="center", va="bottom", fontsize=9.5, color="#111")

    lvl = top + pad * 2.6
    for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):
        for (d0, d1) in ((7, 14), (14, 21)):
            s = stars(mwu(vals(d0, sex, col), vals(d1, sex, col)))
            if not s: continue
            x0, x1 = cent.get((d0, sex)), cent.get((d1, sex))
            if x0 is None or x1 is None: continue
            y = lvl + k * pad * 1.4; g = (x1 - x0) * .06
            ax.plot([x0 + g, x1 - g], [y, y], color=c, lw=1.1)
            ax.plot([x0 + g] * 2, [y - pad * .18, y], color=c, lw=1.1)
            ax.plot([x1 - g] * 2, [y - pad * .18, y], color=c, lw=1.1)
            ax.text((x0 + x1) / 2, y + pad * .1, s, ha="center", va="bottom", fontsize=9, color=c)

    if hline is not None:
        ax.axhline(hline, color="#888", lw=.9, ls="--", zorder=1)
        ax.text(len(DAYS) - .55, hline, " CSR", va="bottom", ha="left", fontsize=7.5, color="#888")
    ax.set_xticks(range(len(DAYS))); ax.set_xticklabels([f"d{d}" for d in DAYS])
    ax.set_title(title, fontsize=10.5); ax.set_ylabel(ylab, fontsize=9)
    ax.set_ylim(min(bot, 0) - pad * .4, lvl + pad * 3.4)
    ax.grid(axis="y", color="#eee", lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)


def finish(fig, title, foot):
    import matplotlib.patches as mp
    fig.legend(handles=[mp.Patch(color=BLUE, alpha=.75, label="Male"),
                        mp.Patch(color=PINK, alpha=.75, label="Female")],
               loc="upper right", bbox_to_anchor=(.995, .995), frameon=False, fontsize=9)
    fig.suptitle(title, fontsize=12.5)
    fig.text(.5, .012, foot, ha="center", fontsize=8.3, color="#555")
    fig.tight_layout(rect=[0, .035, 1, .94])


FOOT = ("Black: male vs female at that day.  Coloured: change between days within a sex.  "
        "Mann-Whitney two-sided, * p<0.05 ** p<0.01.  Circles: one mouse.")

for col_sfx, title, ylab, hline, fname in (
        ("_margin_um", "Mean distance from the tumour margin", "mean dist. from margin (µm)", None, "Margin_distance"),
        ("_CE_R", "Clark-Evans R  (R<1 clustered, R>1 dispersed)", "Clark-Evans R", 1.0, "Clark_Evans"),
        ("_at200", f"Ripley L-self at r = {R_SELF:.0f} µm", "L-self (µm)", 0.0, "Ripley_Lself")):
    fig, axs = plt.subplots(2, 3, figsize=(13.0, 7.8))
    for ax, t in zip(axs.flat, TYPES):
        c = f"Lself_{t}_at200" if col_sfx == "_at200" else t + col_sfx
        panel(ax, c, NICE[t], ylab, hline)
    finish(fig, "Imaging data — " + title, FOOT)
    for e in ("png", "pdf"): fig.savefig(f"{OUT}/{fname}.{e}", dpi=300)
    plt.close(fig); print("wrote", fname, flush=True)

# --------------------------------------------------------------------------- cross-pair curves
fig, axs = plt.subplots(2, 3, figsize=(13.0, 6.6), height_ratios=[3, 1])
for j, (a, b) in enumerate(PAIRS):
    ax, axt = axs[0, j], axs[1, j]
    tag = f"Lcross_{a}__{b}"
    for sex, c, ls in (("male", BLUE, "-"), ("female", PINK, "-")):
        for d, lw, alpha in ((7, 1.0, .55), (14, 1.6, .8), (21, 2.2, 1.0)):
            C = [r[tag + "_curve"] for r in rows if r["day"] == d and r["sex"] == sex and tag + "_curve" in r]
            if not C: continue
            C = np.array(C); m = np.nanmean(C, 0)
            ax.plot(RGRID, m, color=c, lw=lw, alpha=alpha, ls=ls)
            if d == 21:
                sd = np.nanstd(C, 0, ddof=1) / np.sqrt(len(C)) if len(C) > 1 else np.zeros_like(m)
                ax.fill_between(RGRID, m - sd, m + sd, color=c, alpha=.15, lw=0)
    ax.axhline(0, color="#888", lw=.9, ls="--")
    ax.set_title(f"{NICE[a]} × {NICE[b]}", fontsize=10.5)
    ax.set_xlabel("Distance (µm)", fontsize=9); ax.set_ylabel("L(r) − r  (µm)", fontsize=9)
    ax.grid(color="#eee", lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)

    # triangles: per day, is the departure from the shuffled null consistent across mice?
    axt.set_xlim(ax.get_xlim()); axt.set_ylim(-1, 2); axt.axis("off")
    for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):
        axt.text(RGRID[0] - 60, 1 - k, sex[0].upper(), fontsize=8, color=c, va="center", ha="right")
        for d, al in ((7, .35), (14, .65), (21, 1.0)):
            C = [r[tag + "_curve"] for r in rows if r["day"] == d and r["sex"] == sex and tag + "_curve" in r]
            LO = [r[tag + "_null_lo"] for r in rows if r["day"] == d and r["sex"] == sex and tag + "_null_lo" in r]
            HI = [r[tag + "_null_hi"] for r in rows if r["day"] == d and r["sex"] == sex and tag + "_null_hi" in r]
            if not C: continue
            C, LO, HI = np.array(C), np.array(LO), np.array(HI)
            up = (C > HI).sum(0); dn = (C < LO).sum(0)
            ax.set_xlim(RGRID[0]-20, RGRID[-1]+20)
            for i, r_ in enumerate(RGRID):
                if up[i] >= 3: axt.plot(r_, 1 - k, marker="^", color=c, ms=5, alpha=al)
                elif dn[i] >= 3: axt.plot(r_, 1 - k, marker="v", color=c, ms=5, alpha=al)
finish(fig, "Imaging data — cross-type Ripley's L",
       "Line darkness: d7 (lightest) → d21 (darkest).  Band: SEM at d21.  "
       "Triangles: ≥3 of 5 mice outside the CSR 95% envelope (▲ L>0 clustered, ▼ L<0 dispersed).")
for e in ("png", "pdf"): fig.savefig(f"{OUT}/Ripley_cross.{e}", dpi=300)
plt.close(fig); print("wrote Ripley_cross", flush=True)

# --------------------------------------------------------------------------- tables
scalar = ["area_mm2"] + [f"{t}_n" for t in TYPES] + [f"{t}_margin_um" for t in TYPES] \
         + [f"{t}_CE_R" for t in TYPES] + [f"Lself_{t}_at200" for t in TYPES] \
         + [f"Lcross_{a}__{b}_at200" for a, b in PAIRS]
per = [{**{k: r[k] for k in ("slide", "day", "sex")},
        **{c: r.get(c, np.nan) for c in scalar}} for r in sorted(rows, key=lambda r: (r["day"], r["sex"], r["slide"]))]
summ = []
for c in scalar:
    for d in DAYS:
        a_, b_ = vals(d, "male", c), vals(d, "female", c)
        summ.append({"metric": c, "day": d, "male_mean": a_.mean() if len(a_) else np.nan, "male_n": len(a_),
                     "female_mean": b_.mean() if len(b_) else np.nan, "female_n": len(b_),
                     "p_male_vs_female": mwu(a_, b_)})
try:
    import pandas as pd
    with pd.ExcelWriter(f"{OUT}/spatial_panels.xlsx") as w:
        pd.DataFrame(per).to_excel(w, sheet_name="per_slide", index=False)
        pd.DataFrame(summ).to_excel(w, sheet_name="tests", index=False)
        pd.DataFrame({"radii_um": RGRID}).to_excel(w, sheet_name="radii", index=False)
    print("wrote", f"{OUT}/spatial_panels.xlsx")
except Exception as e:
    print("xlsx failed:", e)
    with open(f"{OUT}/spatial_tests.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(summ[0])); wr.writeheader(); wr.writerows(summ)

print("\nday-21 male vs female, p values worth checking against Das's panels:")
for c in [f"{t}_CE_R" for t in TYPES] + [f"{t}_margin_um" for t in TYPES]:
    p = mwu(vals(21, "male", c), vals(21, "female", c))
    if p == p: print(f"  {c:26s} p = {p:.4f} {stars(p)}")
print(f"\nall output in {OUT}/   (NSHUF={NSHUF}, MAXA={MAXA})")
