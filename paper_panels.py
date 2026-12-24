#!/usr/bin/env python3
"""
paper_panels.py -- the imaging-data panels for Figure 4, rebuilt from the raw Zenodo CSVs.

Reproduces, from the data rather than from the images:
  Panel A  tumour area per mouse at days 7, 14, 21
  Panel B  cell counts per subtype, same days
  plus the same two as FOLD CHANGE relative to day 14, to match the model panels.

Significance marks, as agreed in the Dec 23 meeting:
  BLACK stars above a pair of bars  = male vs female at that day
  COLOURED stars (blue/pink) between two days = change across time within that sex
  Mann-Whitney U, two-sided.  * p<0.05  ** p<0.01.
  With 5 vs 5 mice the smallest attainable p is 0.0079, so *** can never occur; it is not used.

Usage, from ~/CD16_NK92_project/SPPARKS_Sex_Bias:
    python3 ../paper_panels.py zihai_data/Processed_Zihai_Data paper_panels_out

Writes into OUTDIR:
    Area_by_day.png/pdf          Counts_by_day.png/pdf
    Area_foldchange.png/pdf      Counts_foldchange.png/pdf
    paper_panels.xlsx            per-slide values, group means, every p value
"""
import sys, os, glob, csv
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "zihai_data/Processed_Zihai_Data"
OUT = sys.argv[2] if len(sys.argv) > 2 else "paper_panels_out"
os.makedirs(OUT, exist_ok=True)

BLUE, PINK = "#1f4db8", "#b81f5b"
DAYS = [7, 14, 21]
BIN = 30.0  # um, area binning

# subtypes, in the order they are plotted
TYPES = ["Total_CD8", "Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust", "CD4"]
NICE = {"Total_CD8": "Total CD8+", "Tex_prog": "Tex_prog", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhausted CD8+",
        "AR_Mature": "AR+ mature CD8+", "AR_Exhaust": "AR+ exhausted CD8+", "CD4": "CD4+"}


# ------------------------------------------------------------------ read one slide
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


def slide_values(path):
    """One row per slide: tumour area and the count of every subtype."""
    xy, T, cd3, cd8, tim, tcf, ar = read_slide(path)
    keep = T != "glass"
    xy, T, cd3, cd8, tim, tcf, ar = xy[keep], T[keep], cd3[keep], cd8[keep], tim[keep], tcf[keep], ar[keep]
    c8, c4 = cd3 & cd8, cd3 & ~cd8
    m = c8 & ~ar
    rec = {
        "Tex_prog":    int((m & tcf & ~tim).sum()),
        "Mature_CD8":  int((m & ~tcf & ~tim).sum()),
        "Exhaust_CD8": int((m & tim).sum()),
        "AR_Mature":   int((c8 & ar & ~tim).sum()),
        "AR_Exhaust":  int((c8 & ar & tim).sum()),
        "CD4":         int(c4.sum()),
    }
    rec["Total_CD8"] = int(c8.sum())
    # tumour area: area covered by cells the imaging software called "Tumor",
    # counted as occupied 30 um bins (the imaging annotation, so no hull choice is needed)
    tum = T == "Tumor"
    cells = set(zip((xy[tum, 0] // BIN).astype(int), (xy[tum, 1] // BIN).astype(int)))
    rec["area_mm2"] = len(cells) * (BIN * BIN) * 1e-6
    rec["n_cancer_est"] = 0.7 * float((~cd3).sum())   # cancer ~ 70% of CD3- cells, as in the model
    return rec


# ------------------------------------------------------------------ gather every slide
rows = []
for p in sorted(glob.glob(os.path.join(DATA, "d*_*_*.csv"))):
    name = os.path.basename(p)[:-4]              # d14_M_4
    day, sex, idx = name.split("_")
    rec = {"slide": name, "day": int(day[1:]), "sex": "male" if sex == "M" else "female", "mouse": idx}
    rec.update(slide_values(p))
    rows.append(rec)
    print("read", name, flush=True)
if not rows:
    sys.exit(f"no slides found in {DATA}")

COLS = ["area_mm2", "n_cancer_est"] + TYPES


def vals(day, sex, col):
    return np.array([r[col] for r in rows if r["day"] == day and r["sex"] == sex], float)


def mwu(a, b):
    if len(a) < 2 or len(b) < 2: return float("nan")
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def stars(p):
    if p != p: return ""
    return "**" if p < 0.01 else ("*" if p < 0.05 else "")


# ------------------------------------------------------------------ one panel
def panel(ax, col, title, ylab, fold=False):
    """Bars by day, male and female, with both kinds of significance mark."""
    base = {s: vals(14, s, col).mean() for s in ("male", "female")}
    top = 0
    cent = {}
    for i, d in enumerate(DAYS):
        for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):
            v = vals(d, sex, col)
            if fold:
                if base[sex] == 0 or not np.isfinite(base[sex]): continue
                v = v / base[sex]
            if not len(v): continue
            x = i + (k - .5) * .34
            cent[(d, sex)] = x
            mu = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
            ax.bar(x, mu, .3, color=c, alpha=.75, zorder=2)
            if se: ax.errorbar(x, mu, yerr=se, color="#333", lw=1, capsize=3, zorder=4)
            ax.scatter(np.full(len(v), x) + np.linspace(-.07, .07, len(v)), v, s=16,
                       facecolors="none", edgecolors=c, linewidths=.9, zorder=5)
            top = max(top, mu + se, v.max())
    if top <= 0: top = 1.0
    pad = top * .06

    # black stars: male vs female at each day
    for i, d in enumerate(DAYS):
        a, b = vals(d, "male", col), vals(d, "female", col)
        s = stars(mwu(a, b))
        if s:
            y = top + pad
            ax.plot([i - .17, i + .17], [y, y], color="#111", lw=.9)
            ax.text(i, y + pad * .15, s, ha="center", va="bottom", fontsize=10, color="#111")

    # coloured stars: change across time, within each sex
    lvl = top + pad * 2.6
    for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):
        for (d0, d1) in ((7, 14), (14, 21)):
            a, b = vals(d0, sex, col), vals(d1, sex, col)
            s = stars(mwu(a, b))
            if not s: continue
            x0, x1 = cent.get((d0, sex)), cent.get((d1, sex))
            if x0 is None or x1 is None: continue
            y = lvl + k * pad * 1.4
            g = (x1 - x0) * .06                      # gap so consecutive spans stay separate
            ax.plot([x0 + g, x1 - g], [y, y], color=c, lw=1.1)
            ax.plot([x0 + g, x0 + g], [y - pad * .18, y], color=c, lw=1.1)
            ax.plot([x1 - g, x1 - g], [y - pad * .18, y], color=c, lw=1.1)
            ax.text((x0 + x1) / 2, y + pad * .12, s, ha="center", va="bottom", fontsize=9, color=c)

    if fold: ax.axhline(1.0, color="#999", lw=.8, ls=":", zorder=1)
    ax.set_xticks(range(len(DAYS))); ax.set_xticklabels([f"d{d}" for d in DAYS])
    ax.set_title(title, fontsize=11); ax.set_ylabel(ylab, fontsize=9)
    ax.set_ylim(0, lvl + pad * 3.4)
    ax.grid(axis="y", color="#eee", lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)


def legend(fig):
    import matplotlib.patches as mp
    fig.legend(handles=[mp.Patch(color=BLUE, alpha=.75, label="male"),
                        mp.Patch(color=PINK, alpha=.75, label="female")],
               loc="upper right", bbox_to_anchor=(.995, .995), frameon=False, fontsize=9)


def note(fig):
    fig.text(.5, .012, "Black marks: male vs female at that day.  Coloured marks: change between days within a sex.  "
                       "Mann-Whitney, two-sided.  * p<0.05  ** p<0.01",
             ha="center", fontsize=8.5, color="#555")


# ------------------------------------------------------------------ figures
for fold, tag, sfx in ((False, "", "by_day"), (True, "fold change vs day 14, ", "foldchange")):
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.6))
    panel(axs[0], "area_mm2", "Tumour area", "fold change" if fold else "area (mm²)", fold)
    panel(axs[1], "n_cancer_est", "Cancer cells (0.7 × CD3−)", "fold change" if fold else "cells", fold)
    fig.suptitle(f"Imaging data — tumour size ({tag}one point per mouse)", fontsize=12.5)
    legend(fig); note(fig); fig.tight_layout(rect=[0, .035, 1, .93])
    for e in ("png", "pdf"): fig.savefig(f"{OUT}/Area_{sfx}.{e}", dpi=300)
    plt.close(fig)

    fig, axs = plt.subplots(2, 4, figsize=(16.4, 8.0))
    for ax, t in zip(axs.flat, TYPES):
        panel(ax, t, NICE[t], "fold change" if fold else "cells per section", fold)
    fig.suptitle(f"Imaging data — T cell subsets ({tag}one point per mouse)", fontsize=12.5)
    legend(fig); note(fig); fig.tight_layout(rect=[0, .03, 1, .945])
    for e in ("png", "pdf"): fig.savefig(f"{OUT}/Counts_{sfx}.{e}", dpi=300)
    plt.close(fig)
    print("wrote", sfx, flush=True)

# ------------------------------------------------------------------ tables
per = [{k: r[k] for k in ["slide", "day", "sex"] + COLS} for r in sorted(rows, key=lambda r: (r["day"], r["sex"], r["slide"]))]

summ = []
for col in COLS:
    for d in DAYS:
        a, b = vals(d, "male", col), vals(d, "female", col)
        summ.append({"metric": col, "day": d, "comparison": "male vs female",
                     "male_mean": a.mean() if len(a) else np.nan, "male_n": len(a),
                     "female_mean": b.mean() if len(b) else np.nan, "female_n": len(b),
                     "ratio_M_over_F": (a.mean() / b.mean()) if len(a) and len(b) and b.mean() else np.nan,
                     "p_MWU": mwu(a, b)})
    for sex in ("male", "female"):
        for (d0, d1) in ((7, 14), (14, 21), (7, 21)):
            a, b = vals(d0, sex, col), vals(d1, sex, col)
            summ.append({"metric": col, "day": f"{d0}->{d1}", "comparison": f"{sex} across time",
                         "male_mean": a.mean() if len(a) else np.nan, "male_n": len(a),
                         "female_mean": b.mean() if len(b) else np.nan, "female_n": len(b),
                         "ratio_M_over_F": (b.mean() / a.mean()) if len(a) and a.mean() else np.nan,
                         "p_MWU": mwu(a, b)})

fold_rows = []
for col in COLS:
    f = {}
    for sex in ("male", "female"):
        b14 = vals(14, sex, col).mean()
        f[sex] = (vals(21, sex, col).mean() / b14) if b14 else np.nan
    fold_rows.append({"metric": col, "male_fold_14_to_21": f["male"], "female_fold_14_to_21": f["female"],
                      "ratio_of_folds_M_over_F": f["male"] / f["female"] if f["female"] else np.nan})

try:
    import pandas as pd
    with pd.ExcelWriter(f"{OUT}/paper_panels.xlsx") as w:
        pd.DataFrame(per).to_excel(w, "per_slide", index=False)
        pd.DataFrame(summ).to_excel(w, "tests", index=False)
        pd.DataFrame(fold_rows).to_excel(w, "fold_change_14_to_21", index=False)
    print("wrote", f"{OUT}/paper_panels.xlsx")
except Exception as e:
    print("xlsx failed:", e)
    with open(f"{OUT}/paper_panels_tests.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(summ[0])); wr.writeheader(); wr.writerows(summ)

print("\nfold change day 14 -> 21 (the number that goes against the model's 1.54):")
for r in fold_rows:
    if r["metric"] in ("area_mm2", "n_cancer_est"):
        print(f"  {r['metric']:14s} male {r['male_fold_14_to_21']:.3f}  female {r['female_fold_14_to_21']:.3f}"
              f"  ratio {r['ratio_of_folds_M_over_F']:.3f}")
print(f"\nall output in {OUT}/")
