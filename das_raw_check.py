#!/usr/bin/env python3
"""
das_raw_check.py -- (1) recompute the metrics of Das's Claude report (made from Giuseppe's PNG maps) from the RAW cell
coordinates, and compare with his numbers; (2) CD8 state vs depth inside the tumour (exhausted / progenitor / Tpex).

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias):
    python3 ../das_raw_check.py zihai_data/Processed_Zihai_Data das_check_out
Writes das_check_out/raw_data_check_of_Das_analysis.xlsx and das_check_out/CD8_state_vs_depth.png (+ .pdf)
Needs mif_spatial.py in the same folder as this script. About 2-5 minutes.

Cell types as in Giuseppe's maps (no PD1): CD4 = CD3+CD8-; Tex_prog = AR- TCF1+ Tim3- CD8; Mature = AR- TCF1- Tim3- CD8;
Exhaust = AR- Tim3+ CD8; AR_Mature / AR_Exhaust = AR+ CD8 Tim3- / Tim3+.
Tissue mask = 10 um grid of cell positions, closed and hole-filled, largest piece; distance from margin = distance to the
mask edge; Clark-Evans R = mean nearest-neighbour distance / (0.5 / sqrt(n / mask area)). Mann-Whitney U, uncorrected,
as in Das's report.
Depth: imaging software's Tumor/Stroma labels; depth of a CD8 in the tumour = distance to the nearest Stroma cell.
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy import ndimage, stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mif_spatial import read_slide
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

PX = 10.0
DEPTH = ["stroma", "tumour 0-50", "tumour 50-200", "tumour >200"]
# Das's report: (day, metric) -> (male mean, female mean, p)
DAS = {(21, "AR_Mature_n"): (470.6, 41.0, 0.0079), (21, "nn_Mature_CD8_AR_Exhaust"): (92.3, 734.6, 0.0079),
       (21, "AR_Exhaust_n"): (249.6, 6.2, 0.0119), (14, "AR_Mature_n"): (203.6, 12.8, 0.0195),
       (7, "CD4_n"): (1548.8, 2756.8, 0.0318), (7, "Tex_prog_n"): (376.8, 699.8, 0.0318),
       (7, "Mature_CD8_mean_dist"): (150.2, 223.4, 0.0318), (7, "CD4_CE_R"): (1.1, 1.2, 0.0318),
       (7, "Tex_prog_CE_R"): (0.8, 0.9, 0.0318), (7, "nn_CD4_Exhaust_CD8"): (448.1, 110.4, 0.0318),
       (7, "nn_Mature_CD8_Exhaust_CD8"): (441.9, 108.6, 0.0318), (14, "nn_Mature_CD8_Exhaust_CD8"): (66.7, 38.6, 0.0318),
       (14, "nn_Mature_CD8_AR_Exhaust"): (220.6, 525.1, 0.0318), (21, "nn_CD4_Exhaust_CD8"): (36.9, 45.6, 0.0318),
       (7, "Exhaust_CD8_peri_frac"): (0.7, 0.4, 0.0362)}


def per_slide(f):
    name = os.path.basename(f)[:-4]; day, sx, _ = name.split("_")
    xy, T, cd3, cd8, pd1, tim, tcf, ar = read_slide(f)
    k = T != "glass"; xy, T, cd3, cd8, pd1, tim, tcf, ar = xy[k], T[k], cd3[k], cd8[k], pd1[k], tim[k], tcf[k], ar[k]
    c8 = cd3 & cd8
    types = {"CD4": cd3 & ~cd8, "Tex_prog": c8 & ~ar & tcf & ~tim, "Mature_CD8": c8 & ~ar & ~tcf & ~tim,
             "Exhaust_CD8": c8 & ~ar & tim, "AR_Mature": c8 & ar & ~tim, "AR_Exhaust": c8 & ar & tim}
    g = ((xy - xy.min(0)) // PX).astype(int); NX, NY = g.max(0) + 3
    m = np.zeros((NX, NY), bool); m[g[:, 0] + 1, g[:, 1] + 1] = True
    m = ndimage.binary_fill_holes(ndimage.binary_closing(m, iterations=3))
    lab, _ = ndimage.label(m); m = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    dcell = (ndimage.distance_transform_edt(m) * PX)[g[:, 0] + 1, g[:, 1] + 1]; area = m.sum() * PX * PX
    r = dict(id=name, day=int(day[1:]), sex=sx)
    for t, msk in types.items():
        n = int(msk.sum()); r[f"{t}_n"] = n
        if n >= 5:
            r[f"{t}_mean_dist"] = dcell[msk].mean(); r[f"{t}_peri_frac"] = (dcell[msk] < 500).mean()
            d, _ = cKDTree(xy[msk]).query(xy[msk], k=2); r[f"{t}_CE_R"] = d[:, 1].mean() / (0.5 / np.sqrt(n / area))
    for a, b in (("CD4", "Exhaust_CD8"), ("Mature_CD8", "Exhaust_CD8"), ("Mature_CD8", "AR_Exhaust")):
        if types[a].sum() >= 5 and types[b].sum() >= 1:
            r[f"nn_{a}_{b}"] = cKDTree(xy[types[b]]).query(xy[types[a]])[0].mean()
    # CD8 state vs depth inside the tumour region
    tum, st = T == "Tumor", T == "Stroma"
    exh, prog = c8 & tim, c8 & tcf & ~tim; tpex = prog & pd1
    dep = np.zeros(len(T)); mm = c8 & tum; dep[mm] = cKDTree(xy[st]).query(xy[mm])[0]
    where = {"stroma": st, "tumour 0-50": tum & (dep < 50), "tumour 50-200": tum & (dep >= 50) & (dep < 200), "tumour >200": tum & (dep >= 200)}
    g2 = dict(slide=name, day=int(day[1:]), sex=sx)
    for b, w in where.items():
        n = (c8 & w).sum()
        for nm, s in (("exh", exh), ("prog", prog), ("tpex", tpex)):
            g2[f"{nm} {b}"] = (s & w).sum() / n if n >= 20 else np.nan
    print(f"  {name}", flush=True)
    return r, g2


def main(ddir, out):
    os.makedirs(out, exist_ok=True)
    files = sorted(glob.glob(os.path.join(ddir, "d*_*_*.csv")))
    res = [per_slide(f) for f in files]; R = [a for a, _ in res]; G = pd.DataFrame([b for _, b in res])
    keys = [k for k in R[0] if k not in ("id", "day", "sex")]
    tests = []
    for day in (7, 14, 21):
        for k in keys:
            mv = [r[k] for r in R if r["day"] == day and r["sex"] == "M" and k in r]
            fv = [r[k] for r in R if r["day"] == day and r["sex"] == "F" and k in r]
            if len(mv) < 3 or len(fv) < 3: continue
            tests.append(dict(day=day, metric=k, male_mean=np.mean(mv), female_mean=np.mean(fv),
                              p_rank=stats.mannwhitneyu(mv, fv, alternative="two-sided").pvalue,
                              separation="all M>F" if min(mv) > max(fv) else ("all F>M" if min(fv) > max(mv) else "")))
    A = pd.DataFrame(tests); D = {(t["day"], t["metric"]): t for t in tests}
    cmp = []
    for (d, k), (dm, df, dp) in DAS.items():
        t = D.get((d, k))
        if t is None: continue
        cmp.append(dict(day=d, metric=k, das_male=dm, das_female=df, das_p=dp, raw_male=round(t["male_mean"], 3),
                        raw_female=round(t["female_mean"], 3), raw_p=round(t["p_rank"], 3),
                        same_direction="yes" if np.sign(t["male_mean"] - t["female_mean"]) == np.sign(dm - df) else "no",
                        raw_significant="yes" if t["p_rank"] < 0.05 else "no"))
    C = pd.DataFrame(cmp)
    print("\nDas's significant results recomputed from the raw coordinates:")
    print(C.to_string(index=False))
    print(f"\nsame direction: {(C.same_direction == 'yes').sum()}/{len(C)}   still p<0.05: {(C.raw_significant == 'yes').sum()}/{len(C)}")
    print("\nAll raw-data tests with p<0.05:")
    print(A[A.p_rank < 0.05].sort_values("p_rank").to_string(index=False))
    print("\nCD8 state vs depth (mean over slides; paired Wilcoxon stroma vs >200 um inside):")
    for w in ("exh", "prog", "tpex"):
        v = G[[f"{w} {b}" for b in DEPTH]].values; ok = ~np.isnan(v[:, 0]) & ~np.isnan(v[:, 3])
        p = stats.wilcoxon(v[ok, 0], v[ok, 3]).pvalue
        print(f"  {w:5s} " + "  ".join(f"{b} {np.nanmean(v[:, i]):.3f}" for i, b in enumerate(DEPTH)) +
              f"   deeper higher in {(v[ok, 3] > v[ok, 0]).sum()}/{ok.sum()} slides, p = {p:.2g}")
    xl = os.path.join(out, "raw_data_check_of_Das_analysis.xlsx")
    with pd.ExcelWriter(xl) as w:
        pd.DataFrame({"README": [l.strip() for l in __doc__.strip().splitlines() if l.strip()]}).to_excel(w, "README", index=False)
        C.to_excel(w, "Das results vs raw data", index=False)
        A.sort_values("p_rank").to_excel(w, "all raw-data tests", index=False)
        G.to_excel(w, "exhaustion gradient", index=False)
        pd.DataFrame(R).to_excel(w, "per slide", index=False)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    lab = ["stroma", "tumour\n0-50 um", "tumour\n50-200 um", "tumour\n>200 um"]
    for ax, (wk, title) in zip(axs, (("exh", "Exhausted (Tim3+) share of CD8"), ("tpex", "Progenitor exhausted (TCF1+PD1+Tim3-) share of CD8"))):
        for day, col in ((7, "#9aa5b8"), (14, "#4a6fa5"), (21, "#1b2a49")):
            v = G[G.day == day][[f"{wk} {b}" for b in DEPTH]].values
            ax.errorbar(range(4), np.nanmean(v, 0), yerr=np.nanstd(v, 0, ddof=1) / np.sqrt(np.sum(~np.isnan(v), 0)),
                        marker="o", color=col, lw=2, capsize=3, label=f"day {day}")
        ax.set_xticks(range(4)); ax.set_xticklabels(lab); ax.set_title(title, fontsize=10); ax.grid(True, axis="y", color="#e6e6e6", lw=.6)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axs[0].legend(frameon=False); axs[0].set_ylabel("fraction of CD8 at that location"); fig.tight_layout()
    fig.savefig(os.path.join(out, "CD8_state_vs_depth.png"), dpi=200); fig.savefig(os.path.join(out, "CD8_state_vs_depth.pdf"))
    print(f"\nwrote {xl} and {out}/CD8_state_vs_depth.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "das_check_out")
