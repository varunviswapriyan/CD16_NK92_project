#!/usr/bin/env python3
"""
replot_clustering.py -- redraw the clustering figures from model_clustering_out, simplified:
only the imaging data and the model, side by side, no lattice-control bars and no hatching.

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias, after model_clustering.py has run):
    python3 ../replot_clustering.py model_clustering_out
Writes model_clustering_out/simple/Clark_Evans_simple.png/.pdf and NN_distances_simple.png/.pdf
Takes a few seconds; it only re-reads the spreadsheet.
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

TYPES = ["CD4", "Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust"]
TITLE = {"CD4": "CD4+ T", "Tex_prog": "Tex_prog", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhausted CD8+",
         "AR_Mature": "AR+ Mature CD8+", "AR_Exhaust": "AR+ Exhausted CD8+"}
PAIRS = [("CD4", "Exhaust_CD8"), ("Mature_CD8", "Exhaust_CD8"), ("Mature_CD8", "AR_Exhaust"),
         ("Tex_prog", "Exhaust_CD8"), ("Tex_prog", "Mature_CD8")]
M_C, F_C = "#4f86e8", "#e2609e"
DAYS = [14, 21]
DROP_FEMALE = {"AR_Mature", "AR_Exhaust"}   # too few AR+ cells in females for a spatial statistic to mean anything


def panel(ax, df, col, ylab, title, hline=None, need_n=None):
    """Four bar groups: Imaging data d14, d21 | Model d14, d21. Empty slots are kept and labelled."""
    pos, ticks, labs, missing = 0.0, [], [], []
    split_x = None
    for gi, src in enumerate(("data", "model")):
        for day in DAYS:
            s = df[(df.source == src) & (df.day == day)]
            for k, (sex, c) in enumerate((("male", M_C), ("female", F_C))):
                if sex == "female" and need_n in DROP_FEMALE:
                    missing.append(pos + .85 * k); continue
                ss = s[s.sex == sex]
                v = ss[col].dropna().values if (col in ss.columns and len(ss)) else np.array([])
                if len(v) == 0:
                    missing.append(pos + .85 * k); continue
                ax.bar(pos + .85 * k, v.mean(), .8, color=c,
                       yerr=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else None,
                       capsize=3, ecolor="#444", linewidth=0)
                if len(v) > 1:
                    ax.scatter(pos + .85 * k + np.random.uniform(-.14, .14, len(v)), v, s=9,
                               color="#16307a" if sex == "male" else "#8c1452", zorder=3, linewidths=0)
            ticks.append(pos + .425); labs.append(f"day {day}")
            pos += 2.5
        if gi == 0: split_x = pos - 0.55

    if hline is not None: ax.axhline(hline, color="#888", lw=1.0, ls="--", zorder=0)
    if split_x is not None: ax.axvline(split_x, color="#bbb", lw=1.0)
    ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=8.5)
    ax.set_xlim(-0.8, pos - 1.2)
    top = ax.get_ylim()[1]
    for mx in missing:
        ax.text(mx, top * 0.015, "too few cells", ha="center", va="bottom", rotation=90,
                fontsize=6.5, color="#999")
    if split_x is not None:
        ax.text(split_x / 2 - 0.2, top * 1.02, "Imaging data", ha="center", fontsize=9, fontweight="bold", color="#333")
        ax.text(split_x + (pos - 1.2 - split_x) / 2, top * 1.02, "Model", ha="center", fontsize=9, fontweight="bold", color="#333")
    ax.set_ylim(0, top * 1.12)
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=18)
    ax.set_ylabel(ylab, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#eee"); ax.set_axisbelow(True)


def main(src):
    out = os.path.join(src, "simple"); os.makedirs(out, exist_ok=True)
    df = pd.read_excel(f"{src}/model_clustering_vs_data.xlsx", sheet_name="per_slide_or_run")
    df = df[df.source.isin(["data", "model"])]
    np.random.seed(0)

    fig, axs = plt.subplots(2, 3, figsize=(15, 8.5))
    for ax, t in zip(axs.ravel(), TYPES):
        panel(ax, df, f"{t}_CE_R", "Clark-Evans R", TITLE[t], hline=1.0, need_n=t)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=M_C), plt.Rectangle((0, 0), 1, 1, color=F_C)],
               labels=["Male", "Female"], frameon=False, fontsize=10, ncol=2, loc="upper right",
               bbox_to_anchor=(0.995, 0.995))
    fig.suptitle("Local clustering of each cell type (Clark-Evans R).  Lower = more clustered;  dashed line = randomly scattered",
                 fontsize=12, fontweight="bold", x=0.44)
    fig.text(0.5, 0.012, "AR+ types are not plotted for females: too few cells for the statistic to be interpretable",
             ha="center", fontsize=9, color="#555")
    fig.tight_layout(rect=[0, 0.03, 1, 0.955])
    for e in ("png", "pdf"): fig.savefig(f"{out}/Clark_Evans_simple.{e}", dpi=300)
    plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(15, 8.5))
    for ax, (a, b) in zip(axs.ravel(), PAIRS):
        panel(ax, df, f"nn_{a}_{b}", "Mean distance (um)", f"{TITLE[a]} to nearest\n{TITLE[b]}", need_n=b)
    axs.ravel()[-1].axis("off")
    axs.ravel()[-1].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=M_C), plt.Rectangle((0, 0), 1, 1, color=F_C)],
                           labels=["Male", "Female"], frameon=False, fontsize=11, loc="center")
    fig.suptitle("Distance from each cell type to the nearest cell of another type.  Lower = the two types sit closer together",
                 fontsize=12, fontweight="bold")
    fig.text(0.5, 0.012, "Distances to AR+ types are not plotted for females: too few cells for the statistic to be interpretable",
             ha="center", fontsize=9, color="#555")
    fig.tight_layout(rect=[0, 0.03, 1, 0.96])
    for e in ("png", "pdf"): fig.savefig(f"{out}/NN_distances_simple.{e}", dpi=300)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    main(sys.argv[1])
