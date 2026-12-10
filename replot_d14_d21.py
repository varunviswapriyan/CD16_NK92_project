#!/usr/bin/env python3
"""
replot_d14_d21.py -- redraw the model-vs-data figures from model_vs_data_out (no recomputing, a few seconds):
days 14 and 21 only, and data and model panels of the same cell type share the same y axis.

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias, after model_vs_data_figs.py has run):
    python3 ../replot_d14_d21.py model_vs_data_out
Writes model_vs_data_out/d14_d21/*.png and .pdf
"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model_vs_data_figs as F
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

DAYS = [14, 21]


def counts(df, out):
    fig, axs = plt.subplots(2, 6, figsize=(20, 7.5), gridspec_kw=dict(width_ratios=[1, 1] * 3))
    for i, t in enumerate(F.TYPES):
        r, c = divmod(i, 3)
        a1, a2 = axs[r, 2 * c], axs[r, 2 * c + 1]
        F.bar_panel(a1, df[df.source == "data"], t, DAYS, True)
        F.bar_panel(a2, df[df.source == "model"], t, DAYS, False)
        a1.set_title(F.TITLE[t] + "  data", color=F.TCOL[t], fontsize=9, fontweight="bold")
        a2.set_title(F.TITLE[t] + "  model", color=F.TCOL[t], fontsize=9, fontweight="bold")
        top = max(a1.get_ylim()[1], a2.get_ylim()[1])
        a1.set_ylim(0, top); a2.set_ylim(0, top)
        a1.set_ylabel("Cell count", fontsize=8)
    axs[1, 5].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=F.M_C), plt.Rectangle((0, 0), 1, 1, color=F.F_C)],
                     labels=["Male", "Female"], frameon=False, fontsize=8)
    fig.suptitle("Cell counts, male vs female, days 14 and 21: imaging data (whole section) and model (6 x 6 mm box)",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/Counts_6types_data_and_model_d14_d21.{e}", dpi=200)
    plt.close(fig)


def profiles(df, types, out, fname):
    panels = [("data", 14), ("model", 14), ("data", 21), ("model", 21)]
    fig, axs = plt.subplots(len(types), 4, figsize=(14, 2.7 * len(types)), squeeze=False, sharey="row")
    for i, t in enumerate(types):
        top = 0.0
        for j, (src, day) in enumerate(panels):
            ax = axs[i, j]
            for sex, col in (("male", "#2f62d8"), ("female", "#e0408a")):
                r = F.prof(df[df.source == src], t, day, sex)
                if r is None: continue
                top = max(top, np.nanmax(r[0] + r[1]))
                ax.plot(F.CEN, r[0], color=col, lw=1.6, label=sex.capitalize())
                ax.fill_between(F.CEN, r[0] - r[1], r[0] + r[1], color=col, alpha=.18, lw=0)
            ax.set_title(f"{F.NICE.get(src, src)} day {day}", fontsize=9)
            ax.set_xlim(0, 2000); ax.grid(color="#eee"); ax.tick_params(labelsize=7)
            if j == 0: ax.set_ylabel(f"{F.TITLE[t]}\nfraction of cells", color=F.TCOL[t], fontsize=8, fontweight="bold")
            if i == len(types) - 1: ax.set_xlabel("Distance from margin (um)", fontsize=8)
            if i == 0 and j == 0: ax.legend(frameon=False, fontsize=7)
        axs[i, 0].set_ylim(0, top * 1.05 if top > 0 else 1)
    fig.suptitle("Fraction of cells at each distance from the tumour margin (0 = margin, right = interior); mean +/- SEM",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/{fname}.{e}", dpi=200)
    plt.close(fig)


def main(src):
    out = os.path.join(src, "d14_d21"); os.makedirs(out, exist_ok=True)
    df = pd.read_excel(f"{src}/model_vs_data_counts_and_margin.xlsx", sheet_name="per_slide_or_run")
    np.random.seed(0)
    counts(df, out)
    profiles(df, ["CD4", "Mature_CD8", "Exhaust_CD8"], out, "Radial_profiles_d14_d21")
    profiles(df, F.TYPES, out, "Radial_profiles_all_types_d14_d21")
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    main(sys.argv[1])
