#!/usr/bin/env python3
"""
model_vs_data_figs.py -- the model versions of the two figures from Das's Claude report, next to the same figures
computed from the RAW imaging data (independent check of the report):

  1. Cell counts per section, male vs female, for the 6 cell types (CD4, Tex_prog, Mature CD8, Exhausted CD8,
     AR+ Mature CD8, AR+ Exhausted CD8).  Data days 7/14/21, model days 14/21 (and 7/14 if day-7 runs have dumps).
  2. Radial density profiles: fraction of cells of a type at each distance from the tumour margin (100 um bins).
  3. Mean distance from the margin per type, male vs female (table + figure).

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias, conda env CD16_v2):
    python3 ../model_vs_data_figs.py zihai_data/Processed_Zihai_Data model_vs_data_out
    optional extra args: RUNS:startday:endday  (default runs_spatial21:14:21 and runs_d7cd4:7:14 if it has dumps)
Needs mif_spatial.py in the same folder as this script.  About 5-10 minutes.

Definitions (same as Das's report / Giuseppe's maps, no PD1):
  CD4 = CD3+CD8- (AR+ and AR-); Tex_prog = AR- TCF1+ Tim3- CD8; Mature = AR- TCF1- Tim3- CD8; Exhausted = AR- Tim3+ CD8;
  AR+ Mature = AR+ Tim3- CD8; AR+ Exhausted = AR+ Tim3+ CD8.
  Model: i13+i14, i2, i3, i4, i6, i7.
  Margin: tissue mask = 10 um grid of occupied positions (data: all non-glass cells; model: sites holding any cell),
  closed (3 iterations), holes filled, largest piece; distance from margin = distance to the mask edge (the model box
  edge also counts as an edge).
  Stats: Mann-Whitney U, uncorrected, as in Das's report.  Data n = mice; model n = runs from ONE starting slide per sex,
  so model p values are not shown.
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy import ndimage, stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mif_spatial import read_slide
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

TYPES = ["CD4", "Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust"]
TITLE = {"CD4": "CD4+ T", "Tex_prog": "Tex_prog", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhausted CD8+",
         "AR_Mature": "AR+ Mature CD8+", "AR_Exhaust": "AR+ Exhausted CD8+"}
TCOL = {"CD4": "#3b6fd8", "Tex_prog": "#c9a227", "Mature_CD8": "#2bb3c9", "Exhaust_CD8": "#e04848",
        "AR_Mature": "#2e9e4a", "AR_Exhaust": "#d6408f"}
MODEL_COLS = {"CD4": ["i13", "i14"], "Tex_prog": ["i2"], "Mature_CD8": ["i3"], "Exhaust_CD8": ["i4"],
              "AR_Mature": ["i6"], "AR_Exhaust": ["i7"]}
M_C, F_C = "#6f9cf0", "#e07aad"
BINS = np.arange(0, 2001, 100.0); CEN = (BINS[:-1] + BINS[1:]) / 2


# --------------------------------------------------------------------------------------------- margin geometry
def margin_distance(gi, gj, px):
    """gi, gj: integer grid indices of occupied positions; returns distance (um) of each point to the mask edge."""
    NX, NY = gi.max() + 3, gj.max() + 3
    m = np.zeros((NX, NY), bool); m[gi + 1, gj + 1] = True
    m = ndimage.binary_fill_holes(ndimage.binary_closing(m, iterations=3))
    lab, _ = ndimage.label(m); m = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    return ndimage.distance_transform_edt(m)[gi + 1, gj + 1] * px


def summarise(rec, dist_of, n_of):
    for t in TYPES:
        rec[f"{t}_n"] = n_of[t]
        d = dist_of[t]
        if len(d) >= 5:
            rec[f"{t}_mean_dist"] = d.mean()
            h, _ = np.histogram(d, BINS); h = h / len(d)
            for k, v in enumerate(h): rec[f"{t}_prof{k}"] = v
    return rec


# --------------------------------------------------------------------------------------------- data
def data_slide(f):
    name = os.path.basename(f)[:-4]; day, sx, _ = name.split("_")
    xy, T, cd3, cd8, pd1, tim, tcf, ar = read_slide(f)
    k = T != "glass"; xy, cd3, cd8, tim, tcf, ar = xy[k], cd3[k], cd8[k], tim[k], tcf[k], ar[k]
    c8 = cd3 & cd8
    types = {"CD4": cd3 & ~cd8, "Tex_prog": c8 & ~ar & tcf & ~tim, "Mature_CD8": c8 & ~ar & ~tcf & ~tim,
             "Exhaust_CD8": c8 & ~ar & tim, "AR_Mature": c8 & ar & ~tim, "AR_Exhaust": c8 & ar & tim}
    g = ((xy - xy.min(0)) // 10.0).astype(int)
    d = margin_distance(g[:, 0], g[:, 1], 10.0)
    rec = dict(source="data", id=name, day=int(day[1:]), sex="male" if sx == "M" else "female")
    return summarise(rec, {t: d[m] for t, m in types.items()}, {t: int(m.sum()) for t, m in types.items()})


# --------------------------------------------------------------------------------------------- model
def read_dump(p):
    cols, data, inv = None, [], False
    for line in open(p):
        s = line.split()
        if not s: continue
        if s[0] == "Values": inv = True; continue
        if cols is None and s[0] == "id": cols = [c for c in s if c != "values"]; continue
        if inv and cols and len(s) >= len(cols):
            try: data.append([float(x) for x in s[:len(cols)]])
            except ValueError: pass
    a = np.array(data); return {c: a[:, i] for i, c in enumerate(cols)}


def idx(p):
    try: return float(p.rsplit(".", 1)[1])
    except ValueError: return float("nan")


def model_snapshot(p, sex, run, day, src):
    d = read_dump(p)
    x, y = d["x"], d["y"]
    sx = np.diff(np.unique(x)); step = sx[sx > 0].min() if (sx > 0).any() else 1.0
    gi = np.rint((x - x.min()) / step).astype(int); gj = np.rint((y - y.min()) / step).astype(int)
    cnt = {t: sum(d[c] for c in MODEL_COLS[t] if c in d) for t in TYPES}
    occ = sum(d[c] for c in ("i1", "i2", "i3", "i4", "i6", "i7", "i13", "i14") if c in d) > 0
    dist = np.zeros(len(x)); dist[occ] = margin_distance(gi[occ], gj[occ], 10.0 * step)
    dist_of = {t: np.repeat(dist, cnt[t].astype(int)) for t in TYPES}
    rec = dict(source="model", id=f"{src}/{sex}/{run}", day=day, sex=sex,
               cancer=int(d["i1"].sum()) if "i1" in d else np.nan)
    return summarise(rec, dist_of, {t: int(cnt[t].sum()) for t in TYPES})


def model_rows(spec):
    runs, d0, d1 = spec.split(":"); d0, d1 = int(d0), int(d1); rows = []
    for sex in ("male", "female"):
        rds = sorted(glob.glob(os.path.join(runs, sex, "s*")))
        fsets = {rd: sorted(glob.glob(f"{rd}/dump.sp.*"), key=idx) for rd in rds}
        fsets = {rd: fs for rd, fs in fsets.items() if len(fs) >= 2}
        if not fsets: continue
        last = max(idx(fs[-1]) for fs in fsets.values())
        start_done = False
        for rd, fs in fsets.items():
            if idx(fs[-1]) < last: print(f"  skip unfinished run {rd}"); continue
            if not start_done:     # all runs of a sex start from the same slide: count the start once
                rows.append(model_snapshot(fs[0], sex, os.path.basename(rd), d0, runs)); start_done = True
            rows.append(model_snapshot(fs[-1], sex, os.path.basename(rd), d1, runs))
            print(f"  model {runs} {sex} {os.path.basename(rd)} done", flush=True)
    return rows


# --------------------------------------------------------------------------------------------- figures
def mwu(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def stars(p):
    return "" if not np.isfinite(p) or p >= 0.05 else ("***" if p < 0.001 else "**" if p < 0.01 else "*")


def bar_panel(ax, df, t, days, show_p):
    x = 0; ticks, labs = [], []
    for day in days:
        vals = {}
        for k, (sex, col) in enumerate((("male", M_C), ("female", F_C))):
            v = df[(df.day == day) & (df.sex == sex)][f"{t}_n"].dropna().values
            vals[sex] = v
            if len(v) == 0: continue
            pos = x + k * 0.8
            ax.bar(pos, v.mean(), 0.75, color=col, alpha=.85,
                   yerr=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else None, capsize=3, ecolor="#333")
            ax.scatter(pos + np.random.uniform(-.12, .12, len(v)), v, s=9, color="#1d3f9e" if sex == "male" else "#9e1d4f", zorder=3)
            ticks.append(pos); labs.append(f"d{day}")
        if show_p and len(vals["male"]) and len(vals["female"]):
            s = stars(mwu(vals["male"], vals["female"]))
            if s:
                top = max(vals["male"].max(), vals["female"].max())
                ax.text(x + .4, top * 1.05, s, ha="center", color="#a0103a", fontsize=11)
        x += 2.4
    ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=8)
    ax.set_title(TITLE[t], color=TCOL[t], fontsize=10, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#eee"); ax.set_axisbelow(True)


def fig_counts(df, src, days, out, fname, title):
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for ax, t in zip(axs.ravel(), TYPES):
        bar_panel(ax, df[df.source == src], t, days, show_p=(src == "data"))
        ax.set_ylabel("Cell count per section" if src == "data" else "Cell count (6 x 6 mm box)", fontsize=8)
    axs[1, 2].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=M_C), plt.Rectangle((0, 0), 1, 1, color=F_C)],
                     labels=["Male", "Female"], frameon=False, fontsize=8)
    fig.suptitle(title, fontsize=12, fontweight="bold"); fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/{fname}.{e}", dpi=200)
    plt.close(fig)


def fig_counts_combined(df, mdays, out):
    fig, axs = plt.subplots(2, 6, figsize=(22, 7.5), gridspec_kw=dict(width_ratios=[3, 2] * 3))
    for i, t in enumerate(TYPES):
        r, c = divmod(i, 3)
        a1, a2 = axs[r, 2 * c], axs[r, 2 * c + 1]
        bar_panel(a1, df[df.source == "data"], t, [7, 14, 21], True); a1.set_title(TITLE[t] + "  data", color=TCOL[t], fontsize=9, fontweight="bold")
        bar_panel(a2, df[df.source == "model"], t, mdays, False); a2.set_title("model", color=TCOL[t], fontsize=9, fontweight="bold")
    fig.suptitle("Cell counts, male vs female: imaging data (whole section) and model (6 x 6 mm box)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/Counts_6types_data_and_model.{e}", dpi=200)
    plt.close(fig)


def prof(df, t, day, sex):
    cols = [f"{t}_prof{k}" for k in range(len(CEN))]
    s = df[(df.day == day) & (df.sex == sex)]
    if not len(s) or cols[0] not in s: return None
    a = s[cols].dropna().values
    if not len(a): return None
    return a.mean(0), (a.std(0, ddof=1) / np.sqrt(len(a)) if len(a) > 1 else np.zeros(len(CEN)))


def fig_profiles(df, types, panels, out, fname):
    fig, axs = plt.subplots(len(types), len(panels), figsize=(3.4 * len(panels), 2.6 * len(types)), squeeze=False)
    for i, t in enumerate(types):
        for j, (src, day) in enumerate(panels):
            ax = axs[i, j]
            for sex, col in (("male", "#2f62d8"), ("female", "#e0408a")):
                r = prof(df[df.source == src], t, day, sex)
                if r is None: continue
                ax.plot(CEN, r[0], color=col, lw=1.6, label=sex.capitalize())
                ax.fill_between(CEN, r[0] - r[1], r[0] + r[1], color=col, alpha=.18, lw=0)
            ax.set_title(f"{'Data' if src == 'data' else 'Model'} day {day}", fontsize=9)
            ax.set_xlim(0, 2000); ax.grid(color="#eee"); ax.tick_params(labelsize=7)
            if j == 0: ax.set_ylabel(f"{TITLE[t]}\nfraction of cells", color=TCOL[t], fontsize=8, fontweight="bold")
            if i == len(types) - 1: ax.set_xlabel("Distance from margin (um)", fontsize=8)
            if i == 0 and j == 0: ax.legend(frameon=False, fontsize=7)
    fig.suptitle("Fraction of cells at each distance from the tumour margin (0 = margin, right = interior); mean +/- SEM",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/{fname}.{e}", dpi=200)
    plt.close(fig)


def fig_meandist(df, panels, out):
    fig, axs = plt.subplots(2, 3, figsize=(13, 7))
    for ax, t in zip(axs.ravel(), TYPES):
        x = 0; ticks, labs = [], []
        for src, day in panels:
            s = df[(df.source == src) & (df.day == day)]
            for k, (sex, col) in enumerate((("male", M_C), ("female", F_C))):
                v = s[s.sex == sex][f"{t}_mean_dist"].dropna().values if f"{t}_mean_dist" in s else []
                if len(v) == 0: continue
                ax.bar(x + .8 * k, np.mean(v), .75, color=col, alpha=.85, hatch="//" if src == "model" else None,
                       yerr=np.std(v, ddof=1) / np.sqrt(len(v)) if len(v) > 1 else None, capsize=3)
                ticks.append(x + .4); labs.append(f"{'D' if src == 'data' else 'M'} d{day}")
            x += 2.4
        ax.set_xticks(sorted(set(ticks))); ax.set_xticklabels([l for _, l in sorted(set(zip(ticks, labs)))], fontsize=7)
        ax.set_title(TITLE[t], color=TCOL[t], fontsize=10, fontweight="bold"); ax.set_ylabel("Mean distance from margin (um)", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Mean distance from the tumour margin (D = data, M = model, hatched); blue male, pink female", fontsize=11, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/Mean_distance_from_margin_data_and_model.{e}", dpi=200)
    plt.close(fig)


def stats_table(df):
    rows = []
    for (src, day), s in df.groupby(["source", "day"]):
        for t in TYPES:
            for met in ("n", "mean_dist"):
                c = f"{t}_{met}"
                if c not in s: continue
                m, f = s[s.sex == "male"][c].dropna(), s[s.sex == "female"][c].dropna()
                if not len(m) or not len(f): continue
                rows.append(dict(source=src, day=day, cell_type=TITLE[t], metric="count" if met == "n" else "mean distance from margin (um)",
                                 male_mean=m.mean(), female_mean=f.mean(), n_male=len(m), n_female=len(f),
                                 male_over_female=m.mean() / f.mean() if f.mean() else np.nan,
                                 p_MWU=mwu(m, f) if src == "data" else np.nan))
    return pd.DataFrame(rows)


def main(ddir, out, specs):
    os.makedirs(out, exist_ok=True)
    rows = []
    for f in sorted(glob.glob(os.path.join(ddir, "d*_*_*.csv"))):
        rows.append(data_slide(f)); print(f"  data {os.path.basename(f)} done", flush=True)
    for sp in specs:
        if os.path.isdir(sp.split(":")[0]): rows += model_rows(sp)
    df = pd.DataFrame(rows)
    mdays = sorted(df[df.source == "model"].day.unique().tolist())
    print("model days found:", mdays)
    fig_counts(df, "data", [7, 14, 21], out, "Counts_6types_DATA", "Cell counts per section, male vs female (raw imaging data)")
    if mdays:
        fig_counts(df, "model", mdays, out, "Counts_6types_MODEL", "Cell counts in the model, male vs female")
        fig_counts_combined(df, mdays, out)
    panels = [("data", 7), ("data", 14), ("data", 21)] + [("model", d) for d in mdays]
    fig_profiles(df, ["CD4", "Mature_CD8", "Exhaust_CD8"], panels, out, "Radial_profiles_data_and_model")
    fig_profiles(df, TYPES, panels, out, "Radial_profiles_all_types_data_and_model")
    fig_meandist(df, panels, out)
    st = stats_table(df)
    with pd.ExcelWriter(f"{out}/model_vs_data_counts_and_margin.xlsx") as xw:
        st.to_excel(xw, sheet_name="male_vs_female", index=False)
        df.to_excel(xw, sheet_name="per_slide_or_run", index=False)
        pd.DataFrame({"note": [
            "Data: one row per mouse section (raw Zenodo coordinates). Model: one row per run; the start day is the same slide for every run, counted once.",
            "Model counts are for the 6 x 6 mm simulation box; data counts are for the whole section.",
            "p_MWU: Mann-Whitney U, uncorrected, data only (model runs all start from one slide per sex, so p values are not meaningful).",
            "Distance from margin: 10 um grid mask, closed 3x, holes filled, largest piece; distance to the mask edge. Model box edge counts as an edge.",
            "Radial profile columns <type>_prof<k>: fraction of that type's cells with distance in [100k, 100k+100) um."]}).to_excel(xw, sheet_name="notes", index=False)
    st.to_csv(f"{out}/male_vs_female_stats.csv", index=False)
    print("\nKey numbers:\n" + st.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print("\nwrote figures + xlsx to", out)


if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    specs = sys.argv[3:] or ["runs_spatial21:14:21", "runs_d7cd4:7:14"]
    main(sys.argv[1], sys.argv[2], specs)
