#!/usr/bin/env python3
"""
model_clustering.py -- the MODEL counterpart of the spatial clustering calculations in Das's Claude report
(Clark-Evans R and nearest-neighbour distances between cell types), computed on the model snapshots and put
next to the same metrics computed from the raw imaging data.

This is the deliverable Das asked for on Dec 16: "please send us the modeling counterpart of those calculations,
the spatial [clustering] ones".

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias, conda env CD16_v2):
    nohup python3 ../model_clustering.py zihai_data/Processed_Zihai_Data model_clustering_out > mc.log 2>&1 &
    tail -f mc.log
Optional extra args: RUNS:startday:endday  (default runs_spatial21:14:21)
Needs mif_spatial.py in the same folder as this script. About 10-20 minutes.

Metrics (identical definitions for data and model, as in das_raw_check.py / Das's report):
  Clark-Evans R = mean nearest-neighbour distance within a cell type / (0.5 / sqrt(n / mask area)).
                  R < 1 clustered, R = 1 random, R > 1 regular.
  nn_A_B        = mean distance from each cell of type A to the nearest cell of type B.
  Tissue mask   = 10 um grid of occupied positions, closed (3 iterations), holes filled, largest piece.

Two honest caveats, both handled here:
  1. Model cells sit on a 10 um lattice and several cells can share a site, while imaging coordinates are
     continuous. Stacked cells would give nearest-neighbour distance 0 and break Clark-Evans R, so cells at the
     same site are given a deterministic random offset inside their 10 um site (seeded, so results reproduce).
  2. Because the lattice quantises position, the data metrics are ALSO recomputed with coordinates snapped to the
     same 10 um grid (source "data_snapped"). Compare model against data_snapped for a like-for-like reading, and
     against data for the real tissue values.
Model runs all start from one slide per sex, so model p values are not computed (the runs are not independent mice).
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy import ndimage, stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mif_spatial import read_slide
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

PX = 10.0
TYPES = ["CD4", "Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust"]
TITLE = {"CD4": "CD4+ T", "Tex_prog": "TCF1+ CD8+", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhausted CD8+",
         "AR_Mature": "AR+ Mature CD8+", "AR_Exhaust": "AR+ Exhausted CD8+"}
TCOL = {"CD4": "#3b6fd8", "Tex_prog": "#c9a227", "Mature_CD8": "#2bb3c9", "Exhaust_CD8": "#e04848",
        "AR_Mature": "#2e9e4a", "AR_Exhaust": "#d6408f"}
MODEL_COLS = {"CD4": ["i13", "i14"], "Tex_prog": ["i2"], "Mature_CD8": ["i3"], "Exhaust_CD8": ["i4"],
              "AR_Mature": ["i6"], "AR_Exhaust": ["i7"]}
PAIRS = [("CD4", "Exhaust_CD8"), ("Mature_CD8", "Exhaust_CD8"), ("Mature_CD8", "AR_Exhaust"),
         ("Tex_prog", "Exhaust_CD8"), ("Tex_prog", "Mature_CD8")]
M_C, F_C = "#6f9cf0", "#e07aad"


# --------------------------------------------------------------------------------- shared metric computation
def metrics(rec, xy_of, occ_xy):
    """xy_of: {type: (n,2) coordinates}. occ_xy: coordinates of every occupied position (for the tissue mask)."""
    g = ((occ_xy - occ_xy.min(0)) // PX).astype(int)
    NX, NY = g.max(0) + 3
    m = np.zeros((NX, NY), bool); m[g[:, 0] + 1, g[:, 1] + 1] = True
    m = ndimage.binary_fill_holes(ndimage.binary_closing(m, iterations=3))
    lab, _ = ndimage.label(m); m = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    dt = ndimage.distance_transform_edt(m) * PX
    area = m.sum() * PX * PX
    rec["mask_area_mm2"] = area / 1e6
    org = occ_xy.min(0)
    for t, p in xy_of.items():
        n = len(p); rec[f"{t}_n"] = n
        if n < 5: continue
        gi = np.clip(((p - org) // PX).astype(int) + 1, 0, [NX - 1, NY - 1])
        d = dt[gi[:, 0], gi[:, 1]]
        rec[f"{t}_mean_dist"] = d.mean()
        rec[f"{t}_peri_frac"] = float((d < 500).mean())
        nnd, _ = cKDTree(p).query(p, k=2)
        rec[f"{t}_CE_R"] = nnd[:, 1].mean() / (0.5 / np.sqrt(n / area))
    for a, b in PAIRS:
        if len(xy_of.get(a, [])) >= 5 and len(xy_of.get(b, [])) >= 1:
            rec[f"nn_{a}_{b}"] = cKDTree(xy_of[b]).query(xy_of[a])[0].mean()
    return rec


# --------------------------------------------------------------------------------- data
def data_slide(f, snap=False):
    name = os.path.basename(f)[:-4]; day, sx, _ = name.split("_")
    xy, T, cd3, cd8, pd1, tim, tcf, ar = read_slide(f)
    k = T != "glass"; xy, cd3, cd8, tim, tcf, ar = xy[k], cd3[k], cd8[k], tim[k], tcf[k], ar[k]
    if snap:   # snap to the model's 10 um lattice, then jitter inside the site exactly as the model points are
        rng = np.random.default_rng(abs(hash(name)) % (2 ** 32))
        xy = (np.floor(xy / PX) + 0.5) * PX + rng.uniform(-PX / 2, PX / 2, xy.shape)
    c8 = cd3 & cd8
    msk = {"CD4": cd3 & ~cd8, "Tex_prog": c8 & ~ar & tcf & ~tim, "Mature_CD8": c8 & ~ar & ~tcf & ~tim,
           "Exhaust_CD8": c8 & ~ar & tim, "AR_Mature": c8 & ar & ~tim, "AR_Exhaust": c8 & ar & tim}
    rec = dict(source="data_snapped" if snap else "data", id=name, day=int(day[1:]),
               sex="male" if sx == "M" else "female")
    return metrics(rec, {t: xy[b] for t, b in msk.items()}, xy)


# --------------------------------------------------------------------------------- model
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


def model_snapshot(p, sex, run, day, runs):
    d = read_dump(p)
    x, y = d["x"], d["y"]
    sx = np.diff(np.unique(x)); step = sx[sx > 0].min() if (sx > 0).any() else 1.0
    xm, ym = x * (PX / step), y * (PX / step)                      # lattice units -> um, 10 um per site
    rng = np.random.default_rng(abs(hash(f"{runs}/{sex}/{run}/{day}")) % (2 ** 32))
    xy_of = {}
    for t in TYPES:
        c = sum(d[c_] for c_ in MODEL_COLS[t] if c_ in d).astype(int)
        k = c > 0
        if not k.any(): xy_of[t] = np.empty((0, 2)); continue
        px = np.repeat(xm[k], c[k]); py = np.repeat(ym[k], c[k])   # stacked cells share a site
        j = rng.uniform(-PX / 2, PX / 2, (len(px), 2))             # spread them inside their 10 um site
        xy_of[t] = np.column_stack([px + j[:, 0], py + j[:, 1]])
    occ = sum(d[c_] for c_ in ("i1", "i2", "i3", "i4", "i6", "i7", "i13", "i14") if c_ in d) > 0
    rec = dict(source="model", id=f"{runs}/{sex}/{run}", day=day, sex=sex)
    return metrics(rec, xy_of, np.column_stack([xm[occ], ym[occ]]))


def model_rows(spec):
    runs, d0, d1 = spec.split(":"); d0, d1 = int(d0), int(d1); rows = []
    for sex in ("male", "female"):
        fsets = {rd: sorted(glob.glob(f"{rd}/dump.sp.*"), key=idx) for rd in sorted(glob.glob(os.path.join(runs, sex, "s*")))}
        fsets = {rd: fs for rd, fs in fsets.items() if len(fs) >= 2}
        if not fsets: continue
        last = max(idx(fs[-1]) for fs in fsets.values())
        start_done = False
        for rd, fs in fsets.items():
            if idx(fs[-1]) < last: print(f"  skip unfinished run {rd}", flush=True); continue
            if not start_done:     # every run of a sex starts from the same slide: count the start once
                rows.append(model_snapshot(fs[0], sex, os.path.basename(rd), d0, runs)); start_done = True
            rows.append(model_snapshot(fs[-1], sex, os.path.basename(rd), d1, runs))
            print(f"  model {runs} {sex} {os.path.basename(rd)} done", flush=True)
    return rows


# --------------------------------------------------------------------------------- output
def mwu(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def table(df):
    cols = [f"{t}_CE_R" for t in TYPES] + [f"nn_{a}_{b}" for a, b in PAIRS] + [f"{t}_mean_dist" for t in TYPES]
    rows = []
    for (src, day), s in df.groupby(["source", "day"]):
        for c in cols:
            if c not in s: continue
            m, f = s[s.sex == "male"][c].dropna(), s[s.sex == "female"][c].dropna()
            if not len(m) or not len(f): continue
            rows.append(dict(source=src, day=day, metric=c, male_mean=m.mean(), female_mean=f.mean(),
                             n_male=len(m), n_female=len(f),
                             male_over_female=m.mean() / f.mean() if f.mean() else np.nan,
                             p_MWU=mwu(m, f) if src == "data" else np.nan))
    return pd.DataFrame(rows)


def panel(ax, df, col, days, title, ylab, hline=None):
    x = 0; ticks, labs = [], []
    for src in ("data", "data_snapped", "model"):
        for day in days:
            s = df[(df.source == src) & (df.day == day)]
            if col not in s or not len(s): continue
            got = False
            for k, (sex, c) in enumerate((("male", M_C), ("female", F_C))):
                v = s[s.sex == sex][col].dropna().values
                if len(v) == 0: continue
                ax.bar(x + .8 * k, v.mean(), .75, color=c, alpha=.85, hatch="//" if src == "model" else ("xx" if src == "data_snapped" else None),
                       yerr=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else None, capsize=3, ecolor="#333")
                ax.scatter(x + .8 * k + np.random.uniform(-.12, .12, len(v)), v, s=8,
                           color="#1d3f9e" if sex == "male" else "#9e1d4f", zorder=3)
                got = True
            if got:
                ticks.append(x + .4); labs.append(f"{ {'data':'D','data_snapped':'Ds','model':'M'}[src] } d{day}")
                x += 2.4
    if hline is not None: ax.axhline(hline, color="#666", lw=.9, ls="--")
    ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=7)
    ax.set_title(title, fontsize=9.5, fontweight="bold"); ax.set_ylabel(ylab, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#eee"); ax.set_axisbelow(True)


def figures(df, days, out):
    np.random.seed(0)
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    for ax, t in zip(axs.ravel(), TYPES):
        panel(ax, df, f"{t}_CE_R", days, TITLE[t], "Clark-Evans R", hline=1.0)
    axs[0, 0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=M_C), plt.Rectangle((0, 0), 1, 1, color=F_C)],
                     labels=["Male", "Female"], frameon=False, fontsize=8)
    fig.suptitle("Clark-Evans R (local clustering; R < 1 = clustered, dashed line = random).  "
                 "D = imaging data, Ds = data snapped to the model's 10 um lattice, M = model (hatched)",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/Clark_Evans_data_and_model.{e}", dpi=200)
    plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    for ax, (a, b) in zip(axs.ravel(), PAIRS):
        panel(ax, df, f"nn_{a}_{b}", days, f"{TITLE[a]} to nearest\n{TITLE[b]}", "Mean NN distance (um)")
    axs.ravel()[-1].axis("off")
    axs.ravel()[-1].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=M_C), plt.Rectangle((0, 0), 1, 1, color=F_C)],
                           labels=["Male", "Female"], frameon=False, fontsize=9, loc="center")
    fig.suptitle("Nearest-neighbour distance between cell types.  "
                 "D = imaging data, Ds = data snapped to the model's 10 um lattice, M = model (hatched)",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    for e in ("png", "pdf"): fig.savefig(f"{out}/NN_distances_data_and_model.{e}", dpi=200)
    plt.close(fig)


def main(ddir, out, specs):
    os.makedirs(out, exist_ok=True)
    rows = []
    for f in sorted(glob.glob(os.path.join(ddir, "d*_*_*.csv"))):
        rows.append(data_slide(f, snap=False))
        rows.append(data_slide(f, snap=True))
        print(f"  data {os.path.basename(f)} done", flush=True)
    for sp in specs:
        if os.path.isdir(sp.split(":")[0]): rows += model_rows(sp)
        else: print(f"  !! {sp.split(':')[0]} not found, skipped", flush=True)
    df = pd.DataFrame(rows)
    days = sorted(df[df.source == "model"].day.unique().tolist()) or [14, 21]
    print("model days found:", days)
    figures(df, days, out)
    st = table(df)
    with pd.ExcelWriter(f"{out}/model_clustering_vs_data.xlsx") as xw:
        st.to_excel(xw, sheet_name="male_vs_female", index=False)
        df.to_excel(xw, sheet_name="per_slide_or_run", index=False)
        pd.DataFrame({"note": [
            "Clark-Evans R = mean within-type nearest-neighbour distance / (0.5 / sqrt(n / mask area)). R < 1 clustered, 1 random, > 1 regular.",
            "nn_A_B = mean distance from each cell of type A to the nearest cell of type B.",
            "Tissue mask = 10 um grid of occupied positions, closed 3x, holes filled, largest piece. Same for data and model.",
            "Model cells sit on a 10 um lattice and can share a site; cells at one site are given a seeded random offset inside their site so nearest-neighbour distances are not 0.",
            "source 'data_snapped' = the imaging data with coordinates snapped to the same 10 um lattice and jittered the same way. Compare the model against data_snapped for a like-for-like reading, and against 'data' for the real tissue values.",
            "p_MWU: Mann-Whitney U, uncorrected, data only. Model runs all start from one slide per sex, so model runs are not independent mice and p values are not computed.",
            "Model day 14 is the initial condition (one slide per sex), not a prediction. Model day 21 is the prediction.",
            "Tex_prog here is TCF1+ Tim3- AR- CD8; PD1 is not used, so it is progenitor CD8, not progenitor exhausted."]}
        ).to_excel(xw, sheet_name="notes", index=False)
    st.to_csv(f"{out}/model_clustering_vs_data.csv", index=False)

    key = st[st.metric.str.contains("CE_R|^nn_", regex=True)]
    print("\n=== Clark-Evans R and nearest-neighbour distances ===")
    print(key.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print("\nwrote figures + xlsx to", out)


if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:] or ["runs_spatial21:14:21"])
