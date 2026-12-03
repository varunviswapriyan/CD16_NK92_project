#!/usr/bin/env python3
"""
model_cd8_check.py -- the CD8 checks Das asked for (Dec 2 meeting), from the day 14 -> 21 simulations.

1. Total CD8 and each CD8 subtype over time, male vs female (mean over runs), from the SPPARKS logs:
   value at day 14, the lowest point (and when), value at day 21.
   -> OUT/model_cd8_totals.csv, OUT/Total_CD8_model_d14_d21.png (+ .pdf), OUT/CD8_subtypes_model_d14_d21.png
2. Where the CD8 cells are over time: the tumour periphery and core are fixed from the day 14 starting state with
   Giuseppe's rule (convex hull of all T cells, shrunk 0.5 mm toward its centre), and CD8 cells are counted in
   the core, the periphery and outside the hull at every saved snapshot.
   -> OUT/model_cd8_regions.csv, OUT/CD8_regions_model_d14_d21.png
3. Data figure for the paper: total CD8 count per mouse at days 7, 14, 21, male vs female (like the tumour-area plot),
   from OUT/data_per_slide.csv written by mif_spatial.py.  -> OUT/CD8_counts_data_d7_d14_d21.png

Usage (from ~/CD16_NK92_project/SPPARKS_Sex_Bias):
    python3 ../model_cd8_check.py runs_big/prod runs_spatial21 spatial_out
"""
import sys, os, glob, csv
import numpy as np
from scipy.spatial import ConvexHull
from matplotlib.path import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

COL = {"male": "#1f4db8", "female": "#c0143c"}
SUB = {"AR- progenitor": ["sum(i2)"], "AR- mature": ["sum(i3)"], "AR- exhausted": ["sum(i4)"],
       "AR+ mature": ["sum(i6)"], "AR+ exhausted": ["sum(i7)"]}
CD8 = ["sum(i2)", "sum(i3)", "sum(i4)", "sum(i6)", "sum(i7)"]
SHRINK_UM, SITE_UM, T_PER_DAY = 500.0, 10.0, 1008.0 / 7.0


def read_log(p):
    h, rows = None, []
    for line in open(p):
        s = line.split()
        if s and s[0] == "Time": h = s; continue
        if h and len(s) == len(h):
            try: rows.append([float(v) for v in s])
            except ValueError: pass
    if not rows: return None
    a = np.array(rows); return {k: a[:, i] for i, k in enumerate(h)}


def totals(prod, out):
    res, rows = {}, []
    for sex in ("male", "female"):
        L = [d for d in (read_log(p) for p in sorted(glob.glob(f"{prod}/{sex}/s*/log.spparks"))) if d is not None]
        if not L: print(f"  no logs for {sex}"); continue
        n = min(len(d["Time"]) for d in L)
        day = 14 + L[0]["Time"][:n] / T_PER_DAY
        series = {"total CD8": np.mean([sum(d[k][:n] for k in CD8) for d in L], 0)}
        for name, ks in SUB.items(): series[name] = np.mean([sum(d[k][:n] for k in ks) for d in L], 0)
        res[sex] = (day, series, len(L))
        for name, v in series.items():
            i = int(np.argmin(v))
            rows.append(dict(sex=sex, runs=len(L), cells=name, day14=round(v[0]), lowest=round(v[i]), lowest_day=round(day[i], 2),
                             day21=round(v[-1]), ratio_21_14=round(v[-1] / v[0], 3) if v[0] else ""))
    with open(f"{out}/model_cd8_totals.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\nModel CD8 numbers (mean over runs):")
    for r in rows: print(f"  {r['sex']:6s} {r['cells']:14s} day14 {r['day14']:6d}  lowest {r['lowest']:6d} (day {r['lowest_day']})  day21 {r['day21']:6d}  21/14 {r['ratio_21_14']}")
    # total CD8, one line per sex, no run counts in the legend
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    for sex, (day, s, _) in res.items(): ax.plot(day, s["total CD8"], color=COL[sex], lw=2.2, label=sex)
    ax.set_xlabel("Day"); ax.set_ylabel("Total CD8+ T cells"); ax.set_title("Total CD8 T cells in the model")
    ax.set_xticks(range(14, 22)); ax.grid(True, color="#e6e6e6", lw=.6); ax.legend(frameon=False)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{out}/Total_CD8_model_d14_d21.png", dpi=200); fig.savefig(f"{out}/Total_CD8_model_d14_d21.pdf"); plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
    for ax, sex in zip(axs, ("male", "female")):
        if sex not in res: continue
        day, s, _ = res[sex]
        for name, v in s.items(): ax.plot(day, v, "--" if name == "total CD8" else "-", color="k" if name == "total CD8" else None, lw=2, label=name)
        ax.set_title(f"CD8 subtypes in the model, {sex}"); ax.set_xlabel("Day"); ax.set_ylabel("cells"); ax.set_xticks(range(14, 22))
        ax.grid(True, color="#e6e6e6", lw=.6); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f"{out}/CD8_subtypes_model_d14_d21.png", dpi=200); plt.close(fig)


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


def tdump(p):
    try: return float(p.rsplit(".", 1)[1])
    except ValueError: return float("nan")


def regions_from_start(d):
    """Giuseppe's periphery/core from the day 14 T cells, as polygons in lattice units."""
    tcols = [c for c in ("i2", "i3", "i4", "i6", "i7", "i13", "i14") if c in d]
    has_t = sum(d[c] for c in tcols) > 0
    pts = np.column_stack([d["x"][has_t], d["y"][has_t]]) + 0.5
    hull = pts[ConvexHull(pts).vertices]
    xs, ys = hull[:, 0], hull[:, 1]; xs1, ys1 = np.roll(xs, -1), np.roll(ys, -1)
    cr = xs * ys1 - xs1 * ys; A = cr.sum() / 2
    c = np.array([((xs + xs1) * cr).sum() / (6 * A), ((ys + ys1) * cr).sum() / (6 * A)])
    s = max(1 - (SHRINK_UM / SITE_UM) / np.linalg.norm(hull - c, axis=1).min(), 0.0)
    return Path(hull), Path(c + s * (hull - c))


def regions(spatial, out):
    rows = []
    for sex in ("male", "female"):
        for rd in sorted(glob.glob(f"{spatial}/{sex}/s*")):
            fs = sorted(glob.glob(f"{rd}/dump.sp.*"), key=tdump)
            if len(fs) < 2: continue
            outer = inner = None
            for f in fs:
                d = read_dump(f)
                if outer is None: outer, inner = regions_from_start(d)
                P = np.column_stack([d["x"], d["y"]]) + 0.5
                ino = outer.contains_points(P); ini = inner.contains_points(P)
                cd8 = sum(d[c] for c in ("i2", "i3", "i4", "i6", "i7") if c in d)
                rows.append(dict(sex=sex, run=os.path.basename(rd), day=round(14 + tdump(f) / T_PER_DAY, 2),
                                 core=int(cd8[ini].sum()), periphery=int(cd8[ino & ~ini].sum()), outside=int(cd8[~ino].sum()),
                                 cancer=int(d["i1"].sum()) if "i1" in d else ""))
            print(f"  regions {sex} {os.path.basename(rd)}: {len(fs)} snapshots", flush=True)
    if not rows: print("  no dumps found for the region analysis"); return
    with open(f"{out}/model_cd8_regions.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\nModel CD8 by region (fixed day-14 core/periphery), mean over runs:")
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=False)
    for sex in ("male", "female"):
        R = [r for r in rows if r["sex"] == sex]
        days = sorted({r["day"] for r in R})
        for ax, reg in zip(axs, ("core", "periphery", "outside")):
            m = [np.mean([r[reg] for r in R if r["day"] == dd]) for dd in days]
            ax.plot(days, m, "o-", color=COL[sex], lw=2, label=sex); ax.set_title(f"CD8 in the {reg}" + (" (beyond the day 14 hull)" if reg == "outside" else ""))
            ax.set_xlabel("Day"); ax.set_ylabel("CD8 cells"); ax.grid(True, color="#e6e6e6", lw=.6)
            print(f"  {sex:6s} {reg:9s} " + "  ".join(f"d{dd:g} {v:6.0f}" for dd, v in zip(days, m)))
    axs[0].legend(frameon=False); fig.tight_layout(); fig.savefig(f"{out}/CD8_regions_model_d14_d21.png", dpi=200); plt.close(fig)


def data_figure(out):
    p = f"{out}/data_per_slide.csv"
    if not os.path.exists(p): print("  (no data_per_slide.csv yet; run mif_spatial.py data first)"); return
    R = list(csv.DictReader(open(p)))
    fig, ax = plt.subplots(figsize=(5.6, 4.4))
    for j, sex in enumerate(("male", "female")):
        means = []
        for i, day in enumerate((7, 14, 21)):
            v = [float(r["count CD8"]) for r in R if int(float(r["day"])) == day and r["sex"] == sex]
            x = i + (j - .5) * .25
            ax.scatter(np.full(len(v), x), v, s=16, color=COL[sex], alpha=.6)
            ax.errorbar(x, np.mean(v), yerr=np.std(v, ddof=1) / np.sqrt(len(v)), fmt="s", color=COL[sex], ms=6, capsize=3,
                        label=sex if i == 0 else None)
            means.append(np.mean(v))
        ax.plot([i + (j - .5) * .25 for i in range(3)], means, color=COL[sex], lw=1.2, alpha=.7)
    ax.set_xticks(range(3)); ax.set_xticklabels(["day 7", "day 14", "day 21"]); ax.set_ylabel("CD8+ T cells per slide")
    ax.set_title("CD8 T cell numbers in the mIF data"); ax.legend(frameon=False); ax.grid(True, axis="y", color="#e6e6e6", lw=.6)
    fig.tight_layout(); fig.savefig(f"{out}/CD8_counts_data_d7_d14_d21.png", dpi=200); fig.savefig(f"{out}/CD8_counts_data_d7_d14_d21.pdf"); plt.close(fig)
    print(f"  wrote {out}/CD8_counts_data_d7_d14_d21.png")


if __name__ == "__main__":
    prod, spatial, out = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out, exist_ok=True)
    totals(prod, out); regions(spatial, out); data_figure(out)
