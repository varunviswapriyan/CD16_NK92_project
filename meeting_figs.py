#!/usr/bin/env python3
"""
meeting_figs.py -- every figure asked for in the Dec 30 meeting, in one folder.

Run on the cluster with the conda environment active:
    source /gpfs0/scratch/miniforge3/24.11.2/etc/profile.d/conda.sh && conda activate CD16_v2
    python3 ~/CD16_NK92_project/meeting_figs.py

Everything goes to ~/CD16_NK92_project/meeting_figs_out/ and is also zipped as
~/CD16_NK92_project/meeting_figs_out.zip

FIGURE 4 (imaging data, from the raw CSV files)
  Fig4_Tumor_area.png              tumor area by day, no cancer-cell estimate, filled symbols
  Fig4_T_cell_counts.png           five CD8 subsets by day (no total CD8, no CD4), filled symbols
EXTENDED (imaging data)
  Ext_CD4_counts.png               CD4 by day
  Ext_Tumor_area_foldchange.png    tumor area relative to day 14
  Ext_T_cell_counts_foldchange.png T cell subsets relative to day 14
FIGURE 5 / EXTENDED 5 (model)
  Fig5_ARpos_CD8_data_vs_model.png AR+ CD8 T cells, imaging data next to model, day 14 and 21
  IFNg_bar_male_female.png         average free IFN-g per site at day 21, male next to female
  IFNg_bar_four_cases.png          the same for standard and IFNGR blocked
  Ext5A_Free_IFNg_linear.png       free IFN-g over time, four cases, linear scale only
  Ext5A_Free_IFNg_log.png          the same, log scale only
  Ext5A_Free_IFNg_linear_with_no_sequestration.png   four cases plus male with sequestration off
  numbers.txt                      every number behind the figures
"""
import os, sys, glob, csv, re, zipfile, traceback
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mp

HOME = os.environ.get("MF_HOME", os.path.expanduser("~/CD16_NK92_project"))
ROOT = os.path.join(HOME, "SPPARKS_Sex_Bias")
DATA = os.environ.get("MF_DATA", os.path.join(ROOT, "zihai_data", "Processed_Zihai_Data"))
OUT = os.path.join(HOME, "meeting_figs_out")
os.makedirs(OUT, exist_ok=True)

BLUE, PINK = "#1f4db8", "#b81f5b"
DBLUE, DPINK = "#12307a", "#7a123b"
GRID = "#eeeeee"
NSITES = 600 * 600                      # lattice sites; sum(d1) is summed over these
NOTES = []
WROTE = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    NOTES.append(s)


def save(fig, name):
    p = os.path.join(OUT, name)
    fig.savefig(p, dpi=300)
    plt.close(fig)
    WROTE.append(name)
    print("  wrote", name, flush=True)


def clean(ax):
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def sex_legend(fig, loc=(.995, .995)):
    fig.legend(handles=[mp.Patch(color=BLUE, alpha=.6, label="male"),
                        mp.Patch(color=PINK, alpha=.6, label="female")],
               loc="upper right", bbox_to_anchor=loc, frameon=False, fontsize=9)


# =====================================================================================
#  PART 1.  IMAGING DATA
# =====================================================================================
DAYS = [7, 14, 21]
BIN = 30.0
CD8_TYPES = ["Tex_prog", "Mature_CD8", "Exhaust_CD8", "AR_Mature", "AR_Exhaust"]
NICE = {"Tex_prog": "Tex_prog", "Mature_CD8": "Mature CD8+", "Exhaust_CD8": "Exhausted CD8+",
        "AR_Mature": "AR+ mature CD8+", "AR_Exhaust": "AR+ exhausted CD8+", "CD4": "CD4+",
        "area_mm2": "Tumor area"}
rows = []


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
    xy, T, cd3, cd8, tim, tcf, ar = read_slide(path)
    keep = T != "glass"
    xy, T, cd3, cd8, tim, tcf, ar = xy[keep], T[keep], cd3[keep], cd8[keep], tim[keep], tcf[keep], ar[keep]
    c8, c4 = cd3 & cd8, cd3 & ~cd8
    m = c8 & ~ar
    rec = {"Tex_prog": int((m & tcf & ~tim).sum()), "Mature_CD8": int((m & ~tcf & ~tim).sum()),
           "Exhaust_CD8": int((m & tim).sum()), "AR_Mature": int((c8 & ar & ~tim).sum()),
           "AR_Exhaust": int((c8 & ar & tim).sum()), "CD4": int(c4.sum()), "Total_CD8": int(c8.sum())}
    tum = T == "Tumor"
    cells = set(zip((xy[tum, 0] // BIN).astype(int), (xy[tum, 1] // BIN).astype(int)))
    rec["area_mm2"] = len(cells) * (BIN * BIN) * 1e-6
    return rec


def vals(day, sex, col):
    return np.array([r[col] for r in rows if r["day"] == day and r["sex"] == sex], float)


def mwu(a, b):
    from scipy import stats
    if len(a) < 2 or len(b) < 2: return float("nan")
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def stars(p):
    if p != p: return ""
    return "**" if p < 0.01 else ("*" if p < 0.05 else "")


def panel(ax, col, title, ylab, fold=False):
    base = {s: vals(14, s, col).mean() for s in ("male", "female")}
    top = 0; cent = {}
    for i, d in enumerate(DAYS):
        for k, (sex, c, dc) in enumerate((("male", BLUE, DBLUE), ("female", PINK, DPINK))):
            v = vals(d, sex, col)
            if fold:
                if base[sex] == 0 or not np.isfinite(base[sex]): continue
                v = v / base[sex]
            if not len(v): continue
            x = i + (k - .5) * .34
            cent[(d, sex)] = x
            mu = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
            ax.bar(x, mu, .3, color=c, alpha=.6, zorder=2)
            if se: ax.errorbar(x, mu, yerr=se, color="#333333", lw=1, capsize=3, zorder=4)
            ax.scatter(np.full(len(v), x) + np.linspace(-.07, .07, len(v)), v, s=17,
                       facecolors=dc, edgecolors="white", linewidths=.4, zorder=5)   # filled symbols
            top = max(top, mu + se, v.max())
    if top <= 0: top = 1.0
    pad = top * .06
    for i, d in enumerate(DAYS):                                   # black: male vs female
        s = stars(mwu(vals(d, "male", col), vals(d, "female", col)))
        if s:
            y = top + pad
            ax.plot([i - .17, i + .17], [y, y], color="#111111", lw=.9)
            ax.text(i, y + pad * .15, s, ha="center", va="bottom", fontsize=10, color="#111111")
    lvl = top + pad * 2.6
    for k, (sex, c) in enumerate((("male", BLUE), ("female", PINK))):   # coloured: across days
        for (d0, d1) in ((7, 14), (14, 21)):
            s = stars(mwu(vals(d0, sex, col), vals(d1, sex, col)))
            if not s: continue
            x0, x1 = cent.get((d0, sex)), cent.get((d1, sex))
            if x0 is None or x1 is None: continue
            y = lvl + k * pad * 1.4
            g = (x1 - x0) * .06
            ax.plot([x0 + g, x1 - g], [y, y], color=c, lw=1.1)
            ax.plot([x0 + g, x0 + g], [y - pad * .18, y], color=c, lw=1.1)
            ax.plot([x1 - g, x1 - g], [y - pad * .18, y], color=c, lw=1.1)
            ax.text((x0 + x1) / 2, y + pad * .12, s, ha="center", va="bottom", fontsize=9, color=c)
    if fold: ax.axhline(1.0, color="#999999", lw=.8, ls=":", zorder=1)
    ax.set_xticks(range(len(DAYS))); ax.set_xticklabels(["d%d" % d for d in DAYS])
    ax.set_title(title, fontsize=11); ax.set_ylabel(ylab, fontsize=9)
    ax.set_ylim(0, lvl + pad * 3.4)
    clean(ax)


def data_part():
    files = sorted(glob.glob(os.path.join(DATA, "d*_*_*.csv")))
    if not files:
        say("!! no imaging CSV files in", DATA, "-- data figures skipped"); return
    for p in files:
        name = os.path.basename(p)[:-4]
        day, sex, idx = name.split("_")
        rec = {"slide": name, "day": int(day[1:]), "sex": "male" if sex == "M" else "female"}
        rec.update(slide_values(p)); rows.append(rec)
    print("read", len(rows), "slides", flush=True)

    # Figure 4: tumor area only
    fig, ax = plt.subplots(figsize=(4.9, 4.5))
    panel(ax, "area_mm2", "Tumor area", "area (mm²)")
    sex_legend(fig); fig.tight_layout(rect=[0, 0, 1, .96]); save(fig, "Fig4_Tumor_area.png")

    # Figure 4: five CD8 subsets
    fig, axs = plt.subplots(1, 5, figsize=(20.5, 4.4))
    for ax, t in zip(axs, CD8_TYPES):
        panel(ax, t, NICE[t], "cells per section")
    sex_legend(fig); fig.tight_layout(rect=[0, 0, 1, .92]); save(fig, "Fig4_T_cell_counts.png")

    # Extended: CD4
    fig, ax = plt.subplots(figsize=(4.9, 4.5))
    panel(ax, "CD4", "CD4+", "cells per section")
    sex_legend(fig); fig.tight_layout(rect=[0, 0, 1, .96]); save(fig, "Ext_CD4_counts.png")

    # Extended: fold changes
    fig, ax = plt.subplots(figsize=(4.9, 4.5))
    panel(ax, "area_mm2", "Tumor area (relative to day 14)", "fold change", fold=True)
    sex_legend(fig); fig.tight_layout(rect=[0, 0, 1, .96]); save(fig, "Ext_Tumor_area_foldchange.png")

    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2))
    for ax, t in zip(axs.flat, CD8_TYPES + ["CD4"]):
        panel(ax, t, NICE[t], "fold change vs day 14", fold=True)
    sex_legend(fig); fig.tight_layout(rect=[0, 0, 1, .95]); save(fig, "Ext_T_cell_counts_foldchange.png")

    say("\nIMAGING DATA, means per section")
    for col in ["area_mm2"] + CD8_TYPES + ["CD4"]:
        for d in DAYS:
            a, b = vals(d, "male", col), vals(d, "female", col)
            say("  %-12s d%-2d  male %10.1f (n=%d)  female %10.1f (n=%d)  p=%.4f"
                % (col, d, a.mean(), len(a), b.mean(), len(b), mwu(a, b)))


# =====================================================================================
#  PART 2.  MODEL
# =====================================================================================
TGRID = np.linspace(14, 21, 141)


def read_log(f):
    hdr, rws = None, []
    for line in open(f, errors="ignore"):
        s = line.split()
        if not s: continue
        if "sum(i1)" in s:
            if rws: break
            hdr = s; continue
        if hdr is None: continue
        try: rws.append([float(x) for x in s])
        except ValueError:
            if rws: break
            continue
    if hdr is None or not rws: return None
    a = np.array([r for r in rws if len(r) == len(hdr)])
    return {k: a[:, i] for i, k in enumerate(hdr)} if a.size else None


def runs(pattern):
    out = []
    for f in sorted(glob.glob(pattern, recursive=True)):
        r = read_log(f)
        if r is None or "sum(d1)" not in r: continue
        t = r.get("Time", list(r.values())[0])
        if t[-1] < 1000: continue
        out.append(r)
    return out


def curve(rs, key="sum(d1)"):
    return np.array([np.interp(TGRID, 14 + r["Time"] / 144.0, r[key]) for r in rs])


def ifng_lines(cases, name, logy, title):
    fig, ax = plt.subplots(figsize=(6.0, 4.6))
    for lab, rs, col, ls in cases:
        if not rs: continue
        ax.plot(TGRID, curve(rs).mean(0), color=col, ls=ls, lw=2.4 if ls == ":" else 2, label=lab)
    if logy:
        ax.set_yscale("log")
        ax.set_ylim(bottom=1e4)
    ax.set_xlabel("Day"); ax.set_ylabel("total free IFN-γ")
    ax.grid(color=GRID, lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left" if not logy else "lower right")
    ax.set_title(title, fontsize=11)
    fig.tight_layout(); save(fig, name)


def bars(groups, name, ylabel, title, width=5.2):
    """groups: list of (label, colour, per-seed values)."""
    fig, ax = plt.subplots(figsize=(width, 4.6))
    top = max(np.max(v) for _, _, v in groups)
    for i, (lab, col, v) in enumerate(groups):
        mu = np.mean(v)
        ax.bar(i, mu, .6, color=col, alpha=.6, zorder=2)
        ax.scatter(np.full(len(v), i) + np.linspace(-.18, .18, len(v)), v, s=9,
                   facecolors=DBLUE if col == BLUE else DPINK, edgecolors="none", zorder=4)
        ax.text(i, mu + top * .03, ("%.1f" % mu) if mu < 100 else ("%.0f" % mu),
                ha="center", va="bottom", fontsize=10)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels([g[0] for g in groups], fontsize=9)
    ax.set_ylabel(ylabel); ax.set_ylim(0, top * 1.15)
    ax.set_title(title, fontsize=11); clean(ax)
    fig.tight_layout(); save(fig, name)


def model_ifng():
    P = os.path.join(ROOT, "runs_big")
    male = runs(os.path.join(P, "prod/male/s*/log.spparks"))
    female = runs(os.path.join(P, "prod/female/s*/log.spparks"))
    bmale = runs(os.path.join(P, "blockall/male/s*/log.spparks"))
    bfemale = runs(os.path.join(P, "blockall/female/s*/log.spparks"))
    noseq = runs(os.path.join(P, "prod/*noseq*/**/log.spparks"))
    say("\nMODEL runs found: male %d, female %d, male blocked %d, female blocked %d, male no sequestration %d"
        % (len(male), len(female), len(bmale), len(bfemale), len(noseq)))
    if not male or not female:
        say("!! standard runs not found under", P, "-- IFN-g figures skipped"); return None

    four = [("male, standard", male, BLUE, "-"), ("female, standard", female, PINK, "-"),
            ("male, IFNGR blocked", bmale, BLUE, "--"), ("female, IFNGR blocked", bfemale, PINK, "--")]
    ifng_lines(four, "Ext5A_Free_IFNg_linear.png", False, "Free IFN-γ over time")
    ifng_lines(four, "Ext5A_Free_IFNg_log.png", True, "Free IFN-γ over time (log scale)")
    if noseq:
        ifng_lines(four + [("male, sequestration off", noseq, BLUE, ":")],
                   "Ext5A_Free_IFNg_linear_with_no_sequestration.png", False, "Free IFN-γ over time")

    end = lambda rs: np.array([r["sum(d1)"][-1] for r in rs]) / NSITES
    bars([("male", BLUE, end(male)), ("female", PINK, end(female))],
         "IFNg_bar_male_female.png", "free IFN-γ per site (average over the section)",
         "Free IFN-γ at day 21", width=3.9)
    if bmale and bfemale:
        bars([("male\nstandard", BLUE, end(male)), ("male\nIFNGR blocked", BLUE, end(bmale)),
              ("female\nstandard", PINK, end(female)), ("female\nIFNGR blocked", PINK, end(bfemale))],
             "IFNg_bar_four_cases.png", "free IFN-γ per site (average over the section)",
             "Free IFN-γ at day 21", width=6.2)

    say("\nFREE IFN-g AT DAY 21   (total over the lattice, and per site = total / %d)" % NSITES)
    for lab, rs in [("male standard", male), ("female standard", female), ("male IFNGR blocked", bmale),
                    ("female IFNGR blocked", bfemale), ("male sequestration off", noseq)]:
        if rs:
            tot = np.mean([r["sum(d1)"][-1] for r in rs])
            fold = np.mean([r["sum(i1)"][-1] / r["sum(i1)"][0] for r in rs])
            say("  %-24s total %.4g   per site %8.2f   cancer fold change %.2f   n=%d"
                % (lab, tot, tot / NSITES, fold, len(rs)))
    m = np.mean([r["sum(d1)"][-1] for r in male]); f = np.mean([r["sum(d1)"][-1] for r in female])
    say("  female / male = %.1f" % (f / m))
    if noseq:
        n = np.mean([r["sum(d1)"][-1] for r in noseq])
        say("  male sequestration off / male standard   = %.1f   (how much the sequestration removes)" % (n / m))
        say("  male sequestration off / female standard = %.2f   (male production relative to female, feedback on)" % (n / f))
    if bmale and bfemale:
        bm = np.mean([r["sum(d1)"][-1] for r in bmale]); bf = np.mean([r["sum(d1)"][-1] for r in bfemale])
        say("  male blocked / female blocked            = %.2f   (male production relative to female, feedback off)" % (bm / bf))
    return male, female


def model_vs_data(mf):
    if mf is None or not rows:
        say("!! AR+ data-vs-model figure skipped (needs both the data and the standard runs)"); return
    male, female = mf
    need = ("sum(i6)", "sum(i7)")
    if not all(k in male[0] for k in need):
        say("!! log files have no sum(i6)/sum(i7) columns -- AR+ data-vs-model figure skipped"); return
    arp = lambda r, i: r["sum(i5)"][i] + r["sum(i6)"][i] + r["sum(i7)"][i] if "sum(i5)" in r else r["sum(i6)"][i] + r["sum(i7)"][i]
    model = {("male", 14): [arp(r, 0) for r in male], ("male", 21): [arp(r, -1) for r in male],
             ("female", 14): [arp(r, 0) for r in female], ("female", 21): [arp(r, -1) for r in female]}
    data = {(s, d): vals(d, s, "AR_Mature") + vals(d, s, "AR_Exhaust") for s in ("male", "female") for d in (14, 21)}

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    top = max(max(np.max(v) for v in data.values() if len(v)), max(np.max(v) for v in model.values()))
    xs = {("data", 14): 0, ("data", 21): 1, ("model", 14): 2.3, ("model", 21): 3.3}
    for (src, d), x0 in xs.items():
        for k, (sex, c, dc) in enumerate((("male", BLUE, DBLUE), ("female", PINK, DPINK))):
            v = np.asarray(data[(sex, d)] if src == "data" else model[(sex, d)], float)
            if not len(v): continue
            x = x0 + (k - .5) * .36
            mu = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0
            ax.bar(x, mu, .32, color=c, alpha=.6, zorder=2)
            if se and src == "data": ax.errorbar(x, mu, yerr=se, color="#333333", lw=1, capsize=3, zorder=4)
            ax.scatter(np.full(len(v), x) + np.linspace(-.08, .08, len(v)), v, s=11 if src == "data" else 5,
                       facecolors=dc, edgecolors="none", zorder=5)
    ax.axvline(1.65, color="#aaaaaa", lw=1)
    ax.text(.5, top * 1.1, "Imaging data", ha="center", fontsize=10, fontweight="bold")
    ax.text(2.8, top * 1.1, "Model", ha="center", fontsize=10, fontweight="bold")
    ax.set_xticks(list(xs.values())); ax.set_xticklabels(["day 14", "day 21", "day 14", "day 21"])
    ax.set_ylabel("AR+ CD8 T cells"); ax.set_ylim(0, top * 1.2)
    ax.set_title("AR+ CD8 T cells", fontsize=11)
    ax.set_xlim(-.6, 3.9)
    clean(ax); sex_legend(fig, (.99, .93)); fig.tight_layout(); save(fig, "Fig5_ARpos_CD8_data_vs_model.png")

    say("\nAR+ CD8 T CELLS (mature + exhausted)")
    for s in ("male", "female"):
        for d in (14, 21):
            say("  %-6s day %d   data %7.0f (n=%d)   model %7.0f (n=%d)"
                % (s, d, np.mean(data[(s, d)]) if len(data[(s, d)]) else float("nan"), len(data[(s, d)]),
                   np.mean(model[(s, d)]), len(model[(s, d)])))


# =====================================================================================
def step(fn, *a):
    try:
        return fn(*a)
    except Exception:
        say("!! %s failed:" % fn.__name__)
        say(traceback.format_exc())
        return None


step(data_part)
mf = step(model_ifng)
step(model_vs_data, mf)

with open(os.path.join(OUT, "numbers.txt"), "w") as fh:
    fh.write("\n".join(NOTES) + "\n")
WROTE.append("numbers.txt")

zp = os.path.join(HOME, "meeting_figs_out.zip")
with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
    for n in WROTE:
        z.write(os.path.join(OUT, n), os.path.join("meeting_figs_out", n))

print("\n%d files in %s" % (len(WROTE), OUT))
print("zip:", zp)
