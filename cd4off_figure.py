#!/usr/bin/env python3
"""
cd4off_figure.py -- tumor growth with CD4+ T cells removed (SI item).

Run on the cluster (conda env CD16_v2 active):
    python3 ~/CD16_NK92_project/cd4off_figure.py

Writes ~/CD16_NK92_project/cd4off_out/
    Fold_change_CD4_removed.png   cancer fold change: male and female, with and without CD4
    Free_IFNg_CD4_removed.png     total free IFN-gamma for the same four cases
    cd4off.csv
"""
import os, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HOME = os.path.expanduser("~/CD16_NK92_project")
ROOT = os.path.join(HOME, "SPPARKS_Sex_Bias")
OUT = os.path.join(HOME, "cd4off_out")
os.makedirs(OUT, exist_ok=True)

BLUE, PINK, GRID = "#1f4db8", "#b81f5b", "#eeeeee"
DAYS = np.linspace(14, 21, 141)

CASES = [("male, standard",      "runs_big/prod/male",            BLUE, "-"),
         ("female, standard",    "runs_big/prod/female",          PINK, "-"),
         ("male, CD4 removed",   "runs_big/cd4off/male_nocd4",    BLUE, ":"),
         ("female, CD4 removed", "runs_big/cd4off/female_nocd4",  PINK, ":")]


def read_log(f):
    hdr, rows = None, []
    for line in open(f, errors="ignore"):
        s = line.split()
        if not s: continue
        if "sum(i1)" in s:
            if rows: break
            hdr = s; continue
        if hdr is None: continue
        try: rows.append([float(x) for x in s])
        except ValueError:
            if rows: break
            continue
    if hdr is None or not rows: return None
    a = np.array([r for r in rows if len(r) == len(hdr)])
    return {k: a[:, i] for i, k in enumerate(hdr)} if a.size else None


def group(d):
    ifng, fold = [], []
    for f in sorted(glob.glob(os.path.join(ROOT, d, "s*", "log.spparks"))):
        r = read_log(f)
        if r is None: continue
        t = r.get("Time", list(r.values())[0])
        if t[-1] < 1000: continue
        day = 14 + t / 144.0
        fold.append(np.interp(DAYS, day, r["sum(i1)"] / r["sum(i1)"][0]))
        if "sum(d1)" in r:
            ifng.append(np.interp(DAYS, day, r["sum(d1)"]))
    return np.array(ifng), np.array(fold)


S = {}
for name, d, col, ls in CASES:
    a, b = group(d)
    if len(b) == 0:
        print("!! no finished runs in", d); continue
    S[name] = (a, b)
    print("%-22s n=%3d" % (name, len(b)))


def style(ax):
    ax.set_xlabel("Day")
    ax.grid(color=GRID, lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)


# ---------------------------------------------------------------- fold change
fig, ax = plt.subplots(figsize=(5.6, 4.6))
for name, d, col, ls in CASES:
    if name not in S: continue
    m = S[name][1].mean(0)
    ax.plot(DAYS, m, color=col, ls=ls, lw=2.4 if ls == ":" else 2, label="%s (x%.2f)" % (name, m[-1]))
ax.set_ylabel("cancer cell population fold change")
style(ax)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Tumor growth with CD4+ T cells removed", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "Fold_change_CD4_removed.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- free IFN-g
if all(len(S[n][0]) for n in S):
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.6))
    for ax, logy in zip(axs, (False, True)):
        for name, d, col, ls in CASES:
            if name not in S: continue
            ax.plot(DAYS, S[name][0].mean(0), color=col, ls=ls, lw=2.4 if ls == ":" else 2, label=name)
        if logy: ax.set_yscale("log")
        ax.set_title("log scale" if logy else "linear scale", fontsize=10)
        ax.set_ylabel("total free IFN-γ")
        style(ax)
    axs[0].legend(frameon=False, fontsize=8.5, loc="upper left")
    fig.suptitle("Free (unbound) IFN-γ over time with CD4+ T cells removed", fontsize=12.5)
    fig.tight_layout(rect=[0, 0, 1, .93])
    fig.savefig(os.path.join(OUT, "Free_IFNg_CD4_removed.png"), dpi=300)
    plt.close(fig)

# ---------------------------------------------------------------- numbers
print("\n%-22s %14s %14s" % ("day 21", "cancer fold", "free IFN-g"))
rows = []
for name, *_ in CASES:
    if name not in S: continue
    a, b = S[name]
    g = a[:, -1].mean() if len(a) else float("nan")
    print("%-22s %14.3f %14.4g" % (name, b[:, -1].mean(), g))
    rows.append({"case": name, "n": len(b), "cancer_fold_day21": b[:, -1].mean(), "free_ifng_day21": g})
f = lambda n: S[n][1][:, -1].mean()
if all(n in S for n, *_ in CASES):
    print("\nmale/female ratio of fold change:  standard %.2f   CD4 removed %.2f"
          % (f("male, standard") / f("female, standard"), f("male, CD4 removed") / f("female, CD4 removed")))
with open(os.path.join(OUT, "cd4off.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("\nwrote", OUT)
