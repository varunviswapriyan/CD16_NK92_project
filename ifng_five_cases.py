#!/usr/bin/env python3
"""
ifng_five_cases.py -- the four-case free IFN-gamma figure plus the male run with
only the sequestration (AR+ uptake) turned off, as Das asked for the extended figure.

Run on the cluster from anywhere:
    python3 ~/CD16_NK92_project/ifng_five_cases.py

Writes ~/CD16_NK92_project/ifng_five_out/
    Free_IFNg_five_cases.png      free IFN-gamma, linear and log panels
    Fold_change_no_sequestration.png   cancer fold change: male, female, male no sequestration
    five_cases.csv
"""
import os, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HOME = os.path.expanduser("~/CD16_NK92_project")
ROOT = os.path.join(HOME, "SPPARKS_Sex_Bias")
OUT = os.path.join(HOME, "ifng_five_out")
os.makedirs(OUT, exist_ok=True)

BLUE, PINK = "#1f4db8", "#b81f5b"
DAYS = np.linspace(14, 21, 141)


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


def group(files):
    ifng, fold = [], []
    for f in sorted(files):
        r = read_log(f)
        if r is None or "sum(d1)" not in r: continue
        t = r.get("Time", list(r.values())[0])
        if t[-1] < 1000: continue
        day = 14 + t / 144.0
        ifng.append(np.interp(DAYS, day, r["sum(d1)"]))
        fold.append(np.interp(DAYS, day, r["sum(i1)"] / r["sum(i1)"][0]))
    return np.array(ifng), np.array(fold)


def std(d):
    return glob.glob(os.path.join(ROOT, d, "s*", "log.spparks"))

# the male sequestration-off runs made with the standard (prod) settings
noseq = sorted(set(glob.glob(os.path.join(ROOT, "runs_big/prod/*noseq*/log.spparks")) +
                   glob.glob(os.path.join(ROOT, "runs_big/prod/*noseq*/**/log.spparks"), recursive=True)))
print("sequestration-off folders used:")
for d in sorted({os.path.dirname(os.path.dirname(f)) for f in noseq}):
    print("   ", os.path.relpath(d, ROOT))

CASES = [("male, standard",            std("runs_big/prod/male"),       BLUE, "-"),
         ("female, standard",          std("runs_big/prod/female"),     PINK, "-"),
         ("male, IFNGR blocked",       std("runs_big/blockall/male"),   BLUE, "--"),
         ("female, IFNGR blocked",     std("runs_big/blockall/female"), PINK, "--"),
         ("male, sequestration off",   noseq,                           BLUE, ":")]

S = {}
for name, files, col, ls in CASES:
    a, b = group(files)
    if len(a) == 0:
        print("!! no finished runs for", name); continue
    S[name] = (a, b)
    print("%-26s n=%3d" % (name, len(a)))

# ---------------------------------------------------------------- figure 1
fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.6))
for ax, logy in zip(axs, (False, True)):
    for name, files, col, ls in CASES:
        if name not in S: continue
        ax.plot(DAYS, S[name][0].mean(0), color=col, ls=ls, lw=2.4 if ls == ":" else 2, label=name)
    if logy:
        ax.set_yscale("log"); ax.set_title("log scale", fontsize=10)
    else:
        ax.set_title("linear scale", fontsize=10)
    ax.set_xlabel("Day"); ax.set_ylabel("total free IFN-γ")
    ax.grid(color="#eee", lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axs[0].legend(frameon=False, fontsize=8.5, loc="upper left")
fig.suptitle("Free (unbound) IFN-γ over time", fontsize=12.5)
fig.text(.5, .015, "Solid: standard.  Dashed: IFNGR blocked on all T cells.  Dotted: sequestration off in males.",
         ha="center", fontsize=8.5, color="#555")
fig.tight_layout(rect=[0, .045, 1, .93])
fig.savefig(os.path.join(OUT, "Free_IFNg_five_cases.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- figure 2
fig, ax = plt.subplots(figsize=(5.6, 4.6))
for name, files, col, ls in CASES:
    if name not in S or "blocked" in name: continue
    m = S[name][1].mean(0)
    ax.plot(DAYS, m, color=col, ls=ls, lw=2.4 if ls == ":" else 2, label="%s (x%.2f)" % (name, m[-1]))
ax.set_xlabel("Day"); ax.set_ylabel("cancer cell population fold change")
ax.grid(color="#eee", lw=.6); ax.set_axisbelow(True)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Tumor growth with sequestration off in males", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "Fold_change_no_sequestration.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- numbers
print("\n%-26s %14s %14s" % ("day 21", "free IFN-g", "cancer fold"))
rows = []
for name, *_ in CASES:
    if name not in S: continue
    a, b = S[name]
    print("%-26s %14.4g %14.2f" % (name, a[:, -1].mean(), b[:, -1].mean()))
    rows.append({"case": name, "n": len(a), "free_ifng_day21": a[:, -1].mean(), "cancer_fold_day21": b[:, -1].mean()})
with open(os.path.join(OUT, "five_cases.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("\nwrote", OUT)
