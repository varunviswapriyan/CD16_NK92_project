#!/usr/bin/env python3
"""
ifng_four_cases.py -- total free (unbound) IFN-gamma against time for the four cases
Jay asked for: standard male, standard female, IFNGR-blocked male, IFNGR-blocked female.

Also prints the numbers behind the two claims made in the Dec 23 meeting:
  - the female/male ratio in the standard runs (about 20x at day 21)
  - whether free IFN-gamma really does drop substantially in blocked females

Run from ~/CD16_NK92_project/SPPARKS_Sex_Bias:
    python3 ../ifng_four_cases.py                      # default folders
    python3 ../ifng_four_cases.py OUTDIR               # choose where figures go

Writes OUTDIR/Free_IFNg_four_cases.png/pdf (linear and log panels) and
       OUTDIR/free_ifng_four_cases.csv
"""
import sys, os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else "ifng_four_out"
os.makedirs(OUT, exist_ok=True)

BLUE, PINK = "#1f4db8", "#b81f5b"
DAYS = np.linspace(14, 21, 141)

CASES = [("standard", "male",   "runs_big/prod/male",       BLUE, "-"),
         ("standard", "female", "runs_big/prod/female",     PINK, "-"),
         ("IFNGR blocked", "male",   "runs_big/blockall/male",   BLUE, "--"),
         ("IFNGR blocked", "female", "runs_big/blockall/female", PINK, "--")]


def read_log(f):
    hdr, rows = None, []
    for line in open(f):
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
    out = []
    for f in sorted(glob.glob(d + "/s*/log.spparks")):
        r = read_log(f)
        if r is None or "sum(d1)" not in r: continue
        t = r.get("Time", list(r.values())[0])
        if t[-1] < 1000: continue
        out.append(np.interp(DAYS, 14 + t / 144.0, r["sum(d1)"]))
    return np.array(out)


series = {}
for cond, sex, d, col, ls in CASES:
    S = group(d)
    if len(S) == 0:
        print(f"!! no finished runs in {d}"); continue
    series[(cond, sex)] = S
    print(f"{cond:14s} {sex:7s} n={len(S):3d}  {d}")
if not series:
    sys.exit("nothing to plot")

fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.6))
for ax, logy in zip(axs, (False, True)):
    for cond, sex, d, col, ls in CASES:
        S = series.get((cond, sex))
        if S is None: continue
        m = S.mean(0)
        se = S.std(0, ddof=1) / np.sqrt(len(S)) if len(S) > 1 else np.zeros_like(m)
        ax.plot(DAYS, m, color=col, ls=ls, lw=2, label=f"{sex}, {cond}")
        ax.fill_between(DAYS, m - se, m + se, color=col, alpha=.18, lw=0)
    if logy:
        ax.set_yscale("log"); ax.set_title("log scale", fontsize=10)
    else:
        ax.set_title("linear scale", fontsize=10)
    ax.set_xlabel("Day"); ax.set_ylabel("total free IFN-γ (arb. units)")
    ax.grid(color="#eee", lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axs[0].legend(frameon=False, fontsize=8.5, loc="upper left")
fig.suptitle("Free (unbound) IFN-γ over time — standard vs IFNGR blocked", fontsize=12.5)
fig.text(.5, .015, "Solid: standard.  Dashed: IFNGR blocked on all T cells.  Shaded band: SEM over seeds.",
         ha="center", fontsize=8.5, color="#555")
fig.tight_layout(rect=[0, .045, 1, .93])
for e in ("png", "pdf"): fig.savefig(f"{OUT}/Free_IFNg_four_cases.{e}", dpi=300)
plt.close(fig)

# ----------------------------------------------------------------- numbers
hdr = f"{'day':>6}" + "".join(f"{c+' '+s:>24}" for c, s, *_ in CASES if (c, s) in series)
print("\n" + hdr)
lines = []
for d in (14.0, 15.0, 16.0, 17.5, 19.0, 21.0):
    i = int(np.argmin(abs(DAYS - d)))
    row = {"day": DAYS[i]}
    out = f"{DAYS[i]:6.1f}"
    for c, s, *_ in CASES:
        if (c, s) not in series: continue
        v = series[(c, s)][:, i].mean(); row[f"{c}_{s}"] = v; out += f"{v:24.4g}"
    print(out); lines.append(row)

i = -1
g = lambda c, s: series[(c, s)][:, i].mean() if (c, s) in series else float("nan")
sm, sf = g("standard", "male"), g("standard", "female")
bm, bf = g("IFNGR blocked", "male"), g("IFNGR blocked", "female")
print("\n--- day 21 ---")
print(f"standard        male {sm:.4g}   female {sf:.4g}   female/male {sf/sm:.2f}")
print(f"IFNGR blocked   male {bm:.4g}   female {bf:.4g}   female/male {bf/bm:.2f}")
print(f"\nblocking changes free IFN-γ by:  male x{bm/sm:.3f}   female x{bf/sf:.3f}")
print("(the female number is the claim to check: it should be well below 1)")

import csv
with open(f"{OUT}/free_ifng_four_cases.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(lines[0])); w.writeheader(); w.writerows(lines)
print(f"\nwrote {OUT}/Free_IFNg_four_cases.png and .csv")
