#!/usr/bin/env python3
"""Female / male ratio of total free IFN-gamma, for the 'xx times' sentence.

Run from ~/CD16_NK92_project/SPPARKS_Sex_Bias:
    python3 ../free_ifng_ratio.py
Optional: give another pair of run folders, e.g.
    python3 ../free_ifng_ratio.py runs_big/blockall/male runs_big/blockall/female
"""
import sys, glob
import numpy as np

MALE = sys.argv[1] if len(sys.argv) > 1 else "runs_big/prod/male"
FEM = sys.argv[2] if len(sys.argv) > 2 else "runs_big/prod/female"
DAYS = np.linspace(14, 21, 141)


def read_log(f):
    hdr = None
    rows = []
    for line in open(f):
        s = line.split()
        if not s:
            continue
        if "sum(i1)" in s:
            if rows:
                break
            hdr = s
            continue
        if hdr is None:
            continue
        try:
            rows.append([float(x) for x in s])
        except ValueError:
            if rows:
                break
            continue
    if hdr is None or not rows:
        return None
    a = np.array([r for r in rows if len(r) == len(hdr)])
    if a.size == 0:
        return None
    return {k: a[:, i] for i, k in enumerate(hdr)}


def group(d):
    out = []
    for f in sorted(glob.glob(d + "/s*/log.spparks")):
        r = read_log(f)
        if r is None or "sum(d1)" not in r:
            continue
        t = r.get("Time", list(r.values())[0])
        if t[-1] < 1000:
            continue
        out.append(np.interp(DAYS, 14 + t / 144.0, r["sum(d1)"]))
    return np.array(out)


M, F = group(MALE), group(FEM)
if len(M) == 0 or len(F) == 0:
    sys.exit(f"no finished runs found in {MALE} or {FEM}")

print(f"male   n={len(M)}   {MALE}")
print(f"female n={len(F)}   {FEM}")
print()
print(f"{'day':>6}{'male free IFN-g':>18}{'female free IFN-g':>20}{'female/male':>14}")
for d in (14.0, 15.0, 16.0, 17.5, 19.0, 21.0):
    i = int(np.argmin(abs(DAYS - d)))
    m, f = M[:, i].mean(), F[:, i].mean()
    print(f"{DAYS[i]:6.1f}{m:18.4g}{f:20.4g}{(f / m if m else float('nan')):14.2f}")

i = -1
m, f = M[:, i].mean(), F[:, i].mean()
ms = M[:, i].std(ddof=1) / np.sqrt(len(M)) if len(M) > 1 else 0.0
fs = F[:, i].std(ddof=1) / np.sqrt(len(F)) if len(F) > 1 else 0.0
print()
print(f"day 21: male {m:.4g} +/- {ms:.2g} (SEM), female {f:.4g} +/- {fs:.2g}")
print(f"RATIO female/male at day 21 = {f / m:.2f}")
print()
print("This is total free (unbound) IFN-gamma summed over the box, mean over seeds.")
print("Quote the day-21 ratio in the sentence 'almost xx times more concentration'.")
