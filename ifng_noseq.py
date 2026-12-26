#!/usr/bin/env python3
"""
ifng_noseq.py -- free IFN-g in males when ONLY the AR+ uptake (sequestration) is off.

Compares total free IFN-g, sum(d1), for
    standard male      runs_big/prod/male
    standard female    runs_big/prod/female
    male, no uptake    any run folder whose name contains "noseq"

Run on the cluster:
    cd ~/CD16_NK92_project && python3 ifng_noseq.py

Writes ifng_noseq_out/Free_IFNg_male_noseq.png and free_ifng_male_noseq.csv
"""
import glob
import os
import sys

import numpy as np

ROOT = os.path.expanduser("~/CD16_NK92_project/SPPARKS_Sex_Bias")
STEPS_PER_DAY = 144.0
DAYS = [15, 16, 17.5, 19, 21]
OUT = "ifng_noseq_out"


def read_log(path):
    """Return (day, free_ifng, cancer) arrays from one log.spparks."""
    col_d1 = col_i1 = None
    ncol = 0
    t, d1, i1 = [], [], []
    with open(path, errors="ignore") as fh:
        for line in fh:
            tok = line.split()
            if not tok:
                continue
            if tok[0] == "Time" and "sum(d1)" in tok:
                col_d1 = tok.index("sum(d1)")
                col_i1 = tok.index("sum(i1)") if "sum(i1)" in tok else None
                ncol = len(tok)
                continue
            if col_d1 is None or len(tok) != ncol:
                continue
            try:
                row = [float(x) for x in tok]
            except ValueError:
                continue
            t.append(row[0])
            d1.append(row[col_d1])
            i1.append(row[col_i1] if col_i1 is not None else np.nan)
    return 14.0 + np.array(t) / STEPS_PER_DAY, np.array(d1), np.array(i1)


def load(pattern):
    runs = []
    for p in sorted(glob.glob(pattern, recursive=True)):
        day, d1, i1 = read_log(p)
        if len(day) > 5 and np.isfinite(d1).all():
            runs.append((p, day, d1, i1))
    return runs


def mean_at(runs, day):
    vals = [np.interp(day, r[1], r[2]) for r in runs if r[1].max() >= day - 0.05]
    return (np.mean(vals), len(vals)) if vals else (np.nan, 0)


def fold_at_end(runs):
    vals = [r[3][-1] / r[3][0] for r in runs
            if r[1].max() >= 20.95 and np.isfinite(r[3]).all() and r[3][0] > 0]
    return (np.mean(vals), len(vals)) if vals else (np.nan, 0)


def main():
    male = load(os.path.join(ROOT, "runs_big/prod/male/s*/log.spparks"))
    female = load(os.path.join(ROOT, "runs_big/prod/female/s*/log.spparks"))

    noseq_paths = sorted(set(glob.glob(os.path.join(ROOT, "runs_*", "**", "*noseq*", "log.spparks"),
                                       recursive=True) +
                             glob.glob(os.path.join(ROOT, "runs_*", "**", "*noseq*", "**", "log.spparks"),
                                       recursive=True)))
    groups = {}
    for p in noseq_paths:
        rel = os.path.relpath(p, ROOT)
        parts = rel.split(os.sep)
        key = os.sep.join(parts[:2]) if len(parts) > 2 else parts[0]
        groups.setdefault(key, []).append(p)

    print("standard male runs  :", len(male))
    print("standard female runs:", len(female))
    if not groups:
        print("\nNo run folder with 'noseq' in its name was found under", ROOT)
        print("The male run with only AR+ uptake off has to be submitted first.")
        sys.exit(0)

    sets = {"male standard": male, "female standard": female}
    for key, paths in groups.items():
        runs = []
        for p in paths:
            day, d1, i1 = read_log(p)
            if len(day) > 5 and np.isfinite(d1).all():
                runs.append((p, day, d1, i1))
        sets["male no uptake [%s]" % key] = runs

    print("\nTotal free IFN-g, mean over seeds (n in brackets)")
    head = "%-34s" % "case" + "".join("%16s" % ("day %g" % d) for d in DAYS) + "%14s" % "cancer fold"
    print(head)
    rows = []
    for name, runs in sets.items():
        line = "%-34s" % name
        vals = []
        for d in DAYS:
            m, n = mean_at(runs, d)
            vals.append(m)
            line += "%16s" % ("%.3e (%d)" % (m, n) if n else "not reached")
        f, nf = fold_at_end(runs)
        line += "%14s" % ("%.2f (%d)" % (f, nf) if nf else "-")
        print(line)
        rows.append((name, vals, f))

    m21 = mean_at(male, 21)[0]
    f21 = mean_at(female, 21)[0]
    print("\nRatios at day 21")
    print("  female standard / male standard = %.2f" % (f21 / m21))
    for name, runs in sets.items():
        if name.startswith("male no uptake"):
            v, n = mean_at(runs, 21)
            if n:
                print("  %s / male standard   = %.2f" % (name, v / m21))
                print("  %s / female standard = %.2f" % (name, v / f21))
            else:
                last = max(r[1].max() for r in runs) if runs else float("nan")
                print("  %s did not reach day 21 (last day %.2f)" % (name, last))

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "free_ifng_male_noseq.csv"), "w") as fh:
        fh.write("case," + ",".join("day_%g" % d for d in DAYS) + ",cancer_fold_day21\n")
        for name, vals, f in rows:
            fh.write(name.replace(",", ";") + "," + ",".join("%.6g" % v for v in vals) + ",%.4g\n" % f)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # plotting is optional
        print("no plot:", e)
        return

    grid = np.linspace(14, 21, 300)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    colours = {"male standard": "#1f4db8", "female standard": "#b81f5b"}
    for name, runs in sets.items():
        ok = [r for r in runs if r[1].max() >= 20.95]
        if not ok:
            continue
        mean = np.mean([np.interp(grid, r[1], r[2]) for r in ok], axis=0)
        style = dict(color=colours.get(name, "#1f4db8"), lw=2,
                     ls="-" if name in colours else ":")
        label = name if name in colours else "male, AR+ uptake off"
        for ax in axes:
            ax.plot(grid, mean, label=label, **style)
    axes[0].set_title("linear scale")
    axes[1].set_title("log scale")
    axes[1].set_yscale("log")
    for ax in axes:
        ax.set_xlabel("Day")
        ax.set_ylabel("total free IFN-\u03b3")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].legend(frameon=False)
    fig.suptitle("Free IFN-\u03b3 over time: male with AR+ uptake off")
    fig.tight_layout()
    out = os.path.join(OUT, "Free_IFNg_male_noseq.png")
    fig.savefig(out, dpi=300)
    print("\nwrote", out)


if __name__ == "__main__":
    main()
