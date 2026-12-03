#!/usr/bin/env python3
"""
mif_spatial.py -- systematic spatial analysis of the Zenodo mIF slides (and the same metrics on model snapshots),
male vs female at days 7, 14, 21. Written for the Dec 2 meeting: "compute all the spatial correlations and see if
anything meaningful comes out", then compare with the simulations.

Every quantity is computed PER SLIDE (one value per mouse), then males and females are compared at each day
(Welch t-test and Mann-Whitney), and every test is corrected for multiple testing (Benjamini-Hochberg, q values).

Cell classes (mutually exclusive, so the null model below is exact):
  CD8_prog_PD1+   CD3+CD8+ AR-  TCF1+ Tim3- PD1+   (progenitor exhausted, "Tpex")
  CD8_prog_PD1-   CD3+CD8+ AR-  TCF1+ Tim3- PD1-   (progenitor)
  CD8_mature      CD3+CD8+ AR-  TCF1- Tim3-
  CD8_exhausted   CD3+CD8+ AR-  Tim3+
  CD8_AR+         CD3+CD8+ AR+
  CD4_AR-         CD3+CD8- AR-
  CD4_AR+         CD3+CD8- AR+
  nonT_tumor      CD3-  in the "Tumor" tissue category (mostly cancer cells)
  nonT_stroma     CD3-  in the "Stroma" tissue category
("glass" cells are dropped.)

Metrics per slide
  1. composition: counts and fractions of every class (and AR+ share, Tpex share of CD8).
  2. infiltration: fraction of each T-cell class lying in the Tumor tissue category; depth of T cells inside the
     tumour region (distance to the nearest Stroma-category cell) -- uses the imaging software's own tumour/stroma
     annotation, so no periphery/core definition is needed.
  4. 'Tmix' enrichment: the same, but labels are shuffled only among T cells (T-cell positions fixed). This removes
     the fact that T cells as a whole clump together, and asks only whether one T-cell type sits next to another
     T-cell type more than other T cells do.
  3. neighbourhood enrichment for every ordered pair (A, B) at r = 25, 50, 100 um:
        E = (observed number of B cells within r of A cells) / (number expected if cell labels were shuffled
            among the same cell positions)
     log2 E > 0: B is found around A more than chance (co-localisation / clustering when A = B);
     log2 E < 0: avoidance. The label-shuffling null keeps the tissue shape and cell density, so E measures
     only who sits next to whom.  Expected count around a given A cell = n_i * N_B / (N - 1)  (N_B - 1 if B = A),
     n_i = all cells within r of it.  Pairs with fewer than MIN_A A-cells or expected < MIN_EXP are left empty.

Usage
  python3 mif_spatial.py data  DATA_DIR  OUTDIR          # imaging slides  -> OUTDIR/data_per_slide.csv
  python3 mif_spatial.py model RUNS_DIR  OUTDIR          # model dumps     -> OUTDIR/model_per_run.csv
  python3 mif_spatial.py report OUTDIR                   # tests, q values, Excel, figures, summary
"""
import sys, os, glob, csv, re, math
import numpy as np
from scipy.spatial import cKDTree
from scipy import stats

R_LIST = (25.0, 50.0, 100.0)
MAX_A = 20000          # A-cells sampled per pair (the ratio is unbiased under random subsampling)
MIN_A = 20
MIN_EXP = 5.0
CLASSES = ["CD8_prog_PD1+", "CD8_prog_PD1-", "CD8_mature", "CD8_exhausted", "CD8_AR+",
           "CD4_AR-", "CD4_AR+", "nonT_tumor", "nonT_stroma"]
TCLASSES = CLASSES[:7]
rng = np.random.default_rng(7)


# --------------------------------------------------------------------------------------------- shared metrics
def enrichment(xy, lab, classes, out, tag="enrich"):
    """neighbourhood enrichment, all ordered pairs, all radii. lab: integer class per cell (-1 = ignored)."""
    keep = lab >= 0; xy, lab = xy[keep], lab[keep]; N = len(lab)
    idx = {c: np.where(lab == k)[0] for k, c in enumerate(classes)}
    trees = {c: cKDTree(xy[i]) for c, i in idx.items() if len(i)}
    tall = cKDTree(xy)
    for a in classes:
        ia = idx[a]
        if len(ia) < MIN_A: continue
        sa = ia if len(ia) <= MAX_A else rng.choice(ia, MAX_A, replace=False)
        P = xy[sa]
        for r in R_LIST:
            ntot = tall.query_ball_point(P, r, return_length=True) - 1          # neighbours, excluding self
            for b in classes:
                if b not in trees: continue
                obs = trees[b].query_ball_point(P, r, return_length=True)
                nb = len(idx[b])
                if b == a: obs = obs - 1; nb -= 1
                exp = ntot.sum() * nb / (N - 1)
                if exp < MIN_EXP: continue
                out[f"{tag} r{int(r)} {a} -> {b}"] = round(math.log2(max(obs.sum(), 0.5) / exp), 4)


def composition(lab, classes, out):
    n = {c: int((lab == k).sum()) for k, c in enumerate(classes)}
    for c in classes: out[f"count {c}"] = n[c]
    cd8 = sum(n[c] for c in classes if c.startswith("CD8")); cd4 = n.get("CD4_AR-", 0) + n.get("CD4_AR+", 0)
    out["count CD8"] = cd8; out["count CD4"] = cd4
    if cd8:
        for c in classes:
            if c.startswith("CD8"): out[f"frac of CD8 {c}"] = round(n[c] / cd8, 4)
    if cd4: out["frac of CD4 CD4_AR+"] = round(n.get("CD4_AR+", 0) / cd4, 4)
    if cd8 and cd4: out["ratio CD8/CD4"] = round(cd8 / cd4, 4)


# --------------------------------------------------------------------------------------------- imaging data
def read_slide(path):
    with open(path, newline="") as fh:
        r = csv.reader(fh); h = next(r); ix = {c: i for i, c in enumerate(h)}
        X, Y, T, CD3, CD8, PD1, TIM, TCF, AR = ([] for _ in range(9))
        for row in r:
            X.append(float(row[ix["X Position"]])); Y.append(float(row[ix["Y Position"]])); T.append(row[ix["Tissue Category"]])
            CD3.append(row[ix["CD3"]] == "CD3+"); CD8.append(row[ix["CD8"]] == "CD8+"); PD1.append(row[ix["PD1"]] == "PD1+")
            TIM.append(row[ix["Tim3"]] == "Tim3+"); TCF.append(row[ix["TCF1"]] == "TCF1+"); AR.append(row[ix["AR"]] == "AR+")
    a = lambda v: np.array(v)
    return np.column_stack([X, Y]), a(T), a(CD3), a(CD8), a(PD1), a(TIM), a(TCF), a(AR)


def label_data(T, cd3, cd8, pd1, tim, tcf, ar):
    lab = np.full(len(T), -1)
    c8 = cd3 & cd8; c4 = cd3 & ~cd8; tumor = T == "Tumor"; stroma = T == "Stroma"
    lab[c8 & ar] = 4
    m = c8 & ~ar
    lab[m & tcf & ~tim & pd1] = 0; lab[m & tcf & ~tim & ~pd1] = 1; lab[m & ~tcf & ~tim] = 2; lab[m & tim] = 3
    lab[c4 & ~ar] = 5; lab[c4 & ar] = 6
    lab[~cd3 & tumor] = 7; lab[~cd3 & stroma] = 8
    lab[(T == "glass")] = -1
    return lab


def infiltration(xy, T, lab, out):
    tumor = T == "Tumor"; stroma = T == "Stroma"
    st = cKDTree(xy[stroma]) if stroma.sum() else None
    sq = lambda m: len(set(zip((xy[m, 0] // 30).astype(int), (xy[m, 1] // 30).astype(int)))) * 9e-4
    at, as_ = sq(tumor), sq(stroma); out["area tumor mm2"] = round(at, 3); out["area stroma mm2"] = round(as_, 3)
    groups = {c: lab == k for k, c in enumerate(CLASSES[:7])}
    groups["CD8_all"] = (lab >= 0) & (lab <= 4); groups["CD4_all"] = (lab == 5) | (lab == 6)
    for c, m in groups.items():
        n = m.sum()
        if n < MIN_A: continue
        out[f"infil frac in tumor {c}"] = round((m & tumor).sum() / n, 4)
        if at > 0: out[f"density in tumor {c}"] = round((m & tumor).sum() / at, 2)
        if as_ > 0: out[f"density in stroma {c}"] = round((m & stroma).sum() / as_, 2)
        if at > 0 and as_ > 0 and (m & stroma).sum() >= 5:          # >1: prefers tumour, <1: prefers stroma
            out[f"tumor/stroma density ratio {c}"] = round(((m & tumor).sum() / at) / ((m & stroma).sum() / as_), 4)
        mt = m & tumor
        if st is not None and mt.sum() >= MIN_A:
            d, _ = st.query(xy[mt]); out[f"depth in tumor median um {c}"] = round(float(np.median(d)), 2)


def cmd_data(ddir, outdir):
    os.makedirs(outdir, exist_ok=True); rows = []
    files = sorted(glob.glob(os.path.join(ddir, "d*_*_*.csv")), key=lambda p: (int(os.path.basename(p).split("_")[0][1:]), p))
    for f in files:
        name = os.path.basename(f)[:-4]; day, sx, _ = name.split("_")
        xy, T, cd3, cd8, pd1, tim, tcf, ar = read_slide(f)
        lab = label_data(T, cd3, cd8, pd1, tim, tcf, ar)
        out = dict(source="data", id=name, day=int(day[1:]), sex="male" if sx == "M" else "female")
        composition(lab, CLASSES, out); infiltration(xy, T, lab, out); enrichment(xy, lab, CLASSES, out)
        t = (lab >= 0) & (lab <= 6)                       # T cells only: who sits next to whom AMONG T cells
        enrichment(xy[t], lab[t], CLASSES, out, tag="Tmix")
        rows.append(out); print(f"  {name:8s} cells {len(lab):7d}  metrics {len(out)}", flush=True)
    write_rows(rows, os.path.join(outdir, "data_per_slide.csv"))


# --------------------------------------------------------------------------------------------- model snapshots
# model lattice columns -> classes (CD3- in the model = cancer; the model has no stroma or PD1)
MODEL_MAP = {"i1": "nonT", "i2": "CD8_prog", "i3": "CD8_mature", "i4": "CD8_exhausted",
             "i6": "CD8_AR+", "i7": "CD8_AR+", "i13": "CD4_AR-", "i14": "CD4_AR+"}
MCLASSES = ["CD8_prog", "CD8_mature", "CD8_exhausted", "CD8_AR+", "CD4_AR-", "CD4_AR+", "nonT"]


def read_dump_points(p, site_um=10.0):
    cols, data, inv, t = None, [], False, None
    for line in open(p):
        s = line.split()
        if not s: continue
        if s[0] == "Time" and len(s) > 1:
            try: t = float(s[1])
            except ValueError: pass
        if s[0] == "Values": inv = True; continue
        if cols is None and s[0] == "id": cols = [c for c in s if c != "values"]; continue
        if inv and cols and len(s) >= len(cols):
            try: data.append([float(x) for x in s[:len(cols)]])
            except ValueError: pass
    a = np.array(data); d = {c: a[:, i] for i, c in enumerate(cols)}
    xs, ys, labs = [], [], []
    for col, cls in MODEL_MAP.items():
        if col not in d: continue
        k = MCLASSES.index(cls); cnt = d[col].astype(int); m = cnt > 0
        rep = np.repeat(np.arange(len(cnt))[m], cnt[m])
        xs.append(d["x"][rep]); ys.append(d["y"][rep]); labs.append(np.full(len(rep), k))
    x = np.concatenate(xs); y = np.concatenate(ys); lab = np.concatenate(labs)
    jit = rng.random((len(x), 2))               # place cells at random spots inside their 10 um site
    return np.column_stack([(x + jit[:, 0]) * site_um, (y + jit[:, 1]) * site_um]), lab, t


def time_of(p):
    try: return float(p.rsplit(".", 1)[1])
    except ValueError: return float("nan")


def cmd_model(runs_dir, outdir):
    """runs_dir/{male,female}/s*/dump.sp.* ; first dump = day 14 (start), last = day 21."""
    os.makedirs(outdir, exist_ok=True); rows = []
    for sex in ("male", "female"):
        for rd in sorted(glob.glob(os.path.join(runs_dir, sex, "s*"))):
            fs = sorted(glob.glob(os.path.join(rd, "dump.sp.*")), key=time_of)
            if len(fs) < 2: continue
            for day, f in ((14, fs[0]), (21, fs[-1])):
                xy, lab, _ = read_dump_points(f)
                out = dict(source="model", id=f"{sex}/{os.path.basename(rd)}", day=day, sex=sex)
                composition(lab, MCLASSES, out); enrichment(xy, lab, MCLASSES, out)
                t = lab != MCLASSES.index("nonT")
                enrichment(xy[t], lab[t], MCLASSES, out, tag="Tmix")
                rows.append(out); print(f"  model {sex} {os.path.basename(rd)} day {day}: {len(lab)} cells", flush=True)
    write_rows(rows, os.path.join(outdir, "model_per_run.csv"))


# --------------------------------------------------------------------------------------------- report
def write_rows(rows, path):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print("wrote", path)


def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k, v in r.items():
            if k in ("source", "id", "sex"): continue
            try: r[k] = float(v) if v != "" else float("nan")
            except ValueError: pass
    return rows


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def coarse(metric):
    """data metric name -> the model metric it corresponds to (None if the model has no equivalent)."""
    m = metric.replace("CD8_prog_PD1+", "CD8_prog").replace("CD8_prog_PD1-", "CD8_prog")
    if "nonT_stroma" in m or "PD1" in metric: return None
    return m.replace("nonT_tumor", "nonT")


def mvf_tests(rows, metrics, min_n=3):
    T = []
    for day in sorted({r["day"] for r in rows}):
        for k in metrics:
            m = [r[k] for r in rows if r["day"] == day and r["sex"] == "male" and isinstance(r.get(k), float) and r[k] == r[k]]
            f = [r[k] for r in rows if r["day"] == day and r["sex"] == "female" and isinstance(r.get(k), float) and r[k] == r[k]]
            if len(m) < min_n or len(f) < min_n or np.std(m + f) == 0: continue
            pw = stats.ttest_ind(m, f, equal_var=False).pvalue
            pr = stats.mannwhitneyu(m, f, alternative="two-sided").pvalue
            sep = "all M > all F" if min(m) > max(f) else ("all F > all M" if min(f) > max(m) else "")
            T.append(dict(day=int(day), metric=k, n_m=len(m), n_f=len(f), male_mean=np.mean(m), female_mean=np.mean(f),
                          male_sd=np.std(m, ddof=1), female_sd=np.std(f, ddof=1), p_welch=pw, p_rank=pr, separation=sep))
    if T:
        for key in ("p_welch", "p_rank"):
            q = bh([t[key] for t in T])
            for t, qq in zip(T, q): t["q_" + key[2:]] = qq
    return T


def time_tests(rows, metrics):
    T = []
    for sex in ("male", "female"):
        for d0, d1 in ((7, 14), (14, 21)):
            for k in metrics:
                a = [r[k] for r in rows if r["day"] == d0 and r["sex"] == sex and isinstance(r.get(k), float) and r[k] == r[k]]
                b = [r[k] for r in rows if r["day"] == d1 and r["sex"] == sex and isinstance(r.get(k), float) and r[k] == r[k]]
                if len(a) < 3 or len(b) < 3 or np.std(a + b) == 0: continue
                T.append(dict(sex=sex, change=f"day {d0} -> {d1}", metric=k, mean_before=np.mean(a), mean_after=np.mean(b),
                              p_welch=stats.ttest_ind(a, b, equal_var=False).pvalue,
                              p_rank=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue))
    if T:
        q = bh([t["p_welch"] for t in T])
        for t, qq in zip(T, q): t["q_welch"] = qq
    return T


def cmd_report(outdir):
    import pandas as pd
    D = load(os.path.join(outdir, "data_per_slide.csv"))
    mpath = os.path.join(outdir, "model_per_run.csv")
    M = load(mpath) if os.path.exists(mpath) else []
    metrics = [k for k in D[0] if k not in ("source", "id", "day", "sex")]
    mvf = mvf_tests(D, metrics); tt = time_tests(D, metrics)
    df = pd.DataFrame(mvf).sort_values("q_welch"); dt = pd.DataFrame(tt).sort_values("q_welch")

    # robust hits: significant after multiple-testing correction in BOTH tests, or complete separation + q < 0.25
    hits = df[((df.q_welch < 0.1) & (df.q_rank < 0.1)) | ((df.separation != "") & (df.q_welch < 0.25))].copy()

    # model comparison for each data metric (male vs female in the model, same day)
    if M:
        mmetrics = [k for k in M[0] if k not in ("source", "id", "day", "sex")]
        mm = {(t["day"], t["metric"]): t for t in mvf_tests(M, mmetrics, min_n=2)}
        for frame in (df, hits):
            frame["model metric"] = [coarse(k) for k in frame.metric]
            frame["model male"] = [mm.get((d, coarse(k)), {}).get("male_mean", np.nan) for d, k in zip(frame.day, frame.metric)]
            frame["model female"] = [mm.get((d, coarse(k)), {}).get("female_mean", np.nan) for d, k in zip(frame.day, frame.metric)]
            frame["model same direction"] = [
                ("" if (mm.get((d, coarse(k))) is None) else
                 ("yes" if np.sign(mm[(d, coarse(k))]["male_mean"] - mm[(d, coarse(k))]["female_mean"]) == np.sign(a - b) else "no"))
                for d, k, a, b in zip(frame.day, frame.metric, frame.male_mean, frame.female_mean)]

    readme = pd.DataFrame({"README": [
        "One value per mouse (slide). Male vs female compared at each day with Welch t-test and Mann-Whitney.",
        "q = Benjamini-Hochberg corrected p over ALL male-vs-female tests in this sheet (" + str(len(df)) + " tests).",
        "'enrich rR A -> B' = log2(observed / expected number of B cells within R um of A cells), expected from shuffling "
        "cell labels over the same positions. >0 = co-localised / clustered, <0 = avoid each other.",
        "'Tmix rR A -> B' = the same, but shuffling labels only among T cells: does A sit next to B more than other T cells do?",
        "'infil frac in tumor X' = fraction of X cells in the Tumor tissue category (imaging software annotation).",
        "'tumor/stroma density ratio X' = (X per mm2 of tumour region) / (X per mm2 of stroma); >1 = X prefers the tumour, independent of how much stroma there is.",
        "'depth in tumor median um X' = median distance of X cells in the tumour region to the nearest stroma cell.",
        "nonT_tumor = CD3- cells in the Tumor category (mostly cancer); nonT_stroma = CD3- cells in the Stroma category.",
        "Robust hits: q < 0.1 in both tests, or every male above every female (or vice versa) with q < 0.25.",
        "Model columns: the same quantity in the simulations (day 14 start, day 21 end), male vs female means."]})
    xl = os.path.join(outdir, "mIF_spatial_analysis.xlsx")
    with pd.ExcelWriter(xl) as w:
        readme.to_excel(w, "README", index=False)
        hits.to_excel(w, "robust hits", index=False)
        df.to_excel(w, "male vs female (all)", index=False)
        dt.to_excel(w, "changes over time", index=False)
        pd.DataFrame(D).to_excel(w, "data per slide", index=False)
        if M: pd.DataFrame(M).to_excel(w, "model per run", index=False)
    print("wrote", xl)

    # figures for the robust hits
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = os.path.join(outdir, "figures"); os.makedirs(fd, exist_ok=True)
    KEY = ["tumor/stroma density ratio CD8_all", "infil frac in tumor CD8_all", "tumor/stroma density ratio CD8_prog_PD1+",
           "tumor/stroma density ratio CD8_mature", "frac of CD8 CD8_AR+", "count CD8"]
    plots = [("key", k) for k in KEY if k in metrics] + [("hit", k) for k in hits.drop_duplicates("metric").head(12).metric]
    for i, (kind, k) in enumerate(plots):
        fig, ax = plt.subplots(figsize=(4.6, 3.6))
        for j, (sex, col) in enumerate((("male", "#1f4db8"), ("female", "#c0143c"))):
            for di, day in enumerate((7, 14, 21)):
                v = [r[k] for r in D if r["day"] == day and r["sex"] == sex and r.get(k) == r.get(k)]
                x = di + (j - .5) * .3
                ax.scatter(np.full(len(v), x) + rng.normal(0, .03, len(v)), v, s=18, color=col, alpha=.8, label=sex if di == 0 else None)
                if v: ax.hlines(np.mean(v), x - .12, x + .12, color=col, lw=2)
        ax.set_xticks(range(3)); ax.set_xticklabels(["day 7", "day 14", "day 21"]); ax.set_title(k, fontsize=8)
        if k.startswith(("enrich", "Tmix")): ax.axhline(0, color="grey", lw=.8, ls="--")
        if "ratio" in k: ax.axhline(1, color="grey", lw=.8, ls="--"); ax.set_yscale("log")
        ax.legend(frameon=False, fontsize=8); ax.grid(True, axis="y", color="#e6e6e6", lw=.6); fig.tight_layout()
        fig.savefig(os.path.join(fd, f"{kind}_{i + 1:02d}_" + "".join(ch if ch.isalnum() else "_" for ch in k)[:60] + ".png"), dpi=180); plt.close(fig)

    # plain-text summary
    L = [f"{len(D)} slides, {len(metrics)} metrics per slide, {len(df)} male-vs-female tests.",
         f"Robust male/female differences: {len(hits)}", ""]
    for _, h in hits.iterrows():
        mod = ""
        if "model same direction" in hits.columns and h.get("model same direction"):
            mod = f"   model M {h['model male']:.3g} F {h['model female']:.3g} (same direction: {h['model same direction']})"
        L.append(f"day {h.day:2d}  {h.metric:55s} M {h.male_mean:9.4g}  F {h.female_mean:9.4g}  q {h.q_welch:.3g}/{h.q_rank:.3g} {h.separation}{mod}")
    L += ["", "Clear changes over time (q < 0.1):"]
    for _, h in dt[dt.q_welch < 0.1].head(40).iterrows():
        L.append(f"{h.sex:6s} {h.change:14s} {h.metric:55s} {h.mean_before:9.4g} -> {h.mean_after:9.4g}  q {h.q_welch:.3g}")
    open(os.path.join(outdir, "summary.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "data": cmd_data(sys.argv[2], sys.argv[3])
    elif mode == "model": cmd_model(sys.argv[2], sys.argv[3])
    elif mode == "report": cmd_report(sys.argv[2])
    else: sys.exit(__doc__)
