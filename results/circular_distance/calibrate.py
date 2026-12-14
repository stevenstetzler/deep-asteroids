"""Error of the circular-orbit distances, measured on the putative-real tracklets matched to mpchecker or
synthetic objects (truth from noise-free 2-body fits of their deep-db ephemerides), and an empirical error model
in observable bins (estimated distance, angle from opposition) applied to the whole catalogue.

Called by `circular_distance.py calibrate`. Writes error_model.csv, catalog_distance_errors.csv.gz and
circular_distance.png; prints the tables."""
import csv
import gzip
import os

import numpy as np

D_BINS = [0, 1, 1.5, 2, 2.5, 3, 4, 6, 10, 30, 1000]
PHI_BINS = [0, 5, 10, 15, 20, 25, 30, 35, 40, 180]
PHI_MODEL = [0, 15, 25, 35, 180]  # the error model's angle-from-opposition split
MAG_BINS = [0, 21, 22, 23, 23.5, 24, 30]
C = {"mpchecker": "#257de0", "synthetic": "#f47230", "unmatched": "#00b894", "submitted": "#f2a600",
     "text": "#3a3a3a", "grid": "#e6e6e6"}


def fnum(rows, k):
    return np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows])


def pcts(lr):
    """16/50/84th percentiles of log ratios, as fractional errors."""
    lr = lr[np.isfinite(lr)]
    return np.expm1(np.percentile(lr, [16, 50, 84])) if len(lr) else np.full(3, np.nan)


def table(title, label, groups):
    """groups: list of (label, ratio array incl. nan for no root)."""
    print(f"\n{title}")
    print(f"{label:22s} {'N':>6s} {'no root':>8s} | {'median':>7s} {'16%':>7s} {'84%':>7s} | {'med|err|':>8s} "
          f"{'<10%':>5s} {'<25%':>5s}")
    for name, ratio in groups:
        if len(ratio) == 0:
            continue
        ok = np.isfinite(ratio)
        lo, med, hi = pcts(np.log(ratio[ok]))
        ae = np.abs(ratio[ok] - 1)
        print(f"{name:22s} {len(ratio):6d} {100 * (1 - ok.mean()):7.1f}% | {100 * med:+6.1f}% {100 * lo:+6.1f}% "
              f"{100 * hi:+6.1f}% | {100 * np.median(ae) if ok.any() else np.nan:7.1f}% "
              f"{100 * np.mean(ae < 0.1) if ok.any() else np.nan:4.0f}% {100 * np.mean(ae < 0.25) if ok.any() else np.nan:4.0f}%")


def quality(d, phi):
    if not np.isfinite(d):
        return "no root"
    return "good" if (phi < 35 and 1 <= d < 6) else "poor"


def binned(x, edges, fmt="{:g}-{:g}"):
    return [(fmt.format(a, b), (x >= a) & (x < b)) for a, b in zip(edges[:-1], edges[1:])]


def calibrate(cat, truth, here):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tr = {r["result_id"]: r for r in truth}
    cal = [dict(r, **tr[r["result_id"]]) for r in cat if r["result_id"] in tr and tr[r["result_id"]]["D_true"] not in ("", "nan")]
    src = np.array([r["match_source"] for r in cal])
    Dt = fnum(cal, "D_true")
    Draw, Ddeb, Dkn = fnum(cal, "D_circ"), fnum(cal, "D_circ_debiased"), fnum(cal, "D_circ_debiased_known")
    phi, mag, e_t = np.abs(fnum(cal, "phi")), fnum(cal, "mag"), fnum(cal, "e_true")
    rms = fnum(cal, "rms_mas")
    nm = sum(r["match_source"] in ("mpchecker", "synthetic") for r in cat)
    print(f"Calibration set: {len(cal)} of {nm} matched putative-real tracklets with a truth fit "
          f"({np.sum(src == 'mpchecker')} mpchecker, {np.sum(src == 'synthetic')} synthetic); "
          f"truth-fit rms > 1 mas: {np.sum(rms > 1)}")
    print("Ratio = estimated / true distance. Percentiles are of the ratio among tracklets with a root; "
          "'no root' counts those without one.")

    rd, rr, rk = Ddeb / Dt, Draw / Dt, Dkn / Dt
    table("Overall", "", [(f"{s} {k}", r[src == s]) for s in ("mpchecker", "synthetic")
                          for k, r in (("raw", rr), ("debiased", rd), ("exact rates", rk))])
    for s in ("mpchecker", "synthetic"):
        m = src == s
        table(f"{s}, debiased, by estimated distance (AU)", "D_est", [(n, rd[m & b]) for n, b in binned(Ddeb, D_BINS)])
        table(f"{s}, debiased, by true distance (AU)", "D_true", [(n, rd[m & b]) for n, b in binned(Dt, D_BINS)])
        table(f"{s}, debiased, by |angle from opposition| (deg)", "|phi|", [(n, rd[m & b]) for n, b in binned(phi, PHI_BINS)])
        table(f"{s}, debiased, by magnitude", "mag", [(n, rd[m & b]) for n, b in binned(mag, MAG_BINS)])
        table(f"{s}, debiased, by true eccentricity (D_true < 10 AU)", "e",
              [(n, rd[m & b & (Dt < 10)]) for n, b in binned(e_t, [0, 0.1, 0.2, 0.3, 0.5, 10])])

    # ---- error model in observable bins, from both sources together ----
    model = []
    for a, b in zip(D_BINS[:-1], D_BINS[1:]):
        for p0, p1 in zip(PHI_MODEL[:-1], PHI_MODEL[1:]):
            m = (Ddeb >= a) & (Ddeb < b) & (phi >= p0) & (phi < p1)
            lo, med, hi = pcts(np.log(rd[m]))
            model.append(dict(D_lo=a, D_hi=b, phi_lo=p0, phi_hi=p1, n=int(m.sum()),
                              n_mpchecker=int((m & (src == "mpchecker")).sum()),
                              n_synthetic=int((m & (src == "synthetic")).sum()),
                              ratio_p16=1 + lo, ratio_p50=1 + med, ratio_p84=1 + hi,
                              ratio_p50_mpchecker=1 + pcts(np.log(rd[m & (src == "mpchecker")]))[1],
                              ratio_p50_synthetic=1 + pcts(np.log(rd[m & (src == "synthetic")]))[1]))
    with open(os.path.join(here, "error_model.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(model[0]))
        w.writeheader()
        for r in model:
            w.writerow({k: f"{v:.4g}" if isinstance(v, float) else v for k, v in r.items()})
    print("\nError model (estimated / true, both sources; error_model.csv):")
    print(f"{'D_est AU':>10s} {'|phi|':>7s} {'N':>6s} {'mpc':>5s} {'syn':>5s} | {'16%':>6s} {'50%':>6s} {'84%':>6s} | "
          f"{'50% mpc':>7s} {'50% syn':>7s}")
    for r in model:
        if r["n"] == 0:
            continue
        print(f"{r['D_lo']:4g}-{r['D_hi']:<5g} {r['phi_lo']:3g}-{r['phi_hi']:<3g} {r['n']:6d} {r['n_mpchecker']:5d} "
              f"{r['n_synthetic']:5d} | {r['ratio_p16']:6.3f} {r['ratio_p50']:6.3f} {r['ratio_p84']:6.3f} | "
              f"{r['ratio_p50_mpchecker']:7.3f} {r['ratio_p50_synthetic']:7.3f}")

    # ---- apply it to the catalogue ----
    out = []
    Dc, phic = fnum(cat, "D_circ_debiased"), np.abs(fnum(cat, "phi"))
    for r, d, p in zip(cat, Dc, phic):
        q = dict(result_id=r["result_id"], run_id=r["run_id"], result_num=r["result_num"],
                 D_circ_debiased=r["D_circ_debiased"], D_calibrated="", D_lo="", D_hi="", n_calibration=0,
                 quality=quality(d, p), D_calibrated_mpchecker="", D_calibrated_synthetic="")
        if np.isfinite(d):
            mm = next(x for x in model if x["D_lo"] <= d < x["D_hi"] and x["phi_lo"] <= p < x["phi_hi"])
            if mm["n"] >= 20:
                q.update(D_calibrated=f"{d / mm['ratio_p50']:.5g}", D_lo=f"{d / mm['ratio_p84']:.5g}",
                         D_hi=f"{d / mm['ratio_p16']:.5g}", n_calibration=mm["n"])
            for s_ in ("mpchecker", "synthetic"):  # each population's own median correction, where it has >= 20
                if mm[f"n_{s_}"] >= 20:
                    q[f"D_calibrated_{s_}"] = f"{d / mm[f'ratio_p50_{s_}']:.5g}"
        out.append(q)
    path = os.path.join(here, "catalog_distance_errors.csv.gz")
    with gzip.open(path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    group = np.array(["submitted" if r["match_source"] == "" and r["submitted"] == "1" else
                      (r["match_source"] or "unmatched") for r in cat])
    has = np.array([o["D_calibrated"] != "" for o in out])
    print(f"\nCatalogue: {len(cat)} putative-real VR tracklets")
    for g in ("mpchecker", "synthetic", "submitted", "unmatched"):
        m = group == g
        print(f"  {g:10s} {m.sum():6d}: no circular root {100 * np.mean(~np.isfinite(Dc[m])):4.1f}%, "
              f"calibrated (bin N >= 20) {100 * np.mean(has[m]):5.1f}%, "
              f"median D_est {np.nanmedian(Dc[m]):.2f} AU, median mag {np.nanmedian(fnum([c for c, k in zip(cat, m) if k], 'mag')):.2f}")
    print(f"wrote {path}")

    # ---- accuracy of the calibrated distances, by quality class (in-sample: same tracklets as the model) ----
    cal_ids = {r["result_id"]: (i, r) for i, r in enumerate(cal)}
    qual = np.array([o["quality"] for o in out])
    print("\nCalibrated distance vs truth on the matched tracklets, by quality "
          "(good: a root, |phi| < 35 deg and 1 <= D_est < 6 AU):")
    print(f"{'quality':8s} {'catalogue':>9s} {'no match':>9s} | {'mpchecker':>9s} {'<25%':>5s} {'med|err|':>8s} | "
          f"{'synthetic':>9s} {'<25%':>5s} {'med|err|':>8s}")
    for qq in ("good", "poor", "no root"):
        m = qual == qq
        line = f"{qq:8s} {m.sum():9d} {np.sum(m & np.isin(group, ['unmatched', 'submitted'])):9d} |"
        for s in ("mpchecker", "synthetic"):
            x = np.array([float(o["D_calibrated"]) / float(cal_ids[o["result_id"]][1]["D_true"]) for o, k in zip(out, m)
                          if k and o["result_id"] in cal_ids and o["D_calibrated"]
                          and cal_ids[o["result_id"]][1]["match_source"] == s])
            ae = np.abs(x - 1)
            line += (f" {len(x):9d} {100 * np.mean(ae < 0.25):4.0f}% {100 * np.median(ae):7.1f}% |" if len(x)
                     else f" {0:9d} {'':>5s} {'':>8s} |")
        print(line)

    # ---- figure ----
    fig, axes = plt.subplots(2, 2, figsize=(13, 11), constrained_layout=True)
    ax = axes[0, 0]
    for s in ("mpchecker", "synthetic"):
        m = (src == s) & np.isfinite(rd)
        ax.scatter(Dt[m], Ddeb[m], s=3, alpha=0.35, color=C[s], lw=0, label=f"{s} ({m.sum()})")
    ax.plot([0.01, 300], [0.01, 300], color=C["text"], lw=1)
    ax.set(xscale="log", yscale="log", xlim=(0.05, 100), ylim=(0.05, 100), xlabel="true distance (AU)",
           ylabel="circular distance, debiased (AU)", title="(a) circular-orbit distance vs truth")
    ax.legend(loc="upper left", markerscale=4, frameon=False)

    ax = axes[0, 1]
    mid = np.sqrt(np.array(D_BINS[:-1]).clip(0.5) * np.array(D_BINS[1:]))
    for s, off in (("mpchecker", 0.97), ("synthetic", 1.03)):
        q = np.array([pcts(np.log(rd[(src == s) & b])) for _, b in binned(Ddeb, D_BINS)])
        n = np.array([np.sum((src == s) & b & np.isfinite(rd)) for _, b in binned(Ddeb, D_BINS)])
        k = n >= 20
        ax.errorbar(mid[k] * off, 100 * q[k, 1], yerr=[100 * (q[k, 1] - q[k, 0]), 100 * (q[k, 2] - q[k, 1])],
                    fmt="o-", color=C[s], ms=6, lw=2, capsize=3, label=s)
    ax.axhline(0, color=C["text"], lw=1)
    ax.set(xscale="log", xlabel="circular distance, debiased (AU)", ylabel="estimated / true − 1 (%)",
           title="(b) error by estimated distance (median, 16–84%)", ylim=(-100, 150), xlim=(0.4, 15))
    ax.legend(frameon=False)

    ax = axes[1, 0]
    pm = 0.5 * (np.array(PHI_BINS[:-1]) + np.minimum(np.array(PHI_BINS[1:]), 45))
    for s in ("mpchecker", "synthetic"):
        m0 = (src == s) & (Dt < 10)
        q = np.array([pcts(np.log(rd[m0 & b])) for _, b in binned(phi, PHI_BINS)])
        n = np.array([np.sum(m0 & b & np.isfinite(rd)) for _, b in binned(phi, PHI_BINS)])
        k = n >= 20
        ax.errorbar(pm[k], 100 * q[k, 1], yerr=[100 * (q[k, 1] - q[k, 0]), 100 * (q[k, 2] - q[k, 1])],
                    fmt="o-", color=C[s], ms=6, lw=2, capsize=3, label=s)
    ax.axhline(0, color=C["text"], lw=1)
    ax.set(xlabel="|angle from opposition| (deg)", ylabel="estimated / true − 1 (%)",
           title="(c) error by angle from opposition (D_true < 10 AU)", ylim=(-80, 150))
    ax.legend(frameon=False)

    ax = axes[1, 1]
    edges = np.logspace(-1.5, 2.3, 50)
    for g in ("mpchecker", "synthetic", "submitted", "unmatched"):
        m = (group == g) & np.isfinite(Dc)
        ax.hist(Dc[m], bins=edges, histtype="step", lw=2, color=C[g], density=True, label=f"{g} ({m.sum()})")
    ax.set(xscale="log", xlabel="circular distance, debiased (AU)", ylabel="density (per log bin)",
           title="(d) catalogue: estimated distance by match group")
    ax.legend(frameon=False)
    for a in axes.ravel():
        a.grid(color=C["grid"], lw=0.8)
        a.set_axisbelow(True)
    png = os.path.join(here, "circular_distance.png")
    fig.savefig(png, dpi=130)
    print(f"wrote {png}")
