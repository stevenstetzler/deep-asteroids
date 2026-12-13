"""
Position offsets against known objects, per searched night and field (#46).

Takes measurement 2 of ``position_uncertainty.py`` -- one signed offset (result - ephemeris, dRA scaled by cos dec)
per object per night, from the closest matching result (``uncertainty.nightly_offsets``) -- and bins it by the
deep-db field of the search that result came from (a sub-pointing such as ``A0a`` or ``B1c``), giving one unit per
searched (night, field). Each unit gets:

* its pointing: the median ``exposure.ra``/``dec`` (the telescope boresight) in deep-db over the exposures of the
  unit's search definitions (all CCDs of that field on that night);
* the median dRA and dDec of its object-nights, with the bootstrap standard error of each median
  (``uncertainty.summarize``).

Fields are grouped by their first two characters (A0, A1, B0, B1), the four survey pointings.

Writes, into ``--out-dir`` (default ``docs/results/position_uncertainty/<mpchecker|mpc|synthetic>/by_field``):
``by_field.csv`` (one row per unit); ``by_night.png`` (median offset vs sequential night); ``by_night_hist.png``
(histograms of the unit medians by group); ``by_pointing.png`` (median offset vs pointing RA and Dec, coloured by year);
``sky.png`` (the pointings on the sky, coloured by median offset); and ``summary.md``.

Usage (compute node; reads the full-survey database and deep-db, read-only):

    DEEP_ASTEROIDS_DB=sqlite:////path/to/deep_asteroids_full_survey.sqlite DEEP_DB=/path/to/deep_database.sqlite \
        python results/position_uncertainty_by_field.py --band VR --source mpchecker
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from sqlalchemy import select
from sqlalchemy.orm import Session

from deep_asteroids.crossmatch.uncertainty import (
    DEFAULT_MATCH_RADIUS_ARCSEC,
    DEFAULT_SOURCE,
    SOURCES,
    nightly_offsets,
    summarize,
)
from deep_asteroids.database import get_db, get_deep_db
from deep_asteroids.database.search import SearchDefinition, SearchDefinitionExposure, parse_band

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT_ROOT = REPO / "docs" / "results" / "position_uncertainty"
DIRNAMES = {"mpchecker": "mpchecker", "mpc_linked": "mpc", "synthetic": "synthetic"}
PLOT_LABELS = {"mpchecker": "mpchecker ephemerides", "mpc_linked": "submitted-observation fits (mpc_linked)",
               "synthetic": "synthetic ephemerides"}

# the four survey pointings: categorical slots 1-4 in fixed order, each with its own marker so identity is not
# carried by colour alone
GROUPS = ("A0", "A1", "B0", "B1")
COLORS = {"A0": "#2a78d6", "A1": "#eb6834", "B0": "#1baf7a", "B1": "#eda100"}
MARKERS = {"A0": "o", "A1": "s", "B0": "^", "B1": "D"}
# by_pointing.png colours by year instead (the same four slots, in year order) and keeps the group markers
YEAR_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")
AXES = (("dra", "dRA"), ("ddec", "dDec"))


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source", choices=SOURCES, default=DEFAULT_SOURCE)
    p.add_argument("--out-dir", type=Path,
                   help=f"Directory for the outputs (default {DEFAULT_OUT_ROOT}/<mpchecker|mpc|synthetic>/by_field)")
    p.add_argument("--match-radius-arcsec", type=float, default=DEFAULT_MATCH_RADIUS_ARCSEC)
    p.add_argument("--band", default="VR", help="Only searches of this band, '' for legacy (default VR)")
    p.add_argument("--night", type=int, action="append", help="Only this night (repeatable)")
    p.add_argument("--min-n", type=int, default=10,
                   help="Units with fewer object-nights are drawn hollow and left out of the per-group spread")
    p.add_argument("--cache", type=Path, help="A .pkl: save the object-night table there, and reuse it if it exists")
    return p.parse_args(argv)


def object_nights(args):
    """One row per object-night (``nightly_offsets``) with its search's ``night`` and deep-db ``field``, and the
    ``search_definition`` ids of every searched CCD of that (night, field) (for the pointing)."""
    from find_asteroids.models import Result, Search

    if args.cache and args.cache.exists():
        return pd.read_pickle(args.cache)
    with Session(get_db()) as session:
        rows = nightly_offsets(session, nights=args.night, match_radius_arcsec=args.match_radius_arcsec,
                               band=parse_band(args.band), source=args.source)
        df = pd.DataFrame({"result_id": [r.result_id for r in rows], "object": [r.permid for r in rows],
                           "kt_night": [r.night for r in rows], "dra": [r.mean_dra_arcsec for r in rows],
                           "ddec": [r.mean_ddec_arcsec for r in rows], "sep": [r.mean_sep_arcsec for r in rows]})
        run_of = {}
        ids = df.result_id.tolist()
        for chunk in range(0, len(ids), 500):
            run_of.update(session.execute(select(Result.id, Search.run_id).join(Search, Search.id == Result.search_id)
                                          .where(Result.id.in_(ids[chunk:chunk + 500]))).all())
        sd = pd.DataFrame(session.execute(select(SearchDefinition.id, SearchDefinition.run_id, SearchDefinition.night,
                                                 SearchDefinition.field, SearchDefinition.band)).all(),
                          columns=["search_definition_id", "run_id", "night", "field", "band"])
        exposures = pd.DataFrame(session.execute(select(SearchDefinitionExposure.search_definition_id,
                                                        SearchDefinitionExposure.deep_db_exposure_id)).all(),
                                 columns=["search_definition_id", "deep_db_exposure_id"])
    df["run_id"] = df.result_id.map(run_of)
    df = df.merge(sd[["run_id", "night", "field", "band"]], on="run_id", how="left")
    if (df.night != df.kt_night).any():
        raise SystemExit("a matched result's search is of a different night than its known tracklet")
    # every searched CCD of the unit's (night, field, band), not only those with a match: the pointing of the field
    units = df[["night", "field", "band"]].drop_duplicates()
    exp = exposures.merge(sd, on="search_definition_id").merge(units, on=["night", "field", "band"])
    out = (df, exp[["night", "field", "deep_db_exposure_id"]].drop_duplicates())
    if args.cache:
        pd.to_pickle(out, args.cache)
    return out


def pointings(exp):
    """``(night, field) -> (ra, dec, n_exposures)``: the median deep-db boresight over the unit's exposures. RA is
    taken relative to the first exposure's so a field straddling RA = 0 is not split."""
    with get_deep_db().connect() as conn:
        ids = exp.deep_db_exposure_id.unique().tolist()
        radec = pd.concat(pd.read_sql_query(
            f"select id as deep_db_exposure_id, ra, dec from exposure where id in ({','.join(map(str, ids[c:c + 500]))})",
            conn) for c in range(0, len(ids), 500))
    exp = exp.merge(radec, on="deep_db_exposure_id")

    def centre(g):
        ra0 = g.ra.iloc[0]
        return pd.Series({"ra": (ra0 + np.median((g.ra - ra0 + 180.0) % 360.0 - 180.0)) % 360.0,
                          "dec": np.median(g.dec), "n_exposures": len(g)})

    return exp.groupby(["night", "field"])[["ra", "dec"]].apply(centre).reset_index()


def per_unit(df, point):
    """One row per (night, field): N object-nights, the median dRA/dDec with their bootstrap SEs, and the pointing."""
    rows = []
    for (night, field), g in df.groupby(["night", "field"]):
        row = {"night": night, "field": field, "group": field[:2], "n": len(g)}
        for k, _label in AXES:
            s = summarize(g[k].to_numpy())
            row[k], row[f"se_{k}"] = s["median"], s["se_median"]
        rows.append(row)
    units = pd.DataFrame(rows).merge(point, on=["night", "field"])
    units["n_exposures"] = units.n_exposures.astype(int)
    units["night_index"] = units.night.rank(method="dense").astype(int) - 1
    return units.sort_values(["night", "field"]).reset_index(drop=True)


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _scatter(ax, units, x, y, min_n, yerr=None, colors=None):
    """``units`` plotted ``y`` vs ``x`` with a marker per group, with ``yerr`` bars; units with fewer than ``min_n``
    object-nights hollow. Coloured by group, or by ``colors`` (one colour per unit) if given."""
    colors = units.group.map(COLORS) if colors is None else pd.Series(colors, index=units.index)
    for grp in GROUPS:
        for color in colors[units.group == grp].unique():
            u = units[(units.group == grp) & (colors == color)]
            for full, part in ((True, u[u.n >= min_n]), (False, u[u.n < min_n])):
                if part.empty:
                    continue
                ax.errorbar(part[x], part[y], yerr=None if yerr is None else part[yerr], fmt=MARKERS[grp], ms=6,
                            color=color, mfc=color if full else "none", ecolor=color, elinewidth=1, capsize=0,
                            alpha=0.9)


def _ylim(units, k, min_n):
    """Every unit with N >= ``min_n`` in range (no outlier is clipped off), padded; a hollow unit's long error bar
    may run off the axis."""
    u = units.loc[units.n >= min_n, k]
    pad = 0.08 * (u.max() - u.min())
    return u.min() - pad, u.max() + pad


def _legend(ax, min_n):
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], ls="", marker=MARKERS[g], color=COLORS[g], ms=6, label=g) for g in GROUPS]
    handles.append(Line2D([], [], ls="", marker="o", mfc="none", color="gray", ms=6, label=f"N < {min_n}"))
    ax.legend(handles=handles, fontsize=8, ncol=len(handles), loc="upper left")


def plot_by_night(units, path, min_n, what):
    plt = _plt()
    fig, axes = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True)
    years = units.night // 10000
    for ax, (k, label) in zip(axes, AXES):
        ax.axhline(0.0, color="gray", lw=0.8)
        _scatter(ax, units, "night_index", k, min_n, yerr=f"se_{k}")
        for first in units.groupby(years).night_index.min().iloc[1:]:
            ax.axvline(first - 0.5, color="gray", ls=":", lw=1)
        ax.set_ylabel(f"median {label} (arcsec)")
        ax.grid(alpha=0.25)
        ax.set_ylim(*_ylim(units, k, min_n))
    _legend(axes[0], min_n)
    ticks = units.groupby(years).night_index.agg(["min", "max"])
    axes[1].set_xticks(((ticks["min"] + ticks["max"]) / 2).to_numpy(), [str(y) for y in ticks.index])
    axes[1].set_xlabel("night (sequential index; dotted lines separate years)")
    fig.suptitle(f"median offset per searched night/field vs {what} (result - ephemeris; bars: bootstrap SE)")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def plot_hist(units, path, min_n, what):
    plt = _plt()
    u = units[units.n >= min_n]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for ax, (k, label) in zip(axes, AXES):
        bins = np.linspace(u[k].min(), u[k].max(), 31)
        ax.hist([u.loc[u.group == g, k] for g in GROUPS], bins=bins, stacked=True, color=[COLORS[g] for g in GROUPS],
                edgecolor="white", linewidth=1, label=list(GROUPS))
        ax.axvline(0.0, color="gray", lw=0.8)
        ax.set_xlabel(f"median {label} of a night/field (arcsec)")
        ax.set_title(f"{label}: median of the {len(u)} units {np.median(u[k]):+.3f}\"", fontsize=10)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("night/field units")
    axes[0].legend(fontsize=8)
    fig.suptitle(f"per-night/field median offsets vs {what}, stacked by field group (units with N >= {min_n})")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def plot_by_pointing(units, path, min_n, what):
    """Median offset vs pointing RA and Dec: colour by year, marker by group."""
    from matplotlib.lines import Line2D

    plt = _plt()
    years = sorted((units.night // 10000).unique())
    if len(years) > len(YEAR_COLORS):
        raise SystemExit(f"{len(years)} years, only {len(YEAR_COLORS)} year colours")
    year_color = dict(zip(years, YEAR_COLORS))
    colors = (units.night // 10000).map(year_color)
    fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharey="row")
    for i, (k, label) in enumerate(AXES):
        for j, (x, xlabel) in enumerate((("ra", "pointing RA (deg)"), ("dec", "pointing Dec (deg)"))):
            ax = axes[i, j]
            ax.axhline(0.0, color="gray", lw=0.8)
            _scatter(ax, units, x, k, min_n, yerr=f"se_{k}", colors=colors)
            ax.set_ylim(*_ylim(units, k, min_n))
            ax.grid(alpha=0.25)
            if i == 1:
                ax.set_xlabel(xlabel)
        axes[i, 0].set_ylabel(f"median {label} (arcsec)")
    year_handles = [Line2D([], [], ls="", marker="o", color=c, ms=6, label=str(y)) for y, c in year_color.items()]
    group_handles = [Line2D([], [], ls="", marker=MARKERS[g], color="0.35", ms=6, label=g) for g in GROUPS]
    group_handles.append(Line2D([], [], ls="", marker="o", mfc="none", color="0.35", ms=6, label=f"N < {min_n}"))
    axes[0, 0].add_artist(axes[0, 0].legend(handles=year_handles, title="year (colour)", fontsize=8, title_fontsize=8,
                                            ncol=len(year_handles), loc="upper left"))
    axes[0, 1].legend(handles=group_handles, title="field (marker)", fontsize=8, title_fontsize=8,
                      ncol=len(group_handles), loc="upper left")
    fig.suptitle(f"median offset per searched night/field vs pointing, vs {what} (colour: year; marker: field; "
                 "bars: bootstrap SE)")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def plot_sky(units, path, min_n, what):
    """The pointings on the sky, one panel per group (each spans a few degrees), coloured by the median offset on a
    diverging scale centred on zero."""
    plt = _plt()
    u = units[units.n >= min_n]
    fig, axes = plt.subplots(2, len(GROUPS), figsize=(4.2 * len(GROUPS), 8.5), squeeze=False,
                             gridspec_kw={"hspace": 0.35})
    for i, (k, label) in enumerate(AXES):
        lim = float(np.percentile(np.abs(u[k]), 98))
        for j, grp in enumerate(GROUPS):
            ax, g = axes[i, j], u[u.group == grp]
            sc = ax.scatter(g.ra, g.dec, c=g[k], cmap="RdBu_r", vmin=-lim, vmax=lim, marker=MARKERS[grp], s=60,
                            edgecolors="0.3", linewidths=0.5)
            ax.set_title(f"{grp}: {label}", fontsize=10)
            ax.invert_xaxis()
            ax.set_aspect(1.0 / np.cos(np.radians(g.dec.median())) if len(g) else "auto", adjustable="datalim")
            ax.grid(alpha=0.25)
            ax.set_xlabel("RA (deg)")
        axes[i, 0].set_ylabel("Dec (deg)")
        fig.colorbar(sc, ax=axes[i, :].tolist(), label=f"median {label} (arcsec)", shrink=0.9)
    fig.suptitle(f"searched night/field pointings coloured by median offset vs {what} (N >= {min_n})")
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close(fig)


def group_table(df, units, min_n):
    """Per group: the units, the object-nights, the median over all its object-nights (with bootstrap SE), and
    chi2/dof of its units' medians about the group median (units with N >= min_n) -- above ~1 means the
    night-to-night spread is larger than the medians' own noise."""
    lines = ["| group | units | object-nights | median dRA | SE | chi2/dof dRA | median dDec | SE | chi2/dof dDec |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for grp in (*GROUPS, "all"):
        d = df if grp == "all" else df[df.field.str[:2] == grp]
        u = units if grp == "all" else units[units.group == grp]
        cells = [grp, f"{len(u)}", f"{len(d):,}"]
        for k, _label in AXES:
            s = summarize(d[k].to_numpy())
            ok = u[u.n >= min_n]
            chi2 = (((ok[k] - s["median"]) / ok[f"se_{k}"]) ** 2).sum() / max(len(ok) - 1, 1)
            cells += [f"{s['median']:+.4f}", f"{s['se_median']:.4f}", f"{chi2:.1f}"]
        lines.append("| " + " | ".join(cells) + " |")
    return lines


def main(argv=None):
    args = parse_args(argv)
    out_dir = (args.out_dir or DEFAULT_OUT_ROOT / DIRNAMES[args.source] / "by_field").resolve()
    df, exp = object_nights(args)
    if df.empty:
        raise SystemExit("no known objects matched (is the crossmatch done?)")
    units = per_unit(df, pointings(exp))
    out_dir.mkdir(parents=True, exist_ok=True)
    units.to_csv(out_dir / "by_field.csv", index=False, float_format="%.6f")
    what = PLOT_LABELS[args.source]
    plot_by_night(units, out_dir / "by_night.png", args.min_n, what)
    plot_hist(units, out_dir / "by_night_hist.png", args.min_n, what)
    plot_by_pointing(units, out_dir / "by_pointing.png", args.min_n, what)
    plot_sky(units, out_dir / "sky.png", args.min_n, what)

    small = units[units.n < args.min_n]
    lines = [
        f"# Position offsets per searched night/field vs {what} (#46)",
        "",
        f"Measurement 2 of [`../summary.md`](../summary.md) -- one signed offset (result - ephemeris, dRA scaled by cos "
        "dec) per object per night, from its closest matching result -- binned by the deep-db field of that result's "
        f"search, one unit per searched (night, field). Band `{args.band}`, match radius {args.match_radius_arcsec:g}\". "
        f"{len(units)} units on {units.night.nunique()} nights from {len(df):,} object-nights; N per unit: median "
        f"{units.n.median():.0f}, min {units.n.min()}, max {units.n.max()}. {len(small)} unit(s) with N < {args.min_n} "
        "are drawn hollow and left out of the histograms, the sky maps and the chi2. "
        "Generated by `results/position_uncertainty_by_field.py`; the per-unit values are in [`by_field.csv`](by_field.csv).",
        "",
        "* **Field**: deep-db's field name of the search (a sub-pointing, e.g. `A0a`); its **group** is the first two "
        "characters (A0, A1, B0, B1).",
        "* **Pointing**: the median deep-db `exposure.ra`/`dec` (telescope boresight) over the exposures of every "
        "searched CCD of that field on that night.",
        "* **Median dRA / dDec** of the unit's object-nights, with the bootstrap (200 resamples) standard error of the "
        "median as error bars.",
        "",
        "## Per group",
        "",
        "The median over all of a group's object-nights, and chi2/dof of its units' medians about it (using each "
        "unit's SE; units with N >= "
        f"{args.min_n}). chi2/dof well above 1 means the units differ by more than their own noise.",
        "",
        *group_table(df, units, args.min_n),
        "",
        "## By night",
        "",
        "![by night](by_night.png)",
        "",
        "![histograms](by_night_hist.png)",
        "",
        "## By pointing",
        "",
        "Each group spans only a few degrees, so the four clusters are the sky-position comparison; trends within a "
        "cluster have a short baseline. In `by_pointing.png` colour is the year and the marker the field group (the "
        "other figures colour by field group).",
        "",
        "![by pointing](by_pointing.png)",
        "",
        "![sky](sky.png)",
        "",
    ]
    (out_dir / "summary.md").write_text("\n".join(lines))
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    main()
