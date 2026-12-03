#!/usr/bin/env python3
"""Supplemental figure: convergence of CHRR sampling, shown on the biomass flux.

For every model in each sample set, reads biomass_maintenance from the raw <model>_samples.csv
(the CHRR chain in sampling order) and computes its autocorrelation (ACF), effective sample
size (ESS, Geyer initial monotone sequence) and Geweke z (first 10% vs last 50%).

Figure
  A  biomass traces for the models with the lowest, median and highest ESS in the first set
  B  biomass ACF by lag: every model (thin lines), with each set's median and 5-95% band

Outputs in --out: biomass_convergence.{png,pdf}, biomass_convergence_by_model.csv,
biomass_convergence_summary.csv. Chains are cached in biomass_chains_<set>.csv.gz, so a rerun
reads only sample files that are not cached yet. Sets whose folder has no sample files are
skipped (the group set appears once those models are sampled).

Usage (cluster): sbatch submitJob_plot_convergence.sh [--set NAME=DIR ...]
"""
import argparse
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

BASE = "/gs/gsfs0/users/dluong/ctx"
SAMPLES = f"{BASE}/samples/mesa/media_constrained_80"
DEFAULT_SETS = [
    f"Personalized={SAMPLES}/models_recon2608_atptmfix_ind",
    f"Group={SAMPLES}/models_recon2608_atptmfix_group_v2",
]
DEFAULT_OUT = f"{BASE}/results/sampling_convergence"
REACTION = "biomass_maintenance"
STEPS_PER_POINT = 2000          # nStepsPerPoint in sample_ctx_mesa_{ind,group}.m
MAX_LAG = 50

# Paper palette (as in analysis/integration figures); blue/orange pass the CVD checks.
NAVY, GREY, LIGHT = "#14213D", "#8F8D87", "#E4E2DC"
SET_COLORS = ["#1F5AA0", "#B4501E"]


# ---------------------------------------------------------------- reading
def sample_files(sample_dir):
    """Raw CHRR sample files (not the cff_corrected_ copies), keyed by model name."""
    out = {}
    for f in sorted(glob.glob(os.path.join(sample_dir, "*_samples.csv"))):
        name = os.path.basename(f)
        if not name.startswith("cff_corrected_"):
            out[name[: -len("_samples.csv")]] = f
    return out


def read_chain(path):
    try:
        return pd.read_csv(path, usecols=[REACTION], dtype=np.float64)[REACTION].to_numpy()
    except Exception as e:  # unreadable or truncated file: report it, keep going
        return f"{type(e).__name__}: {e}"


def load_chains(name, sample_dir, out, workers, limit):
    files = sample_files(sample_dir)
    if limit:
        files = dict(list(files.items())[:limit])
    if not files:
        print(f"{name}: no sample files in {sample_dir}; skipped")
        return None
    cache = os.path.join(out, f"biomass_chains_{name}.csv.gz")
    chains = pd.read_csv(cache) if os.path.exists(cache) else pd.DataFrame()
    todo = {m: f for m, f in files.items() if m not in chains.columns}
    if todo:
        print(f"{name}: reading {len(todo)} of {len(files)} sample files", flush=True)
        with ProcessPoolExecutor(max_workers=workers) as ex:
            got = dict(zip(todo, ex.map(read_chain, todo.values())))
        for m, v in got.items():
            if isinstance(v, str):
                print(f"  skipped {todo[m]}: {v}")
        new = {m: v for m, v in got.items() if not isinstance(v, str)}
        n = len(chains) if len(chains.columns) else pd.Series([len(v) for v in new.values()]).mode().iat[0]
        for m in [m for m, v in new.items() if len(v) != n]:
            print(f"  skipped {todo[m]}: {len(new.pop(m))} points, expected {n} (truncated?)")
        if new:
            chains = pd.concat([chains, pd.DataFrame(new)], axis=1)
            tmp = cache + ".tmp"
            chains.to_csv(tmp, index=False, compression="gzip")
            os.replace(tmp, cache)
    keep = [m for m in files if m in chains.columns]
    print(f"{name}: {len(keep)} models")
    return chains[keep] if keep else None


# ---------------------------------------------------------------- diagnostics
def acf(x):
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    r = np.fft.irfft(f * np.conj(f))[:n]
    return r / r[0] if r[0] > 0 else np.full(n, np.nan)


def tau_int(rho):
    """Integrated autocorrelation time, Geyer (1992) initial monotone sequence."""
    if np.isnan(rho[0]):
        return np.nan
    m = len(rho) // 2
    gamma = rho[0:2 * m:2] + rho[1:2 * m:2]
    stop = np.flatnonzero(gamma <= 0)
    gamma = np.minimum.accumulate(gamma[: stop[0] if len(stop) else m])
    return max(-1 + 2 * gamma.sum(), 1e-12)


def geweke_z(x, first=0.1, last=0.5):
    n = len(x)
    a, b = x[: int(first * n)], x[int((1 - last) * n):]
    va = a.var(ddof=1) * tau_int(acf(a)) / len(a)
    vb = b.var(ddof=1) * tau_int(acf(b)) / len(b)
    return (a.mean() - b.mean()) / np.sqrt(va + vb) if va + vb > 0 else np.nan


def diagnose(set_name, chains):
    rows, acfs = [], {}
    for m in chains.columns:
        x = chains[m].to_numpy()
        rho = acf(x)
        acfs[m] = rho[: MAX_LAG + 1]
        n = len(x)
        bound = 1.96 / np.sqrt(n)
        below = np.flatnonzero(np.abs(rho[1:]) < bound)
        rows.append(dict(set=set_name, model=m, n_points=n, mean=x.mean(), sd=x.std(ddof=1),
                         acf_lag1=rho[1], decorrelation_lag=int(below[0]) + 1 if len(below) else np.nan,
                         ess=n / tau_int(rho), geweke_z=geweke_z(x)))
    return pd.DataFrame(rows), pd.DataFrame(acfs)


def summarize(stats):
    rows = []
    for name, g in stats.groupby("set", sort=False):
        z = g.geweke_z.abs()
        rows.append(dict(
            set=name, n_models=len(g), points_per_model=int(g.n_points.median()),
            ess_median=round(g.ess.median()), ess_q05=round(g.ess.quantile(0.05)), ess_min=round(g.ess.min()),
            acf_lag1_median=round(g.acf_lag1.median(), 3), acf_lag1_max=round(g.acf_lag1.max(), 3),
            decorrelation_lag_median=g.decorrelation_lag.median(),
            n_geweke_abs_z_gt_1_96=int((z > 1.96).sum()), pct_geweke_abs_z_gt_1_96=round(100 * (z > 1.96).mean(), 1)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- figure
def plot(sets, out):
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.edgecolor": GREY,
                         "axes.labelcolor": NAVY, "xtick.color": NAVY, "ytick.color": NAVY,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(11, 5.6))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.45, 1], hspace=0.55, wspace=0.2,
                          left=0.07, right=0.98, top=0.9, bottom=0.11)

    # A: traces for the lowest / median / highest ESS model of the first set
    first, (stats, chains, _), color = sets[0][0], sets[0][1], SET_COLORS[0]
    order = stats.sort_values("ess").reset_index(drop=True)
    picks = [("Lowest ESS", 0), ("Median ESS", len(order) // 2), ("Highest ESS", len(order) - 1)]
    axes = [fig.add_subplot(gs[i, 0]) for i in range(3)]
    for ax, (label, i) in zip(axes, picks):
        r = order.iloc[i]
        x = chains[r.model].to_numpy()
        ax.plot(np.arange(1, len(x) + 1), x, lw=0.45, color=color)
        ax.set_xlim(1, len(x))
        ax.margins(y=0.08)
        ax.grid(axis="y", color=LIGHT, lw=0.6)
        ax.set_title(f"{label}  ·  ESS {r.ess:,.0f} of {len(x):,}  ·  lag-1 ACF {r.acf_lag1:.2f}",
                     loc="left", fontsize=8.5, color=NAVY, pad=3)
        if ax is not axes[-1]:
            ax.tick_params(labelbottom=False)
    axes[1].set_ylabel("Biomass flux (mmol/gDW/h)")
    axes[-1].set_xlabel(f"Sample index (1 sample = {STEPS_PER_POINT:,} CHRR steps)")
    n_first = len(stats)
    fig.text(0.07, 0.965, f"A  Biomass trace, {first.lower()} models (3 of {n_first})",
             fontsize=11, fontweight="bold", color=NAVY, ha="left", va="top")

    # B: ACF for every model, median and 5-95% band per set
    ax = fig.add_subplot(gs[:, 1])
    lags = np.arange(MAX_LAG + 1)
    handles, labels = [], []
    for (name, (stats, _, acfs)), color in zip(sets, SET_COLORS):
        A = acfs.to_numpy()
        alpha = 0.06 if A.shape[1] > 100 else 0.25
        ax.plot(lags, A, color=color, lw=0.5, alpha=alpha, zorder=1)
        lo, med, hi = np.nanpercentile(A, [5, 50, 95], axis=1)
        ax.fill_between(lags, lo, hi, color=color, alpha=0.18, lw=0, zorder=2)
        ax.plot(lags, med, color=color, lw=2, zorder=3)
        handles.append((Patch(color=color, alpha=0.3, lw=0), Line2D([], [], color=color, lw=2)))
        labels.append(f"{name} models (n = {A.shape[1]}): median, 5–95%")
    handles.append(Line2D([], [], color=GREY, lw=0.6))
    labels.append("Thin lines: individual models")
    n = int(sets[0][1][0].n_points.median())
    bound = 1.96 / np.sqrt(n)
    ax.axhspan(-bound, bound, color=LIGHT, alpha=0.8, lw=0, zorder=0)
    ax.axhline(0, color=GREY, lw=0.7, zorder=0)
    handles.append(Patch(color=LIGHT))
    labels.append(f"±1.96/√n: no autocorrelation (n = {n:,})")
    ax.set_xlim(0, MAX_LAG)
    ax.set_ylim(min(-0.1, ax.get_ylim()[0]), 1.02)
    ax.set_xlabel("Lag (samples)")
    ax.set_ylabel("Autocorrelation of biomass flux")
    ax.legend(handles, labels, handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
              frameon=False, fontsize=8, loc="upper right")
    fig.text(0.605, 0.965, "B  Biomass ACF, all models", fontsize=11, fontweight="bold",
             color=NAVY, ha="left", va="top")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"biomass_convergence.{ext}"), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", metavar="NAME=DIR",
                    help="sample set to include (repeatable; first set supplies the traces). "
                         "Default: Personalized and Group recon2608 models")
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=0, help="read at most N files per set (testing)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    sets = []
    for spec in args.set or DEFAULT_SETS:
        name, sample_dir = spec.split("=", 1)
        chains = load_chains(name, sample_dir, args.out, args.workers, args.limit)
        if chains is not None:
            stats, acfs = diagnose(name, chains)
            sets.append((name, (stats, chains, acfs)))
    if not sets:
        raise SystemExit("No sample files found in any set.")

    stats = pd.concat([s[1][0] for s in sets], ignore_index=True)
    stats.to_csv(os.path.join(args.out, "biomass_convergence_by_model.csv"), index=False)
    summary = summarize(stats)
    summary.to_csv(os.path.join(args.out, "biomass_convergence_summary.csv"), index=False)
    print(summary.to_string(index=False))
    plot(sets, args.out)
    print(f"Wrote {args.out}/biomass_convergence.png and .pdf")


if __name__ == "__main__":
    main()
