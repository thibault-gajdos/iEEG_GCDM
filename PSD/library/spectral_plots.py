"""
PSD/library/spectral_plots.py

Plotting utilities for PSD analysis.

Inputs
------
- A run directory produced by spectral_core.run_band(), containing:
    psd_contact_long_{band_tag}Hz_2cat_{condition}_qc.parquet

Outputs
-------
- Figures saved under a plot directory organised by condition:
    PSD/plots/<condition>/
      psd_norm_{band_tag}Hz_{condition}.png

No recomputation of PSDs here.

Important
---------
- DO NOT auto-run anything on import.
"""

from __future__ import annotations

import os
from typing import Tuple, Optional

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm

CATEGORIES = ("Abstract", "EffectorSelective")


def snap_frequency(freqs: np.ndarray, f0: float) -> float:
    freqs = np.asarray(freqs, dtype=float)
    return float(freqs[np.argmin(np.abs(freqs - float(f0)))])


def normalize_psd(psd_long: pd.DataFrame, f0: float) -> Tuple[pd.DataFrame, float]:
    df = psd_long.copy()
    df["key"] = (
        df["subject"].astype(str) + "|" +
        df["contact"].astype(str) + "|" +
        df["category"].astype(str)
    )

    f0_snap = snap_frequency(df["freq"].unique(), f0)

    ref = (
        df[df["freq"] == f0_snap][["key", "psd"]]
        .rename(columns={"psd": "psd_ref"})
    )

    df = df.merge(ref, on="key", how="left")
    df["psd_norm"] = df["psd"] / df["psd_ref"]
    df = df[np.isfinite(df["psd_norm"]) & (df["psd_norm"] > 0)].copy()
    return df, f0_snap


def aggregate_by_category(df_norm: pd.DataFrame) -> pd.DataFrame:
    return (
        df_norm.groupby(["category", "freq"])["psd_norm"]
              .agg(
                  q25=lambda x: np.quantile(x, 0.25),
                  med=lambda x: np.quantile(x, 0.50),
                  q75=lambda x: np.quantile(x, 0.75),
              )
              .reset_index()
              .sort_values(["category", "freq"])
    )


def fit_category_slope(freq: np.ndarray, psd: np.ndarray) -> Tuple[float, float]:
    X = np.log10(freq)
    Y = np.log10(psd)
    Xd = sm.add_constant(X)
    res = sm.RLM(Y, Xd, M=sm.robust.norms.HuberT()).fit()
    intercept, slope = res.params
    alpha = -slope
    return float(alpha), float(intercept)


def _default_psd_parquet_path(run_dir: str, band_tag: str, condition: str) -> str:
    """
    Matches the output naming in spectral_core.py.
    """
    fname = f"psd_contact_long_{band_tag}Hz_2cat_{condition}_qc.parquet"
    return os.path.join(run_dir, fname)


def plot_normalized_psd(
    run_dir: str,
    *,
    band_tag: str,
    condition: str,
    psd_parquet: Optional[str] = None,
    out_png: Optional[str] = None,
    f0: float = 80.0,
    show_regression: bool = True,
    title: Optional[str] = None,
) -> Tuple[plt.Figure, plt.Axes]:
    """
    Plot normalized PSD curves for one (condition, band).

    Parameters
    ----------
    run_dir : str
        Directory where the numeric outputs are saved.
    band_tag : str
        e.g. "4_30", "30_200", "4_200".
    condition : str
        "all" | "ipsi" | "contra".
    psd_parquet : str or None
        If None, uses the default filename produced by spectral_core.py.
    out_png : str or None
        If provided, save the figure there.
        Recommended structure: PSD/plots/<condition>/psd_norm_{band_tag}Hz_{condition}.png
    f0 : float
        Reference frequency for normalization (Hz).
    """
    if condition not in ("all", "ipsi", "contra"):
        raise ValueError("condition must be one of: all, ipsi, contra")

    if psd_parquet is None:
        psd_parquet = _default_psd_parquet_path(run_dir, band_tag, condition)

    psd = pd.read_parquet(psd_parquet)
    psd = psd[psd["category"].isin(CATEGORIES)]
    if psd.empty:
        raise RuntimeError(f"No PSD data after filtering in {psd_parquet}")

    psd_norm, f0_snap = normalize_psd(psd, f0)
    agg = aggregate_by_category(psd_norm)

    fig, ax = plt.subplots(figsize=(6, 4))

    for cat in CATEGORIES:
        g = agg[agg["category"] == cat]
        if g.empty:
            continue

        ax.loglog(g["freq"].values, g["med"].values, label=cat)
        ax.fill_between(g["freq"].values, g["q25"].values, g["q75"].values, alpha=0.25)

        if show_regression:
            alpha, intercept = fit_category_slope(g["freq"].values, g["med"].values)
            yhat = 10 ** (intercept + (-alpha) * np.log10(g["freq"].values))
            ax.loglog(g["freq"].values, yhat, "--", linewidth=1.5, label=f"{cat} slope={alpha:.2f}")

    ax.axvline(f0_snap, color="k", linestyle=":", linewidth=1)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Normalized PSD")
    ax.legend(frameon=False)

    if title is None:
        title = f"Normalized PSD ({band_tag} Hz) — condition={condition}"
    ax.set_title(title)

    fig.tight_layout()

    if out_png is not None:
        os.makedirs(os.path.dirname(out_png), exist_ok=True)
        fig.savefig(out_png, dpi=200)
        print(f"[plot] wrote {out_png}", flush=True)

    return fig, ax


def plot_all_bands_for_condition(
    run_dir: str,
    *,
    condition: str,
    band_tags: Tuple[str, ...],
    plots_root: str,
    f0_by_band: Optional[dict] = None,
    show_regression: bool = True,
) -> None:
    """
    Convenience helper: produce all band plots into PSD/plots/<condition>/.

    Parameters
    ----------
    run_dir : str
        Where the parquet outputs live.
    condition : str
        "all" | "ipsi" | "contra".
    band_tags : tuple[str]
        e.g. ("4_30","30_200","4_200")
    plots_root : str
        e.g. ".../PSD/plots"
    f0_by_band : dict or None
        Map band_tag -> f0 (Hz). If None, defaults to 80 Hz for all.
    """
    if f0_by_band is None:
        f0_by_band = {}

    out_dir = os.path.join(plots_root, condition)
    os.makedirs(out_dir, exist_ok=True)

    for band_tag in band_tags:
        f0 = float(f0_by_band.get(band_tag, 80.0))
        out_png = os.path.join(out_dir, f"psd_norm_{band_tag}Hz_{condition}.png")
        plot_normalized_psd(
            run_dir,
            band_tag=band_tag,
            condition=condition,
            out_png=out_png,
            f0=f0,
            show_regression=show_regression,
            title=f"Normalized PSD ({band_tag} Hz) — condition={condition}",
        )
        plt.close("all")
