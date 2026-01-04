"""
PSD/library/spectral_core.py

Serial core computation: PSD estimation -> contact median PSD -> slope alpha per contact
+ QC + MixedLM + saving.

Outputs are saved with self-identifying names that include:
- band_tag (e.g., "4_30")
- condition ("all" | "ipsi" | "contra")

Example outputs (band_tag="4_30", condition="ipsi"):
  alpha_contact_4_30Hz_2cat_ipsi_all.csv
  alpha_contact_4_30Hz_2cat_ipsi.csv
  psd_contact_long_4_30Hz_2cat_ipsi_qc.parquet
  alpha_contact_4_30Hz_2cat_ipsi_alpha_by_category_desc.csv
  alpha_contact_4_30Hz_2cat_ipsi_subject_means.csv
  alpha_contact_4_30Hz_2cat_ipsi_mixedlm_ref_Abstract.txt
  alpha_contact_4_30Hz_2cat_ipsi_mixedlm_ref_Abstract_fixed_effects.csv
"""

from __future__ import annotations

import os
from typing import Iterable, Tuple, Dict, Any, List

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

from mne.time_frequency import psd_array_welch

import statsmodels.api as sm
import statsmodels.formula.api as smf


# -------------------------
# Basic helpers
# -------------------------

def add_resp_relation_column(df: pd.DataFrame) -> pd.DataFrame:
    """
    Adds df['resp_relation'] ∈ {'ipsi','contra'} derived from (side, effector).

    ipsi  iff (left_side,left_hand) or (right_side,right_hand)
    contra otherwise (when side & effector are non-missing)
    """
    side = df["side"]
    eff = df["effector"]

    ipsi = (((side == "left_side") & (eff == "left_hand")) |
            ((side == "right_side") & (eff == "right_hand")))

    out = pd.Series(np.nan, index=df.index, dtype="object")
    valid = side.notna() & eff.notna()
    out.loc[valid & ipsi] = "ipsi"
    out.loc[valid & (~ipsi)] = "contra"

    df["resp_relation"] = out
    return df


def pseudo_r2(y: np.ndarray, yhat: np.ndarray) -> float:
    """Squared correlation as a pseudo-R^2."""
    if y.size < 3:
        return np.nan
    c = np.corrcoef(y, yhat)[0, 1]
    return float(c * c) if np.isfinite(c) else np.nan


def robust_alpha_loglog(freqs: np.ndarray, psd: np.ndarray, fmin: float, fmax: float,
                        min_points: int = 20) -> Tuple[float, float]:
    """
    Robust slope fit on log–log scale:
        log10(PSD) = intercept + slope * log10(f)
    Return:
        alpha = -slope
        r2    = pseudo-R^2
    """
    freqs = np.asarray(freqs, dtype=float)
    psd = np.asarray(psd, dtype=float)

    msk = (freqs > 0) & (psd > 0) & (freqs >= fmin) & (freqs <= fmax)
    f = freqs[msk]
    p = psd[msk]

    if f.size < min_points:
        return np.nan, np.nan

    X = np.log10(f)
    y = np.log10(p)
    Xd = sm.add_constant(X)

    try:
        res = sm.RLM(y, Xd, M=sm.robust.norms.HuberT()).fit()
        intercept, slope = res.params[0], res.params[1]
        yhat = intercept + slope * X
        r2 = pseudo_r2(y, yhat)
        return float(-slope), float(r2)
    except Exception:
        return np.nan, np.nan


def compute_trial_psd(x: np.ndarray, fs: float, fmin: float, fmax: float,
                      n_fft: int, n_per_seg: int, n_overlap: int):
    """
    Welch PSD on a 1D trial signal using MNE's psd_array_welch.
    Returns (freqs_1d, psd_1d) or None if not enough samples.

    MNE output order differs across versions; handle both.
    """
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < n_per_seg:
        return None

    x = x - x.mean()
    x2 = x[np.newaxis, :]

    out1, out2 = psd_array_welch(
        x2,
        sfreq=fs,
        fmin=fmin,
        fmax=fmax,
        n_fft=n_fft,
        n_per_seg=n_per_seg,
        n_overlap=n_overlap,
        window="hann",
        average="mean",
        verbose=False,
    )

    if isinstance(out1, np.ndarray) and out1.ndim == 2:
        psds, freqs = out1, out2
    else:
        freqs, psds = out1, out2

    return freqs, psds[0]


# -------------------------
# Public API: run one band into one directory (serial)
# -------------------------

def run_band(parquet_files: Iterable[str],
             fit_band: Tuple[float, float],
             band_tag: str,
             condition: str,
             out_dir: str,
             *,
             categories: Tuple[str, str],
             fs: float,
             tau: float,
             min_win: float,
             welch_win_sec: float,
             welch_overlap: float,
             n_fft: int,
             min_trials_per_contact: int,
             min_r2: float,
             verbose: bool = True) -> Dict[str, Any]:
    """
    Run one (condition, band) analysis serially and save outputs into out_dir.

    All output filenames include both band_tag and condition, so files remain
    self-identifying even if moved/copied out of their directory.
    """
    if condition not in ("all", "ipsi", "contra"):
        raise ValueError("condition must be one of: all, ipsi, contra")

    os.makedirs(out_dir, exist_ok=True)

    fmin, fmax = fit_band
    nyq = fs / 2.0
    if fmax >= nyq:
        raise RuntimeError(f"fit_band fmax={fmax} must be < Nyquist={nyq} (fs={fs})")

    n_per_seg = int(round(fs * float(welch_win_sec)))
    n_overlap = int(round(n_per_seg * float(welch_overlap)))
    if int(n_fft) < n_per_seg:
        raise RuntimeError(f"n_fft ({n_fft}) must be >= n_per_seg ({n_per_seg})")

    need_relation = (condition != "all")
    cols = ["subject", "contact", "category", "trial", "time", "HFA", "RT"]
    if need_relation:
        cols += ["side", "effector"]

    parquet_files = list(parquet_files)
    if len(parquet_files) == 0:
        raise RuntimeError("No parquet files provided")

    rows_alpha: List[Dict[str, Any]] = []
    rows_psd: List[Dict[str, Any]] = []

    # ---- SERIAL LOOP over Parquet files (subjects) ----
    for fp in parquet_files:
        if verbose:
            print(f"[{condition} {band_tag}] loading {fp}", flush=True)

        df = ds.dataset(fp, format="parquet").to_table(columns=cols).to_pandas()
        df = df[df["category"].isin(categories)]
        if df.empty:
            continue

        if need_relation:
            df = add_resp_relation_column(df)
            df = df[df["resp_relation"] == condition]
            if df.empty:
                continue

        for (subj, contact, catg), g in df.groupby(["subject", "contact", "category"], sort=False):
            psds = []
            freqs_ref = None
            n_used = 0

            for _, gt in g.groupby("trial", sort=False):
                rt = gt["RT"].iloc[0]
                T = float(rt) - float(tau)
                if not np.isfinite(T) or T < float(min_win):
                    continue

                seg = gt[(gt["time"] >= 0.0) & (gt["time"] <= T)]
                res = compute_trial_psd(
                    seg["HFA"].values, fs, fmin, fmax, int(n_fft), n_per_seg, n_overlap
                )
                if res is None:
                    continue

                freqs, psd = res
                if freqs_ref is None:
                    freqs_ref = freqs
                elif not np.allclose(freqs, freqs_ref):
                    continue

                psds.append(psd)
                n_used += 1

            if n_used == 0:
                rows_alpha.append(dict(
                    subject=subj,
                    contact=str(contact),
                    category=catg,
                    alpha=np.nan,
                    r2=np.nan,
                    n_trials_used=0,
                ))
                continue

            P = np.median(np.vstack(psds), axis=0)
            alpha, r2 = robust_alpha_loglog(freqs_ref, P, fmin, fmax)

            rows_alpha.append(dict(
                subject=subj,
                contact=str(contact),
                category=catg,
                alpha=alpha,
                r2=r2,
                n_trials_used=n_used,
            ))

            for fk, pk in zip(freqs_ref, P):
                rows_psd.append(dict(
                    subject=subj,
                    contact=str(contact),
                    category=catg,
                    freq=float(fk),
                    psd=float(pk),
                ))

        del df

    alpha_all = pd.DataFrame(rows_alpha)

    alpha_qc = alpha_all[
        np.isfinite(alpha_all["alpha"]) &
        np.isfinite(alpha_all["r2"]) &
        (alpha_all["n_trials_used"] >= int(min_trials_per_contact)) &
        (alpha_all["r2"] >= float(min_r2))
    ].copy()

    psd_long = pd.DataFrame(rows_psd)
    if not psd_long.empty and not alpha_qc.empty:
        psd_long = psd_long.merge(
            alpha_qc[["subject", "contact", "category"]],
            on=["subject", "contact", "category"],
            how="inner",
        )
    else:
        psd_long = pd.DataFrame(columns=["subject", "contact", "category", "freq", "psd"])

    # ---- Self-identifying filename prefix ----
    prefix = f"alpha_contact_{band_tag}Hz_2cat_{condition}"

    paths = {
        "alpha_all":     os.path.join(out_dir, f"{prefix}_all.csv"),
        "alpha_qc":      os.path.join(out_dir, f"{prefix}.csv"),
        "psd_long_qc":   os.path.join(out_dir, f"psd_contact_long_{band_tag}Hz_2cat_{condition}_qc.parquet"),
        "alpha_desc":    os.path.join(out_dir, f"{prefix}_alpha_by_category_desc.csv"),
        "subject_means": os.path.join(out_dir, f"{prefix}_subject_means.csv"),
        "mixedlm_txt":   os.path.join(out_dir, f"{prefix}_mixedlm_ref_Abstract.txt"),
        "mixedlm_fe":    os.path.join(out_dir, f"{prefix}_mixedlm_ref_Abstract_fixed_effects.csv"),
    }

    alpha_all.to_csv(paths["alpha_all"], index=False)
    alpha_qc.to_csv(paths["alpha_qc"], index=False)
    psd_long.to_parquet(paths["psd_long_qc"], index=False)

    desc = alpha_qc.groupby("category")["alpha"].describe().reset_index()
    desc.to_csv(paths["alpha_desc"], index=False)

    subj_means = (
        alpha_qc.groupby(["subject", "category"])["alpha"]
               .mean()
               .unstack("category")
    )
    subj_means.to_csv(paths["subject_means"])

    _save_mixedlm(alpha_qc, paths["mixedlm_txt"], paths["mixedlm_fe"])

    return {
        "condition": condition,
        "band": fit_band,
        "band_tag": band_tag,
        "out_dir": out_dir,
        "n_files": len(parquet_files),
        "n_all_contacts": int(len(alpha_all)),
        "n_qc_contacts": int(len(alpha_qc)),
        "n_subjects_qc": int(alpha_qc["subject"].nunique()) if len(alpha_qc) else 0,
        "paths": paths,
    }


def _save_mixedlm(alpha_qc: pd.DataFrame, out_txt: str, out_fe_csv: str) -> None:
    """
    Fit:
      alpha ~ category + (1|subject) + (1|subject:contact)
    with Abstract as reference.
    """
    d = alpha_qc.copy()
    d["subject"] = d["subject"].astype(str)
    d["contact"] = d["contact"].astype(str)
    d["subj_contact"] = d["subject"] + ":" + d["contact"]

    d["category"] = pd.Categorical(d["category"], categories=["Abstract", "EffectorSelective"])

    vc = {"subj_contact": "0 + C(subj_contact)"}
    res = smf.mixedlm(
        "alpha ~ category",
        d,
        groups=d["subject"],
        vc_formula=vc,
        re_formula="1",
    ).fit(method="lbfgs", reml=True)

    with open(out_txt, "w") as f:
        f.write(res.summary().as_text())

    fe = res.fe_params.to_frame("estimate")
    fe["se"] = res.bse_fe
    fe["p"] = res.pvalues.loc[fe.index]
    fe.reset_index().rename(columns={"index": "term"}).to_csv(out_fe_csv, index=False)
