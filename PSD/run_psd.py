"""
PSD/run_psd.py

ENTRY POINT for PSD analysis (SERIAL).

Why serial:
- Your Parquets are 2–5 GB on disk; loading into pandas inflates memory.
- Subject-level multiprocessing is memory-prohibitive and can freeze macOS.

------------------------------------------------------------
HOW TO RUN (recommended)
------------------------------------------------------------

From the project root (iEEG/):

  uv run python -m PSD.run_psd --conditions all ipsi contra --do-plots
or
  python -m PSD.run_psd --conditions all --do-plots

------------------------------------------------------------
Emacs / REPL notes
------------------------------------------------------------

- Preferred: run from an Emacs shell buffer (M-x shell) using the command above.
- If you import functions in a Python REPL, do NOT expect "script behavior" automatically.
  Instead, call main() manually.

Example REPL usage:
  >>> from PSD.run_psd import main
  >>> main(["--conditions","all","--do-plots"])

------------------------------------------------------------
OUTPUT STRUCTURE
------------------------------------------------------------

PSD/results/<condition>/<band_tag>/
  alpha_all.csv
  alpha_qc.csv
  psd_contact_long_qc.parquet
  alpha_by_category_desc.csv
  subject_means.csv
  mixedlm.txt
  mixedlm_fixed_effects.csv

PSD/plots/<condition>/<band_tag>/
  psd_norm.png
"""

from __future__ import annotations

import argparse
import glob
import os
from typing import List

from PSD.library import config
from PSD.library.spectral_core import run_band
from PSD.library.spectral_plots import plot_normalized_psd


def project_root_from_this_file() -> str:
    """iEEG/PSD/run_psd.py -> iEEG/"""
    here = os.path.abspath(os.path.dirname(__file__))
    return os.path.abspath(os.path.join(here, ".."))


def find_parquet_files(project_root: str) -> List[str]:
    data_dir = os.path.join(project_root, config.DATA_SUBDIR)
    pat = os.path.join(data_dir, config.PARQUET_GLOB)
    files = sorted(glob.glob(pat))
    if not files:
        raise RuntimeError(f"No Parquet files matched {pat}")
    return files


def run_one(project_root: str, files: List[str], condition: str, band: tuple, tag: str, do_plots: bool):
    psd_dir = os.path.join(project_root, "PSD")
    results_root = os.path.join(psd_dir, config.RESULTS_DIRNAME)
    plots_root = os.path.join(psd_dir, config.PLOTS_DIRNAME)

    run_results_dir = os.path.join(results_root, condition, tag)
    run_plots_dir = os.path.join(plots_root, condition, tag)

    print(f"\n=== PSD run: condition={condition} band={band} tag={tag} ===", flush=True)
    print(f"results -> {run_results_dir}", flush=True)

    summary = run_band(
        parquet_files=files,
        fit_band=band,
        band_tag=tag,
        condition=condition,
        out_dir=run_results_dir,
        categories=config.CATEGORIES,
        fs=config.FS,
        tau=config.TAU,
        min_win=config.MIN_WIN,
        welch_win_sec=config.WELCH_WIN_SEC,
        welch_overlap=config.WELCH_OVERLAP,
        n_fft=config.N_FFT,
        min_trials_per_contact=config.MIN_TRIALS_PER_CONTACT,
        min_r2=config.MIN_R2,
        verbose=True,
    )

    print(f"[summary] QC contacts: {summary['n_qc_contacts']} (subjects: {summary['n_subjects_qc']})", flush=True)

    if do_plots:
        f0 = config.DEFAULT_F0_BY_BAND.get(tag, 80.0)
        out_png = os.path.join(run_plots_dir, "psd_norm.png")
        title = f"Normalized PSD ({tag} Hz) — condition={condition}"
        plot_normalized_psd(
            run_results_dir,
            band_tag=tag,
            condition=condition,
            out_png=out_png,
            f0=f0,
            show_regression=True,
            title=title,
        )



def main(argv=None):
    parser = argparse.ArgumentParser(description="Run PSD pipeline (serial).")
    parser.add_argument("--conditions", nargs="+", default=["all"],
                        choices=["all", "ipsi", "contra"],
                        help="Which trial subsets to run.")
    parser.add_argument("--do-plots", action="store_true",
                        help="If set, generate normalized PSD plots for each run.")
    args = parser.parse_args(argv)

    project_root = project_root_from_this_file()
    files = find_parquet_files(project_root)

    print(f"[root] {project_root}", flush=True)
    print(f"[n_files] {len(files)}", flush=True)
    print(f"[conditions] {args.conditions}", flush=True)

    for condition in args.conditions:
        for band, tag in config.RUNS:
            run_one(project_root, files, condition, band, tag, args.do_plots)


if __name__ == "__main__":
    main()
