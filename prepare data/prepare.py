#!/usr/bin/env python3
"""
prepare.py

Convert iEEG MATLAB v7.3 trial files (S*_trials_trg.mat)
into long-format Parquet files iEEG_long_S*.parquet,
with contact categories from labels_Abstract/EffectorSelective.mat.

Long schema (per row):
    subject   (string)
    contact   (string)
    category  (string)  # Abstract / EffectorSelective / Both / Unclassified
    trial     (int32)
    time      (float64)
    HFA       (float32)
    stim_code (float64)
    RT        (float64)
    correct   (int32)
    side      (string)
    coherence_value (float64)
    coherence_bin   (string)
    effector        (string)
"""

import os
import re
import numpy as np
import pandas as pd
import h5py
import scipy.io as sio
import pyarrow as pa
import pyarrow.parquet as pq


# ============================================================
# Helper functions
# ============================================================

def clean_label(s: str) -> str:
    """Remove embedded nulls and surrounding whitespace from a string."""
    if isinstance(s, bytes):
        s = s.decode(errors="ignore")
    if not isinstance(s, str):
        return s
    return s.replace("\x00", "").strip()


def load_label_set(path: str) -> set:
    """
    Load a .mat file containing a vector of strings like 'S1-RIa2', 'S1-RFi16', ...
    We ignore variable names and just take the first non-internal array.
    Returns a set of Python strings.
    """
    m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    # take first non-__* variable
    for k, v in m.items():
        if k.startswith("__"):
            continue
        arr = np.atleast_1d(v).tolist()
        return set(str(x) for x in arr)
    return set()

def load_labels_v73(label_dataset):
    """
    Decode MATLAB v7.3 label cell-array stored as UTF-16LE char arrays.
    Returns list of proper strings: 'RDa1', 'RFi16', ...
    """
    raw = label_dataset[()]                  # (1, n_labels)
    flat = raw.reshape(-1)
    labels = []

    for ref in flat:
        obj = label_dataset.file[ref]        # dereference
        arr = np.array(obj[()]).reshape(-1)  # vector of uint16 values
        # decode as UTF-16LE
        s = arr.tobytes().decode("utf-16-le").strip("\x00")
        labels.append(normalize_contact(s))

    return labels



def decode_side(c):
    """Map stimulus code to 'left_side' / 'right_side' / None."""
    try:
        c = int(c)
    except Exception:
        return None
    if 101 <= c <= 104:
        return "left_side"
    if 105 <= c <= 108:
        return "right_side"
    return None


def decode_coh_bin(c):
    """Map stimulus code to 'low' / 'high' / None."""
    try:
        c = int(c)
    except Exception:
        return None
    if c in {101, 102, 105, 106}:
        return "low"
    if c in {103, 104, 107, 108}:
        return "high"
    return None


def decode_effector(b):
    """Map button code to 'left_hand' / 'right_hand' / None."""
    try:
        b = int(b)
    except Exception:
        return None
    if b == 1:
        return "left_hand"
    if b == 3:
        return "right_hand"
    return None


# ============================================================
# Per-subject processing
# ============================================================

def classify_contact(subj: str, ch: str, abs_set: set, eff_set: set) -> str:
    """
    Return category string for a contact:
        - 'Both' if in both label sets
        - 'Abstract' if only in abs_set
        - 'EffectorSelective' if only in eff_set
        - 'Unclassified' otherwise
    """
    key = f"{subj}-{ch}"
    in_abs = key in abs_set
    in_eff = key in eff_set
    if in_abs and in_eff:
        return "Both"
    if in_abs:
        return "Abstract"
    if in_eff:
        return "EffectorSelective"
    return "Unclassified"


def summarize_categories(subj: str, labels: list, abs_set: set, eff_set: set):
    """Print number of contacts per category for this subject."""
    counts = {"Abstract": 0, "EffectorSelective": 0, "Both": 0, "Unclassified": 0}
    for ch in labels:
        cat = classify_contact(subj, ch, abs_set, eff_set)
        counts[cat] += 1

    print(f"  Contact categories for {subj}:")
    for k in ["Abstract", "EffectorSelective", "Both", "Unclassified"]:
        print(f"    {k:17s}: {counts[k]}")


def process_subject_mat(mat_path: str, out_file: str, abs_set: set, eff_set: set):
    subj_match = re.search(r"(S\d{1,2})", os.path.basename(mat_path))
    if not subj_match:
        raise ValueError(f"Cannot extract subject ID from {mat_path}")
    subj = subj_match.group(1)

    print(f"\n=== Processing {subj} ===")
    print(f"  Input MAT:    {mat_path}")
    print(f"  Output Parq:  {out_file}")

    # --------------------------------------------------------
    # 1) Read MATLAB HDF5 (v7.3) structure
    # --------------------------------------------------------
    with h5py.File(mat_path, "r") as f:
        grp = f["trials"]

        # Labels
        labels = load_labels_v73(grp["label"])
        n_channels = len(labels)
        print(f"  Channels: {n_channels}")

        # Time vector
        time = grp["time"][()].reshape(-1)
        n_time = len(time)
        print(f"  Time points per trial: {n_time}")

        # Trialinfo (7 x n_trials or n_trials x 7)
        trialinfo = grp["trialinfo"][()]
        if trialinfo.shape[0] == 7:
            trialinfo = trialinfo.T
        n_trials = trialinfo.shape[0]
        print(f"  Trials: {n_trials}")

        stim = trialinfo[:, 0]
        RT = trialinfo[:, 1]
        correct = trialinfo[:, 2].astype(int)
        coh_value = trialinfo[:, 5]
        button = trialinfo[:, 6]

        side = np.array([decode_side(x) for x in stim], dtype=object)
        coh_bin = np.array([decode_coh_bin(x) for x in stim], dtype=object)
        effector = np.array([decode_effector(x) for x in button], dtype=object)

        # HFA data: stored (time, channels, trials) → transpose to (trials, channels, time)
        H = grp["trial"][()]
        if H.shape == (n_time, n_channels, n_trials):
            H = np.transpose(H, (2, 1, 0))
        elif H.shape == (n_trials, n_channels, n_time):
            pass  # already in desired shape
        else:
            raise ValueError(f"Unexpected trial data shape {H.shape}")

    # Category summary
    summarize_categories(subj, labels, abs_set, eff_set)

    # --------------------------------------------------------
    # 2) Parquet schema & writer
    # --------------------------------------------------------
    schema = pa.schema([
        ("subject", pa.string()),
        ("contact", pa.string()),
        ("category", pa.string()),

        ("trial", pa.int32()),
        ("time", pa.float64()),
        ("HFA", pa.float32()),

        ("stim_code", pa.float64()),
        ("RT", pa.float64()),
        ("correct", pa.int32()),
        ("side", pa.string()),
        ("coherence_value", pa.float64()),
        ("coherence_bin", pa.string()),
        ("effector", pa.string()),
    ])

    writer = pq.ParquetWriter(out_file, schema=schema)

    # --------------------------------------------------------
    # 3) Streaming export (trial x channel)
    # --------------------------------------------------------
    batch_size = 40  # trials per progress chunk; memory stays small because we write per contact

    for t0 in range(0, n_trials, batch_size):
        t1 = min(t0 + batch_size, n_trials)
        print(f"  Writing trials {t0}–{t1} ...")

        for t in range(t0, t1):
            stim_t = stim[t]
            RT_t = RT[t]
            correct_t = correct[t]
            side_t = side[t]
            coh_value_t = coh_value[t]
            coh_bin_t = coh_bin[t]
            effector_t = effector[t]

            for ch_idx, ch_name in enumerate(labels):
                ch = ch_name  # already cleaned

                category = classify_contact(subj, ch, abs_set, eff_set)

                hvec = H[t, ch_idx, :].astype(np.float32)

                df = pd.DataFrame({
                    "subject": subj,
                    "contact": ch,
                    "category": category,

                    "trial": t,
                    "time": time,
                    "HFA": hvec,

                    "stim_code": stim_t,
                    "RT": RT_t,
                    "correct": correct_t,
                    "side": side_t,
                    "coherence_value": coh_value_t,
                    "coherence_bin": coh_bin_t,
                    "effector": effector_t,
                })

                table = pa.Table.from_pandas(df, schema=schema)
                writer.write_table(table)

    writer.close()
    print(f"✔ Saved long parquet for {subj}: {out_file}")


# ============================================================
# Main script body (no __main__ guard, so it runs in Emacs, etc.)
# ============================================================

# Determine base directory (this file's directory if possible, else CWD)
BASE_DIR = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()

# Folder containing S*_trials_trg.mat and the two label files
ROOT = os.path.join(BASE_DIR, "iEEG", "data", "data_unfiltered")

print("Base directory:", BASE_DIR)
print("ROOT (data_unfiltered):", ROOT)

# Load label sets (these sit in ROOT)
abs_path = os.path.join(ROOT, "labels_Abstract.mat")
eff_path = os.path.join(ROOT, "labels_EffectorSelective.mat")

print("Loading Abstract labels from:", abs_path)
abs_set = load_label_set(abs_path)

print("Loading EffectorSelective labels from:", eff_path)
eff_set = load_label_set(eff_path)

print(f"Loaded {len(abs_set)} Abstract and {len(eff_set)} EffectorSelective labels.")

# Subject list from ROOT
subjects = sorted([
    re.match(r"(S\d{1,2})_trials_trg\.mat$", f).group(1)
    for f in os.listdir(ROOT)
    if re.match(r"S\d{1,2}_trials_trg\.mat$", f)
])

print(f"Found subjects: {subjects}")

for subj in subjects:
    mat_path = os.path.join(ROOT, f"{subj}_trials_trg.mat")
    out_file = os.path.join(ROOT, f"iEEG_long_{subj}.parquet")

    if os.path.exists(out_file):
        print(f"\nSkipping {subj}: {out_file} already exists.")
        continue

    process_subject_mat(mat_path, out_file, abs_set, eff_set)
