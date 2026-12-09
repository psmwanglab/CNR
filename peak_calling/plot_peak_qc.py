#!/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python
"""
plot_peak_qc.py — QC figures for the CUT&RUN peak calling pipeline.

Reads the tables written by steps 1-3 and draws three figures (PDF + PNG):

  1. fragment_length_distribution
       x-axis: fragment length (bp, linear, 0 to MAX observed, capped at 1000)
       y-axis: fraction of fragments at that length (linear; each sample's
               histogram is divided by its total so depths are comparable)
       Expect a mono-nucleosome peak near ~150 bp; TF-like targets add a
       sub-nucleosomal (<120 bp) shoulder.
  2. peak_counts
       x-axis: target sample;  y-axis: number of peaks (log10 scale, since
       SEACR relaxed and MACS3 can differ by orders of magnitude)
       one bar per caller.
  3. frip
       x-axis: target sample;  y-axis: FRiP = fraction of target fragments
       that overlap a peak (linear, 0-1). Dashed line at 0.05 marks a common
       rule-of-thumb lower bound for usable enrichment.

All text uses Arial (falls back with a warning if Arial is not installed).

Usage:
    python plot_peak_qc.py --qc-dir OUTDIR/04_qc --genome Ascaris
"""
import argparse
import glob
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")  # no display on HPC compute nodes
import matplotlib.pyplot as plt
from matplotlib import font_manager
import pandas as pd

# ---------------------------------------------------------------------------
# Font: Arial everywhere. Check it is actually available, otherwise matplotlib
# silently substitutes DejaVu Sans.
# ---------------------------------------------------------------------------
available = {f.name for f in font_manager.fontManager.ttflist}
if "Arial" not in available:
    warnings.warn("Arial not found by matplotlib; figures will use a fallback font. "
                  "Install it (e.g. conda install -c conda-forge mscorefonts) and clear ~/.cache/matplotlib.")
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,   # embed TrueType so text stays editable in Illustrator
    "ps.fonttype": 42,
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Fixed caller order + colours so figures look the same across runs.
CALLER_ORDER = ["seacr_stringent", "seacr_relaxed", "macs3_narrow", "macs3_broad"]
CALLER_COLOURS = {"seacr_stringent": "#1b6ca8", "seacr_relaxed": "#7fb3d5",
                  "macs3_narrow": "#c0392b", "macs3_broad": "#f1948a"}


def save(fig, out_base):
    """Save a figure as both PDF (vector, for papers) and PNG (quick look)."""
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_base}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[plot] wrote {out_base}.pdf/.png")


def plot_fragment_lengths(qc_dir, genome, out_dir):
    files = sorted(glob.glob(os.path.join(qc_dir, "prep", "*.fragment_lengths.tsv")))
    if not files:
        print("[plot] no fragment length histograms found; skipping")
        return
    fig, ax = plt.subplots(figsize=(5, 3.2))
    for f in files:
        sample = os.path.basename(f).replace(".fragment_lengths.tsv", "")
        h = pd.read_csv(f, sep="\t", header=None, names=["length", "count"])
        # Validation: lengths positive, counts positive integers.
        assert (h["length"] >= 0).all() and (h["count"] > 0).all(), f"bad histogram: {f}"
        frac = h["count"] / h["count"].sum()
        ax.plot(h["length"], frac, lw=0.9, label=sample)
    ax.set_xlim(0, min(1000, ax.get_xlim()[1]))
    ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Fraction of fragments")
    ax.set_title(f"{genome}: fragment length distribution")
    ax.legend(fontsize=6, frameon=False, ncol=2)
    save(fig, os.path.join(out_dir, "fragment_length_distribution"))


def plot_peaks(qc_dir, genome, out_dir):
    path = os.path.join(qc_dir, "summary_peaks.tsv")
    if not os.path.exists(path):
        print("[plot] summary_peaks.tsv missing; skipping peak plots")
        return
    df = pd.read_csv(path, sep="\t")
    # Validation checkpoint: expected columns + value ranges.
    needed = {"sample_id", "caller", "n_peaks", "frip"}
    missing = needed - set(df.columns)
    assert not missing, f"summary_peaks.tsv lacks columns: {missing}"
    assert df["frip"].between(0, 1).all(), "FRiP values outside [0, 1]"
    assert df["caller"].astype(str).str.match(r"^(seacr|macs3)_").all(), \
        "unexpected caller names: columns may be shifted in summary_peaks.tsv"
    print(f"[plot] peak summary: {df.shape[0]} rows, {df['sample_id'].nunique()} samples, "
          f"callers = {sorted(map(str, df['caller'].unique()))}")

    callers = [c for c in CALLER_ORDER if c in set(df["caller"])]
    samples = list(dict.fromkeys(df["sample_id"]))  # keep sheet order
    n_c = len(callers)
    width = 0.8 / max(n_c, 1)

    for metric, ylabel, fname, logy in [
        ("n_peaks", "Number of peaks (log scale)", "peak_counts", True),
        ("frip", "FRiP (fraction of fragments in peaks)", "frip", False),
    ]:
        fig, ax = plt.subplots(figsize=(max(4, 0.6 * len(samples) * n_c / 2 + 2), 3.4))
        for i, c in enumerate(callers):
            sub = df[df["caller"] == c].set_index("sample_id").reindex(samples)
            x = [j + (i - (n_c - 1) / 2) * width for j in range(len(samples))]
            vals = sub[metric].fillna(0)
            if logy:
                vals = vals.clip(lower=0.9)  # log axis cannot show 0; 0 peaks sits at the floor
            ax.bar(x, vals, width=width, color=CALLER_COLOURS.get(c, "grey"), label=c)
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples, rotation=45, ha="right")
        ax.set_ylabel(ylabel)
        ax.set_xlabel("Target sample")
        if logy:
            ax.set_yscale("log")
        else:
            ax.set_ylim(0, 1)
            ax.axhline(0.05, ls="--", lw=0.7, color="black")
            ax.text(len(samples) - 0.5, 0.06, "FRiP = 0.05", ha="right", fontsize=7)
        ax.set_title(f"{genome}: {fname.replace('_', ' ')}")
        ax.legend(fontsize=7, frameon=False)
        save(fig, os.path.join(out_dir, fname))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qc-dir", required=True, help="OUTDIR/04_qc")
    ap.add_argument("--genome", default="genome", help="label for figure titles")
    args = ap.parse_args()
    if not os.path.isdir(args.qc_dir):
        sys.exit(f"QC directory not found: {args.qc_dir}")
    out_dir = os.path.join(args.qc_dir, "figures")
    os.makedirs(out_dir, exist_ok=True)
    plot_fragment_lengths(args.qc_dir, args.genome, out_dir)
    plot_peaks(args.qc_dir, args.genome, out_dir)


if __name__ == "__main__":
    main()
