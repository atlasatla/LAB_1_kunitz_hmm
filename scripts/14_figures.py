#!/usr/bin/env python
"""
Step 14: Generate report figures.

Fig 1: Pairwise RMSD heatmaps, before (18 structures) and after (12 structures)
       outlier removal - side by side.
Fig 2: Pairwise sequence identity matrix for the final 12 structures.
Fig 3: MCC vs E-value threshold curve (raw and leak-free benchmark).

Input:  results/alignment/kunitz_18.rms_rot
        results/alignment/kunitz_12.rms_rot
        results/alignment/kunitz_12_clean.fasta
        results/metrics/threshold_scan.tsv
        results/metrics/leak_free_threshold_scan.tsv
Output: results/model/fig1_rmsd_heatmaps.png
        results/model/fig2_identity_matrix.png
        results/model/fig3_mcc_threshold.png

Usage:
    python scripts/14_figures.py
"""
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RMS_18 = "results/alignment/kunitz_18.rms_rot"
RMS_12 = "results/alignment/kunitz_12.rms_rot"
FASTA_12 = "results/alignment/kunitz_12_clean.fasta"
SCAN_RAW = "results/metrics/threshold_scan.tsv"
SCAN_LEAKFREE = "results/metrics/leak_free_threshold_scan.tsv"

OUT_FIG1 = "results/model/fig1_rmsd_heatmaps.png"
OUT_FIG2 = "results/model/fig2_identity_matrix.png"
OUT_FIG3 = "results/model/fig3_mcc_threshold.png"


def parse_rms_matrix(path):
    """Parse the RMSD matrix block and ordered structure names."""
    names = {}
    matrix_lines = []
    in_matrix = False
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^\s*Rotation matrix for struct (\d+) \((.+)\):", line)
            if m:
                names[int(m.group(1))] = m.group(2).replace(".pdb", "")
                continue
            if line.startswith("RMSD matrix"):
                in_matrix = True
                continue
            if in_matrix:
                if re.match(r"^\s*\d+\|", line):
                    row = line.split("|", 1)[1].split()
                    matrix_lines.append(row)
                elif line.strip() == "" and matrix_lines:
                    in_matrix = False

    n = len(matrix_lines)
    mat = np.zeros((n, n))
    for i, row in enumerate(matrix_lines):
        for j, val in enumerate(row):
            mat[i, j] = 0.0 if val == "---" else float(val)

    if not names:
        names = {i + 1: str(i + 1) for i in range(n)}
    ordered_names = [names[i + 1] for i in range(n)]
    return ordered_names, mat


def plot_rmsd_heatmaps():
    names18, mat18 = parse_rms_matrix(RMS_18)
    names12, mat12 = parse_rms_matrix(RMS_12)

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    for ax, names, mat, title in [
        (axes[0], names18, mat18, f"A) Before outlier removal (n={len(names18)})"),
        (axes[1], names12, mat12, f"B) After outlier removal (n={len(names12)})"),
    ]:
        im = ax.imshow(mat, cmap="viridis", vmin=0, vmax=1.15)
        ax.set_xticks(range(len(names)))
        ax.set_yticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=7)
        ax.set_yticklabels(names, fontsize=7)
        ax.set_title(title)
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("RMSD (\u00c5)")

    plt.suptitle("Figure 1 | Pairwise RMSD heatmaps before and after structural outlier removal")
    plt.tight_layout()
    plt.savefig(OUT_FIG1, dpi=150)
    plt.close()
    print(f"Saved {OUT_FIG1}")


def parse_fasta(path):
    names, seqs = [], []
    with open(path) as fh:
        seq = []
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    seqs.append("".join(seq))
                names.append(line[1:])
                seq = []
            else:
                seq.append(line)
        if seq:
            seqs.append("".join(seq))
    return names, seqs


def pairwise_identity(seq_a, seq_b):
    """Fractional identity over aligned columns, excluding columns that are
    gap in BOTH sequences (standard MSA-based identity convention)."""
    matches = 0
    aligned_len = 0
    for a, b in zip(seq_a, seq_b):
        if a == "-" and b == "-":
            continue
        aligned_len += 1
        if a == b and a != "-":
            matches += 1
    return matches / aligned_len if aligned_len else 0.0


def plot_identity_matrix():
    names, seqs = parse_fasta(FASTA_12)
    n = len(names)
    mat = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            mat[i, j] = pairwise_identity(seqs[i], seqs[j])

    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(names, rotation=90, fontsize=8)
    ax.set_yticklabels(names, fontsize=8)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center",
                     fontsize=6, color="white" if mat[i, j] > 0.5 else "black")
    ax.set_title(f"Figure 2 | Pairwise sequence identity matrix (n={n})")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Fractional identity")
    plt.tight_layout()
    plt.savefig(OUT_FIG2, dpi=150)
    plt.close()
    print(f"Saved {OUT_FIG2}")


def parse_scan(path):
    thresholds, mccs = [], []
    with open(path) as fh:
        next(fh)
        for line in fh:
            fields = line.strip().split("\t")
            thresholds.append(float(fields[0]))
            mccs.append(float(fields[-1]))
    return thresholds, mccs


def plot_mcc_curve():
    thr_raw, mcc_raw = parse_scan(SCAN_RAW)
    thr_clean, mcc_clean = parse_scan(SCAN_LEAKFREE)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(thr_raw, mcc_raw, marker="o", label="Raw benchmark (398 pos)")
    ax.plot(thr_clean, mcc_clean, marker="s", linestyle="--", label="Leak-free benchmark (392 pos)")
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_xlabel("E-value threshold (log scale)")
    ax.set_ylabel("Matthews Correlation Coefficient (MCC)")
    ax.set_title("Figure 3 | MCC vs E-value threshold")
    ax.legend()
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(OUT_FIG3, dpi=150)
    plt.close()
    print(f"Saved {OUT_FIG3}")


def main():
    plot_rmsd_heatmaps()
    plot_identity_matrix()
    plot_mcc_curve()


if __name__ == "__main__":
    main()