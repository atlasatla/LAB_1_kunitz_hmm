#!/usr/bin/env python
"""
Step 9: Generate a sequence logo from the curated structural alignment,
to visually verify conservation of the six canonical cysteines.

Input:  results/alignment/kunitz_12_clean.fasta
Output: results/model/kunitz_logo.png

Usage:
    python scripts/09_logo.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import logomaker
import pandas as pd

FASTA_IN = "results/alignment/kunitz_12_clean.fasta"
OUT_PNG = "results/model/kunitz_logo.png"


def parse_fasta(path):
    seqs = []
    with open(path) as fh:
        seq = []
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    seqs.append("".join(seq))
                seq = []
            else:
                seq.append(line)
        if seq:
            seqs.append("".join(seq))
    return seqs


def main():
    seqs = parse_fasta(FASTA_IN)
    length = len(seqs[0])
    assert all(len(s) == length for s in seqs)

    counts_df = logomaker.alignment_to_matrix(seqs, to_type="counts")
    # logomaker expects gap-free counting per position; '-' rows will be dropped automatically
    # if '-' present as a symbol, drop that column
    if "-" in counts_df.columns:
        counts_df = counts_df.drop(columns=["-"])

    fig, ax = plt.subplots(figsize=(16, 4))
    logo = logomaker.Logo(counts_df, ax=ax, color_scheme="chemistry")
    ax.set_title("Kunitz domain structural alignment - sequence logo (n=12)")
    ax.set_xlabel("Alignment position")
    ax.set_ylabel("Count")
    plt.tight_layout()
    plt.savefig(OUT_PNG, dpi=150)
    print(f"Saved logo to {OUT_PNG}")

    # print positions where Cys is the majority residue, for a quick sanity check
    if "C" in counts_df.columns:
        cys_positions = counts_df.index[counts_df["C"] >= counts_df.sum(axis=1) * 0.5].tolist()
        print(f"Positions where Cys is present in >=50% of sequences: {cys_positions}")


if __name__ == "__main__":
    main()