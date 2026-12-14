#!/usr/bin/env python
"""
Step 7b: Strip alignment gaps from the clean aligned FASTA to produce
plain (ungapped) sequences, suitable as a hmmsearch query database
for the self-consistency check.

Input:  results/alignment/kunitz_12_clean.fasta
Output: results/alignment/kunitz_12_ungapped.fasta

Usage:
    python scripts/07b_strip_gaps.py
"""

IN_PATH = "results/alignment/kunitz_12_clean.fasta"
OUT_PATH = "results/alignment/kunitz_12_ungapped.fasta"


def main():
    with open(IN_PATH) as fin, open(OUT_PATH, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                fout.write(line)
            else:
                fout.write(line.replace("-", ""))
    print(f"Wrote ungapped sequences to {OUT_PATH}")


if __name__ == "__main__":
    main()