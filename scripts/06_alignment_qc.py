#!/usr/bin/env python
"""
Step 6: QC the MUSTANG structural alignment.

Two independent checks, matching the criteria discussed in the course:
  1. Pairwise RMSD outliers - structures whose average RMSD to all others
     is a statistical outlier (mean + 1.5*std).
  2. Broken cysteine framework - structures missing one or more of the
     canonical conserved cysteine columns (identified as columns where
     the majority of sequences have a Cys).

Input:  results/alignment/kunitz_12.afasta
        results/alignment/kunitz_12.rms_rot
Output: prints a report; does not auto-delete anything (human decides).

Usage:
    python scripts/06_alignment_qc.py
"""
import re
import numpy as np

AFASTA = "results/alignment/kunitz_12.afasta"
RMS_ROT = "results/alignment/kunitz_12.rms_rot"

CYS_MAJORITY_FRACTION = 0.6  # column counts as a "conserved Cys column" if >=60% of seqs have C there


def parse_afasta(path):
    """Parse MUSTANG's wrapped FASTA-like alignment format into {name: full_sequence}."""
    records = {}
    name = None
    seq_chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq_chunks)
                name = line[1:].strip()
                seq_chunks = []
            elif line.strip() == "":
                continue
            else:
                seq_chunks.append(line.strip())
        if name is not None:
            records[name] = "".join(seq_chunks)
    return records


def parse_rms_matrix(path):
    """Parse the RMSD matrix block and the ordered list of structure names from the header comments."""
    names = {}
    matrix_lines = []
    in_matrix = False
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^\s*Rotation matrix for struct (\d+) \((.+)\):", line)
            if m:
                names[int(m.group(1))] = m.group(2)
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

    # names dict may be incomplete if parsed before rotation blocks appear after matrix;
    # if empty, fall back to generic indices
    if not names:
        names = {i + 1: str(i + 1) for i in range(n)}
    ordered_names = [names[i + 1] for i in range(n)]
    return ordered_names, mat


def find_rmsd_outliers(names, mat):
    avg_rmsd = mat.sum(axis=1) / (mat.shape[1] - 1)
    mean, std = avg_rmsd.mean(), avg_rmsd.std()
    threshold = mean + 1.5 * std
    print(f"Average pairwise RMSD per structure (mean={mean:.3f}, std={std:.3f}, outlier threshold={threshold:.3f}):")
    outliers = []
    for name, val in sorted(zip(names, avg_rmsd), key=lambda x: -x[1]):
        flag = " <-- OUTLIER" if val > threshold else ""
        print(f"  {name:15s}  avg_rmsd={val:.3f}{flag}")
        if val > threshold:
            outliers.append(name)
    return outliers


def find_cysteine_breaks(records):
    names = list(records.keys())
    seqs = [records[n] for n in names]
    length = len(seqs[0])
    assert all(len(s) == length for s in seqs), "alignment sequences have unequal length!"

    # identify conserved Cys columns
    cys_columns = []
    for col in range(length):
        col_chars = [s[col] for s in seqs]
        frac_cys = col_chars.count("C") / len(col_chars)
        if frac_cys >= CYS_MAJORITY_FRACTION:
            cys_columns.append(col)

    print(f"\nIdentified {len(cys_columns)} conserved cysteine columns (>= {CYS_MAJORITY_FRACTION:.0%} of sequences have C): {cys_columns}")
    print("(Kunitz domain has 6 canonical disulfide-bonded cysteines - expect ~6 columns here)\n")

    broken = []
    print("Per-structure cysteine framework check:")
    for name, seq in zip(names, seqs):
        present = sum(1 for col in cys_columns if seq[col] == "C")
        missing = len(cys_columns) - present
        flag = " <-- INCOMPLETE CYS FRAMEWORK" if missing > 0 else ""
        print(f"  {name:15s}  {present}/{len(cys_columns)} conserved Cys present{flag}")
        if missing > 0:
            broken.append(name)
    return broken


def main():
    records = parse_afasta(AFASTA)
    print(f"Loaded {len(records)} aligned sequences from {AFASTA}\n")

    names, mat = parse_rms_matrix(RMS_ROT)
    rmsd_outliers = find_rmsd_outliers(names, mat)

    cys_broken = find_cysteine_breaks(records)

    print("\n=== SUMMARY ===")
    print(f"RMSD outliers (statistical): {rmsd_outliers if rmsd_outliers else 'none'}")
    print(f"Broken cysteine framework:   {cys_broken if cys_broken else 'none'}")
    flagged = set(rmsd_outliers) | set(cys_broken)
    print(f"\nCandidates for removal before final HMM build: {sorted(flagged) if flagged else 'none'}")
    print("Review manually before deciding - this is a recommendation, not an automatic filter.")


if __name__ == "__main__":
    main()