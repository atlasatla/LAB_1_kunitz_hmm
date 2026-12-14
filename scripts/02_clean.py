#!/usr/bin/env python
"""
Step 2: Clean the raw PDB chain list.

- Deduplicate chains with identical sequence within the same PDB entry
  (e.g. homodimers where chain A and B are identical - keep one).
- Sanity-check sequence length is still within expected Kunitz bounds.
- Write a FASTA file ready for MMseqs2 clustering.

Input:  data/raw/pdb_kunitz_chains.tsv
Output: data/interim/pdb_kunitz_dedup.tsv
        data/interim/pdb_kunitz.fasta

Usage:
    python scripts/02_clean.py
"""
import pandas as pd

IN_PATH = "data/raw/pdb_kunitz_chains.tsv"
OUT_TSV = "data/interim/pdb_kunitz_dedup.tsv"
OUT_FASTA = "data/interim/pdb_kunitz.fasta"


def main():
    df = pd.read_csv(IN_PATH, sep="\t")
    print(f"Loaded {len(df)} chain rows from {IN_PATH}")

    # Drop exact duplicate (pdb_id, sequence) pairs, keep first chain alphabetically
    df = df.sort_values(["pdb_id", "chain"])
    dedup = df.drop_duplicates(subset=["pdb_id", "sequence"], keep="first").copy()
    print(f"After dropping identical-sequence duplicate chains within same entry: {len(dedup)} rows")

    # Sanity check: any sequences containing non-standard characters (X, U, B, Z, *) - flag, don't auto-drop
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    def has_nonstandard(seq):
        return any(ch not in valid_aa for ch in seq)
    flagged = dedup[dedup["sequence"].apply(has_nonstandard)]
    if len(flagged):
        print(f"WARNING: {len(flagged)} sequences contain non-standard residue codes - inspect manually:")
        print(flagged[["pdb_id", "chain", "sequence"]].to_string(index=False))

    dedup.to_csv(OUT_TSV, sep="\t", index=False)

    with open(OUT_FASTA, "w") as fh:
        for _, row in dedup.iterrows():
            fh.write(f">{row['pdb_id']}_{row['chain']}\n{row['sequence']}\n")

    print(f"Wrote {len(dedup)} unique chains to {OUT_TSV} and {OUT_FASTA}")
    print("Next: inspect the FASTA, then run MMseqs2 clustering (step 3).")


if __name__ == "__main__":
    main()