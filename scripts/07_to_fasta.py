#!/usr/bin/env python
"""
Step 7: Convert MUSTANG's wrapped .afasta alignment into clean, single-line
aligned FASTA, ready for hmmbuild.

Input:  results/alignment/kunitz_12.afasta
Output: results/alignment/kunitz_12_clean.fasta

Usage:
    python scripts/07_to_fasta.py
"""

AFASTA_IN = "results/alignment/kunitz_12.afasta"
FASTA_OUT = "results/alignment/kunitz_12_clean.fasta"


def parse_afasta(path):
    records = {}
    order = []
    name = None
    seq_chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq_chunks)
                name = line[1:].strip()
                order.append(name)
                seq_chunks = []
            elif line.strip() == "":
                continue
            else:
                seq_chunks.append(line.strip())
        if name is not None:
            records[name] = "".join(seq_chunks)
    return order, records


def main():
    order, records = parse_afasta(AFASTA_IN)
    lengths = {len(seq) for seq in records.values()}
    print(f"Loaded {len(records)} sequences, alignment length(s) seen: {lengths}")
    assert len(lengths) == 1, "Sequences have unequal length - alignment is broken!"

    with open(FASTA_OUT, "w") as fh:
        for name in order:
            # strip the trailing ".pdb" from headers for cleanliness
            clean_name = name[:-4] if name.endswith(".pdb") else name
            fh.write(f">{clean_name}\n{records[name]}\n")

    print(f"Wrote clean single-line FASTA to {FASTA_OUT}")
    print("Next: hmmbuild results/model/kunitz.hmm results/alignment/kunitz_12_clean.fasta")


if __name__ == "__main__":
    main()