#!/usr/bin/env python
"""
Step 10: Download the Swiss-Prot benchmark sets from UniProt REST API.

Positives: reviewed (Swiss-Prot) entries annotated with Pfam PF00014.
Negatives: reviewed (Swiss-Prot) entries NOT annotated with PF00014.

Uses the UniProt REST 'stream' endpoint (no pagination needed, returns
the full result set in one streamed response) in FASTA format.

Output: data/uniprot/positives.fasta
        data/uniprot/negatives.fasta

Usage:
    python scripts/10_fetch_swissprot.py
"""
import requests

BASE_URL = "https://rest.uniprot.org/uniprotkb/stream"

POS_QUERY = "(xref:pfam-PF00014) AND (reviewed:true)"
NEG_QUERY = "NOT (xref:pfam-PF00014) AND (reviewed:true)"


def fetch(query, out_path):
    params = {
        "query": query,
        "format": "fasta",
        "compressed": "false",
    }
    print(f"Requesting: {query}")
    with requests.get(BASE_URL, params=params, stream=True, timeout=600) as resp:
        print(f"  HTTP status: {resp.status_code}")
        resp.raise_for_status()
        total_bytes = 0
        with open(out_path, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
                total_bytes += len(chunk)
        print(f"  Wrote {total_bytes / 1e6:.1f} MB to {out_path}")


def count_seqs(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def main():
    fetch(POS_QUERY, "data/uniprot/positives.fasta")
    n_pos = count_seqs("data/uniprot/positives.fasta")
    print(f"Positives: {n_pos} sequences\n")

    fetch(NEG_QUERY, "data/uniprot/negatives.fasta")
    n_neg = count_seqs("data/uniprot/negatives.fasta")
    print(f"Negatives: {n_neg} sequences\n")

    print(f"Done. {n_pos} positives, {n_neg} negatives.")


if __name__ == "__main__":
    main()