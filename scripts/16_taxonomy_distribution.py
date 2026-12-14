#!/usr/bin/env python
"""
Step 16: Analyze the taxonomic distribution of the Kunitz domain across the
Swiss-Prot positive set, per the project spec requirement to "comment about
the distribution of the Kunitz domain" in Swiss-Prot.

Extracts NCBI taxonomy IDs (OX=) from the positives FASTA headers, queries
UniProt's taxonomy REST API in batches for lineage information, and
aggregates counts by broad taxonomic group.

Input:  data/uniprot/positives.fasta
Output: results/metrics/taxonomy_distribution.tsv
        results/model/fig5_taxonomy_distribution.png
        prints a summary table

Usage:
    python scripts/16_taxonomy_distribution.py
"""
import re
import time
from collections import Counter
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

POS_FASTA = "data/uniprot/positives.fasta"
OUT_TSV = "results/metrics/taxonomy_distribution.tsv"
OUT_FIG = "results/model/fig5_taxonomy_distribution.png"

TAXONOMY_URL = "https://rest.uniprot.org/taxonomy/{}.json"

GROUP_KEYWORDS = [
    ("Mammalia", "Mammalia"),
    ("Aves", "Aves"),
    ("Reptilia", ["Lepidosauria", "Serpentes", "Reptilia", "Sauria"]),
    ("Amphibia", "Amphibia"),
    ("Actinopterygii (fish)", "Actinopterygii"),
    ("Arachnida (ticks/mites)", "Arachnida"),
    ("Insecta", "Insecta"),
    ("Nematoda", "Nematoda"),
    ("Cnidaria (sea anemones)", "Cnidaria"),
    ("Mollusca (cone snails etc.)", "Mollusca"),
    ("Other invertebrates", None),
    ("Other/unclassified", None),
]


def get_taxids(fasta_path):
    entries = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                parts = line[1:].split("|")
                acc = parts[1] if len(parts) >= 2 else parts[0].split()[0]
                m = re.search(r"OX=(\d+)", line)
                taxid = m.group(1) if m else None
                entries.append((acc, taxid))
    return entries


def fetch_lineage(taxid, cache):
    if taxid in cache:
        return cache[taxid]
    try:
        resp = requests.get(TAXONOMY_URL.format(taxid), timeout=15)
        resp.raise_for_status()
        data = resp.json()
        lineage_names = [node.get("scientificName", "") for node in data.get("lineage", [])]
        lineage_names.append(data.get("scientificName", ""))
        lineage_str = " > ".join(lineage_names)
    except Exception as e:
        lineage_str = f"ERROR: {e}"
    cache[taxid] = lineage_str
    time.sleep(0.1)
    return lineage_str


def classify_lineage(lineage_str):
    for group_name, keywords in GROUP_KEYWORDS[:-2]:
        kw_list = keywords if isinstance(keywords, list) else [keywords]
        for kw in kw_list:
            if kw and kw in lineage_str:
                return group_name
    if "Metazoa" in lineage_str:
        return "Other invertebrates"
    return "Other/unclassified"


def main():
    entries = get_taxids(POS_FASTA)
    unique_taxids = sorted({t for _, t in entries if t})
    print(f"Loaded {len(entries)} positive sequences, {len(unique_taxids)} unique taxonomy IDs.")

    cache = {}
    print("Querying UniProt Taxonomy API for lineage (this may take a moment)...")
    for i, taxid in enumerate(unique_taxids):
        fetch_lineage(taxid, cache)
        if (i + 1) % 20 == 0:
            print(f"  ...{i + 1}/{len(unique_taxids)} taxids resolved")

    taxid_to_group = {t: classify_lineage(cache[t]) for t in unique_taxids}

    group_counts = Counter()
    for acc, taxid in entries:
        group = taxid_to_group.get(taxid, "Other/unclassified")
        group_counts[group] += 1

    with open(OUT_TSV, "w") as fh:
        fh.write("group\tcount\n")
        for group, count in group_counts.most_common():
            fh.write(f"{group}\t{count}\n")

    print("\n=== Taxonomic distribution of Kunitz domain (PF00014) in Swiss-Prot positives ===")
    for group, count in group_counts.most_common():
        pct = 100 * count / len(entries)
        print(f"  {group:35s} {count:4d}  ({pct:.1f}%)")
    print(f"\nWrote {OUT_TSV}")

    groups, counts = zip(*group_counts.most_common())
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.barh(groups, counts, color="steelblue")
    ax.set_xlabel("Number of Swiss-Prot positive sequences")
    ax.set_title(f"Figure 5 | Taxonomic distribution of the Kunitz domain\nin Swiss-Prot (PF00014, n={len(entries)})")
    ax.invert_yaxis()
    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=150)
    plt.close()
    print(f"Saved {OUT_FIG}")


if __name__ == "__main__":
    main()