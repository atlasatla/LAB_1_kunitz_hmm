#!/usr/bin/env python
"""
Step 13: Check for overlap between the 12 PDB structures used to train the
HMM and the 398 UniProt/Swiss-Prot positives used for benchmarking.

Per the project spec: "the positive test set should exclude the training
data." This maps each training PDB entry to its corresponding UniProt
accession(s) via the RCSB polymer_entity_align GraphQL field, and checks
whether any of those accessions appear in the benchmark positive set.

Input:  data/pdb/chains_filtered/*.pdb          (the 12 training PDB IDs)
        data/uniprot/positives.fasta            (398 benchmark positives)
Output: prints a report; does not modify any existing results.

Usage:
    python scripts/13_check_train_test_overlap.py
"""
import glob
import os
import requests

DATA_URL = "https://data.rcsb.org/graphql"
CHAINS_DIR = "data/pdb/chains_filtered"
POS_FASTA = "data/uniprot/positives.fasta"


def get_training_pdb_ids():
    files = glob.glob(os.path.join(CHAINS_DIR, "*.pdb"))
    ids = sorted({os.path.basename(f).split("_")[0] for f in files})
    return ids


def get_uniprot_accessions_for_pdb(pdb_ids):
    """Query RCSB for UniProt accession cross-references for each PDB entry."""
    gql_query = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        polymer_entities {
          rcsb_polymer_entity_align {
            reference_database_name
            reference_database_accession
          }
        }
      }
    }
    """
    resp = requests.post(DATA_URL, json={"query": gql_query, "variables": {"ids": pdb_ids}}, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    if "errors" in data:
        print("GraphQL errors:", data["errors"])

    mapping = {}
    for entry in data.get("data", {}).get("entries", []) or []:
        pdb_id = entry["rcsb_id"]
        accs = set()
        for pe in entry.get("polymer_entities") or []:
            for align in pe.get("rcsb_polymer_entity_align") or []:
                if align["reference_database_name"] == "UniProt":
                    accs.add(align["reference_database_accession"])
        mapping[pdb_id] = accs
    return mapping


def get_benchmark_positive_ids(fasta_path):
    ids = set()
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                parts = line[1:].split("|")
                acc = parts[1] if len(parts) >= 2 else parts[0].split()[0]
                ids.add(acc)
    return ids


def main():
    training_pdb_ids = get_training_pdb_ids()
    print(f"Training PDB IDs ({len(training_pdb_ids)}): {training_pdb_ids}\n")

    print("Querying RCSB for UniProt cross-references...")
    mapping = get_uniprot_accessions_for_pdb(training_pdb_ids)

    benchmark_positives = get_benchmark_positive_ids(POS_FASTA)
    print(f"Loaded {len(benchmark_positives)} benchmark positive UniProt accessions.\n")

    print("=== PDB -> UniProt mapping and overlap check ===")
    any_overlap = False
    for pdb_id in training_pdb_ids:
        accs = mapping.get(pdb_id, set())
        overlap = accs & benchmark_positives
        flag = " <-- OVERLAP WITH BENCHMARK POSITIVES" if overlap else ""
        print(f"  {pdb_id}: UniProt accessions = {sorted(accs) if accs else 'none found'}{flag}")
        if overlap:
            any_overlap = True
            print(f"      overlapping accession(s): {sorted(overlap)}")

    print("\n=== SUMMARY ===")
    if any_overlap:
        print("WARNING: some training structures map to UniProt accessions present in the")
        print("benchmark positive set. Consider excluding these accessions from the positive")
        print("set before reporting final performance, to avoid the model 'recognizing itself'.")
    else:
        print("No overlap found: none of the 12 training PDB structures map to UniProt")
        print("accessions present in the 398 benchmark positives. Train/test separation is clean.")


if __name__ == "__main__":
    main()