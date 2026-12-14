#!/usr/bin/env python
"""
Step 1: Query RCSB PDB Search API for Kunitz/BPTI domain (PF00014) structures.

Filters:
  - Pfam annotation PF00014
  - Experimental method: X-ray diffraction
  - Resolution < 3.5 A
  - Polymer entity sequence length between 40 and 80 residues

Output: data/raw/pdb_kunitz_hits.json  (raw API response)
        data/raw/pdb_kunitz_chains.tsv (id, chain, length, resolution, sequence)

Usage:
    python scripts/01_fetch_pdb.py
"""
import json
import sys
import time
import requests

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_URL = "https://data.rcsb.org/graphql"

RESOLUTION_MAX = 3.5
LEN_MIN = 40
LEN_MAX = 80


def build_search_query():
    """RCSB Search API (JSON, not GraphQL) - returns list of matching entry/entity IDs."""
    return {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_annotation.annotation_id",
                        "operator": "exact_match",
                        "value": "PF00014",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less",
                        "value": RESOLUTION_MAX,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "entity_poly.rcsb_sample_sequence_length",
                        "operator": "range",
                        "value": {"from": LEN_MIN, "to": LEN_MAX, "include_lower": True, "include_upper": True},
                    },
                },
            ],
        },
        "return_type": "polymer_entity",
        "request_options": {
            "results_content_type": ["experimental"],
            "return_all_hits": True,
        },
    }


def fetch_entity_details(entity_ids, batch_size=50):
    """Fetch chain, sequence, resolution info for a list of polymer entity IDs via GraphQL."""
    results = []
    gql_query = """
    query($ids: [String!]!) {
      polymer_entities(entity_ids: $ids) {
        rcsb_id
        entity_poly {
          pdbx_seq_one_letter_code_can
          rcsb_sample_sequence_length
        }
        rcsb_polymer_entity_container_identifiers {
          auth_asym_ids
          entry_id
        }
        polymer_entity_instances {
          rcsb_polymer_entity_instance_container_identifiers {
            auth_asym_id
          }
        }
      }
    }
    """
    for i in range(0, len(entity_ids), batch_size):
        batch = entity_ids[i : i + batch_size]
        resp = requests.post(DATA_URL, json={"query": gql_query, "variables": {"ids": batch}}, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        if "errors" in data:
            print("GraphQL errors:", data["errors"], file=sys.stderr)
        results.extend(data.get("data", {}).get("polymer_entities", []) or [])
        time.sleep(0.2)  # be polite to the API
    return results


def main():
    print("Querying RCSB Search API for PF00014 structures...")
    search_payload = build_search_query()
    resp = requests.post(SEARCH_URL, json=search_payload, timeout=30)
    print(f"HTTP status: {resp.status_code}")
    print(f"Response headers: {dict(resp.headers)}")
    print(f"Response body (first 1000 chars): {resp.text[:1000]!r}")
    resp.raise_for_status()
    search_result = resp.json()

    with open("data/raw/pdb_kunitz_search_result.json", "w") as fh:
        json.dump(search_result, fh, indent=2)

    hits = search_result.get("result_set", [])
    entity_ids = [h["identifier"] for h in hits]
    print(f"Found {len(entity_ids)} polymer entities matching filters.")

    if not entity_ids:
        print("No hits - check filters or network.", file=sys.stderr)
        sys.exit(1)

    print("Fetching chain/sequence details via GraphQL...")
    details = fetch_entity_details(entity_ids)

    with open("data/raw/pdb_kunitz_entities_raw.json", "w") as fh:
        json.dump(details, fh, indent=2)

    rows = []
    for ent in details:
        entry_id = ent["rcsb_polymer_entity_container_identifiers"]["entry_id"]
        seq = ent["entity_poly"]["pdbx_seq_one_letter_code_can"]
        length = ent["entity_poly"]["rcsb_sample_sequence_length"]
        chains = ent["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
        for chain in chains:
            rows.append(f"{entry_id}\t{chain}\t{length}\t{seq}")

    out_path = "data/raw/pdb_kunitz_chains.tsv"
    with open(out_path, "w") as fh:
        fh.write("pdb_id\tchain\tlength\tsequence\n")
        fh.write("\n".join(rows) + "\n")

    print(f"Wrote {len(rows)} chain rows to {out_path}")
    print("Done. Inspect data/raw/pdb_kunitz_chains.tsv before proceeding to step 2 (cleaning).")


if __name__ == "__main__":
    main()