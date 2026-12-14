#!/usr/bin/env python
"""
Step 5: Download PDB structures for cluster representatives and extract
only the relevant Kunitz-domain chain from each.

Input:  results/cluster/kunitz_cluster_rep_seq.fasta  (headers: >PDBID_CHAIN)
Output: data/pdb/{PDBID}.pdb              (full downloaded structure)
        data/pdb/chains/{PDBID}_{CHAIN}.pdb  (single-chain structure, ready for MUSTANG)

Usage:
    python scripts/05_get_chains.py
"""
import os
import re
import time
import requests
from Bio.PDB import PDBParser, PDBIO, Select

REP_FASTA = "results/cluster/kunitz_cluster_rep_seq.fasta"
PDB_DIR = "data/pdb"
CHAIN_DIR = "data/pdb/chains"
DOWNLOAD_URL = "https://files.rcsb.org/download/{}.pdb"


class ChainSelect(Select):
    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id


def parse_rep_headers(fasta_path):
    ids = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip().split()[0]
                m = re.match(r"^([A-Za-z0-9]{4})_(.+)$", header)
                if not m:
                    print(f"WARNING: could not parse header {header!r}, skipping")
                    continue
                pdb_id, chain_id = m.group(1).upper(), m.group(2)
                ids.append((pdb_id, chain_id))
    return ids


def download_pdb(pdb_id, out_dir):
    out_path = os.path.join(out_dir, f"{pdb_id}.pdb")
    if os.path.exists(out_path):
        return out_path
    url = DOWNLOAD_URL.format(pdb_id)
    resp = requests.get(url, timeout=30)
    if resp.status_code != 200:
        print(f"  FAILED to download {pdb_id}: HTTP {resp.status_code}")
        return None
    with open(out_path, "w") as fh:
        fh.write(resp.text)
    return out_path


def extract_chain(pdb_path, pdb_id, chain_id, out_dir):
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure(pdb_id, pdb_path)
    except Exception as e:
        print(f"  FAILED to parse {pdb_id}: {e}")
        return None

    model = structure[0]
    available_chains = [c.id for c in model]
    if chain_id not in available_chains:
        print(f"  WARNING: chain {chain_id!r} not found in {pdb_id} (available: {available_chains})")
        return None

    io = PDBIO()
    io.set_structure(structure)
    out_path = os.path.join(out_dir, f"{pdb_id}_{chain_id}.pdb")
    io.save(out_path, ChainSelect(chain_id))
    return out_path


def main():
    os.makedirs(PDB_DIR, exist_ok=True)
    os.makedirs(CHAIN_DIR, exist_ok=True)

    ids = parse_rep_headers(REP_FASTA)
    print(f"Found {len(ids)} representative (pdb_id, chain) pairs to process.")

    ok, failed = 0, []
    for pdb_id, chain_id in ids:
        print(f"Processing {pdb_id}_{chain_id} ...")
        pdb_path = download_pdb(pdb_id, PDB_DIR)
        if pdb_path is None:
            failed.append((pdb_id, chain_id, "download failed"))
            continue
        chain_path = extract_chain(pdb_path, pdb_id, chain_id, CHAIN_DIR)
        if chain_path is None:
            failed.append((pdb_id, chain_id, "chain extraction failed"))
            continue
        ok += 1
        time.sleep(0.2)

    print(f"\nDone: {ok}/{len(ids)} chains successfully extracted to {CHAIN_DIR}/")
    if failed:
        print(f"FAILED ({len(failed)}):")
        for pdb_id, chain_id, reason in failed:
            print(f"  {pdb_id}_{chain_id}: {reason}")


if __name__ == "__main__":
    main()