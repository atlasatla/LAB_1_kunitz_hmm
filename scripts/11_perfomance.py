#!/usr/bin/env python
"""
Step 11: Build the combined prediction file and compute performance metrics
(confusion matrix, accuracy, precision, recall, specificity, F1, MCC) across
a grid of E-value thresholds.

Uses the "best 1 domain" E-value (column 8 of hmmsearch --tblout), as
discussed in the course.

Sequences with no hit at all are reintegrated with a dummy E-value larger
than any observed value (so they always fail any reasonable threshold),
matching the reintegration strategy from the lectures (comm-style set
difference, done here directly in Python via set operations on IDs).

Input:  results/search/positives_hits.tbl
        results/search/negatives_hits.tbl
        data/uniprot/positives.fasta   (for the full ID list)
        data/uniprot/negatives.fasta   (for the full ID list)
Output: results/metrics/combined_predictions.tsv   (id, evalue, label)
        results/metrics/threshold_scan.tsv         (threshold, TP,TN,FP,FN, accuracy, precision, recall, specificity, f1, mcc)
        prints the optimal threshold (max MCC) and its full metrics

Usage:
    python scripts/11_performance.py
"""
import re
import numpy as np

POS_TBL = "results/search/positives_hits.tbl"
NEG_TBL = "results/search/negatives_hits.tbl"
POS_FASTA = "data/uniprot/positives.fasta"
NEG_FASTA = "data/uniprot/negatives.fasta"

COMBINED_OUT = "results/metrics/combined_predictions.tsv"
SCAN_OUT = "results/metrics/threshold_scan.tsv"

NO_MATCH_EVALUE = 999.0  # dummy value assigned to sequences with zero hit; must exceed any real E-value


def get_all_ids(fasta_path):
    """Extract the UniProt accession (2nd field of '|'-delimited header) from each FASTA record."""
    ids = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                # header format: >sp|ACCESSION|NAME_SPECIES description...
                parts = line[1:].split("|")
                acc = parts[1] if len(parts) >= 2 else parts[0].split()[0]
                ids.append(acc)
    return ids


def get_best_hits(tbl_path):
    """
    Parse hmmsearch --tblout. Returns dict: accession -> best_domain_evalue (float).
    Column 1 = target name (e.g. sp|ACCESSION|NAME), column 8 = best-1-domain E-value.
    If a sequence appears multiple times (shouldn't normally happen in tblout,
    one line per target), keep the lowest (best) E-value seen.
    """
    hits = {}
    with open(tbl_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            target_name = fields[0]
            parts = target_name.split("|")
            acc = parts[1] if len(parts) >= 2 else target_name
            best_domain_evalue = float(fields[7])  # column 8, 0-indexed = 7
            if acc not in hits or best_domain_evalue < hits[acc]:
                hits[acc] = best_domain_evalue
    return hits


def build_combined(pos_ids, neg_ids, pos_hits, neg_hits):
    """
    Build the full (id, evalue, label) list, reintegrating sequences that got
    zero hits with a dummy large E-value - this is the Python equivalent of
    the `comm` set-difference reintegration done with bash in the course.
    """
    rows = []
    pos_id_set = set(pos_ids)
    neg_id_set = set(neg_ids)

    pos_matched = 0
    for acc in pos_ids:
        evalue = pos_hits.get(acc, NO_MATCH_EVALUE)
        if acc in pos_hits:
            pos_matched += 1
        rows.append((acc, evalue, 1))

    neg_matched = 0
    for acc in neg_ids:
        evalue = neg_hits.get(acc, NO_MATCH_EVALUE)
        if acc in neg_hits:
            neg_matched += 1
        rows.append((acc, evalue, 0))

    print(f"Positives: {len(pos_ids)} total, {pos_matched} matched by HMM, "
          f"{len(pos_ids) - pos_matched} reintegrated with dummy E-value={NO_MATCH_EVALUE}")
    print(f"Negatives: {len(neg_ids)} total, {neg_matched} matched by HMM, "
          f"{len(neg_ids) - neg_matched} reintegrated with dummy E-value={NO_MATCH_EVALUE}")

    # sanity check: hit dicts shouldn't contain accessions absent from the FASTA id lists
    extra_pos = set(pos_hits) - pos_id_set
    extra_neg = set(neg_hits) - neg_id_set
    if extra_pos:
        print(f"WARNING: {len(extra_pos)} accessions in positive hits not found in positive FASTA id list (check parsing)")
    if extra_neg:
        print(f"WARNING: {len(extra_neg)} accessions in negative hits not found in negative FASTA id list (check parsing)")

    return rows


def get_confusion_matrix(rows, threshold):
    """rows: list of (id, evalue, label). Returns (TP, TN, FP, FN)."""
    tp = tn = fp = fn = 0
    for _, evalue, label in rows:
        pred_positive = evalue <= threshold
        if label == 1 and pred_positive:
            tp += 1
        elif label == 1 and not pred_positive:
            fn += 1
        elif label == 0 and pred_positive:
            fp += 1
        else:
            tn += 1
    return tp, tn, fp, fn


def get_metrics(tp, tn, fp, fn):
    n = tp + tn + fp + fn
    accuracy = (tp + tn) / n if n else 0.0
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0          # sensitivity / TPR
    specificity = tn / (tn + fp) if (tn + fp) else 0.0     # TNR
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    denom = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / denom if denom else 0.0
    return dict(accuracy=accuracy, precision=precision, recall=recall,
                specificity=specificity, f1=f1, mcc=mcc)


def scan_thresholds(rows, exponents=range(1, 16)):
    """Grid search over E-value thresholds 1e-1 ... 1e-15, return list of (threshold, cm, metrics)."""
    results = []
    for e in exponents:
        threshold = 10.0 ** (-e)
        tp, tn, fp, fn = get_confusion_matrix(rows, threshold)
        metrics = get_metrics(tp, tn, fp, fn)
        results.append((threshold, tp, tn, fp, fn, metrics))
    return results


def main():
    pos_ids = get_all_ids(POS_FASTA)
    neg_ids = get_all_ids(NEG_FASTA)
    print(f"Loaded {len(pos_ids)} positive IDs, {len(neg_ids)} negative IDs from FASTA headers.\n")

    pos_hits = get_best_hits(POS_TBL)
    neg_hits = get_best_hits(NEG_TBL)

    rows = build_combined(pos_ids, neg_ids, pos_hits, neg_hits)

    with open(COMBINED_OUT, "w") as fh:
        fh.write("id\tevalue\tlabel\n")
        for acc, evalue, label in rows:
            fh.write(f"{acc}\t{evalue}\t{label}\n")
    print(f"\nWrote combined predictions to {COMBINED_OUT}")

    print("\nScanning thresholds 1e-1 to 1e-15...")
    scan = scan_thresholds(rows)

    with open(SCAN_OUT, "w") as fh:
        fh.write("threshold\tTP\tTN\tFP\tFN\taccuracy\tprecision\trecall\tspecificity\tf1\tmcc\n")
        for threshold, tp, tn, fp, fn, m in scan:
            fh.write(f"{threshold:.0e}\t{tp}\t{tn}\t{fp}\t{fn}\t"
                     f"{m['accuracy']:.4f}\t{m['precision']:.4f}\t{m['recall']:.4f}\t"
                     f"{m['specificity']:.4f}\t{m['f1']:.4f}\t{m['mcc']:.4f}\n")
    print(f"Wrote full threshold scan to {SCAN_OUT}\n")

    best = max(scan, key=lambda x: x[5]["mcc"])
    threshold, tp, tn, fp, fn, m = best
    print("=== OPTIMAL THRESHOLD (max MCC) ===")
    print(f"Threshold: {threshold:.0e}")
    print(f"TP={tp}  TN={tn}  FP={fp}  FN={fn}")
    for k, v in m.items():
        print(f"  {k:12s} {v:.4f}")


if __name__ == "__main__":
    main()