#!/usr/bin/env python
"""
Step 13b: Recompute performance metrics after excluding the 6 UniProt
accessions that correspond to the 12 training PDB structures, to obtain a
train/test-leakage-free estimate of generalization performance, as required
by the project spec ("the positive test set should exclude the training
data").

Input:  results/metrics/combined_predictions.tsv  (id, evalue, label)
Output: results/metrics/leak_free_threshold_scan.tsv
        prints the optimal threshold and metrics on the leak-free set,
        side by side with the original (raw) result for comparison.

Usage:
    python scripts/13b_leak_free_performance.py
"""
import numpy as np

COMBINED_IN = "results/metrics/combined_predictions.tsv"
OUT_TSV = "results/metrics/leak_free_threshold_scan.tsv"

# unique UniProt accessions corresponding to the 12 training PDB structures
# (identified via step 13 - RCSB polymer_entity_align cross-reference check)
OVERLAPPING_ACCESSIONS = {
    "P05067",  # APP (from 1CA0)
    "P00974",  # BPTI/aprotinin (from 1F5R, 1FAK)
    "P10646",  # TFPI (from 1TFX, 4BQD, 4DTG, 6BX8)
    "O43278",  # HAI-1/SPINT1 (from 1YC0, 4ISO)
    "P48307",  # TFPI-2 (from 1ZR0)
    "O43291",  # HAI-2/SPINT2 (from 4U32)
}


def load_rows(path):
    rows = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            acc, evalue, label = line.strip().split("\t")
            rows.append((acc, float(evalue), int(label)))
    return rows


def get_confusion_matrix(rows, threshold):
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
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    specificity = tn / (tn + fp) if (tn + fp) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    denom = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / denom if denom else 0.0
    return dict(accuracy=accuracy, precision=precision, recall=recall,
                specificity=specificity, f1=f1, mcc=mcc)


def scan_thresholds(rows, exponents=range(1, 16)):
    results = []
    for e in exponents:
        threshold = 10.0 ** (-e)
        cm = get_confusion_matrix(rows, threshold)
        metrics = get_metrics(*cm)
        results.append((threshold, cm, metrics))
    return results


def main():
    rows = load_rows(COMBINED_IN)
    n_pos_raw = sum(1 for r in rows if r[2] == 1)
    n_neg_raw = sum(1 for r in rows if r[2] == 0)
    print(f"Raw dataset: {n_pos_raw} positives, {n_neg_raw} negatives")

    excluded = [r for r in rows if r[0] in OVERLAPPING_ACCESSIONS and r[2] == 1]
    print(f"Excluding {len(excluded)} positive accessions that overlap with training PDB structures:")
    for acc, evalue, label in excluded:
        print(f"  {acc}  (E-value={evalue})")

    clean_rows = [r for r in rows if not (r[0] in OVERLAPPING_ACCESSIONS and r[2] == 1)]
    n_pos_clean = sum(1 for r in clean_rows if r[2] == 1)
    n_neg_clean = sum(1 for r in clean_rows if r[2] == 0)
    print(f"\nLeak-free dataset: {n_pos_clean} positives, {n_neg_clean} negatives\n")

    scan = scan_thresholds(clean_rows)
    with open(OUT_TSV, "w") as fh:
        fh.write("threshold\tTP\tTN\tFP\tFN\taccuracy\tprecision\trecall\tspecificity\tf1\tmcc\n")
        for threshold, cm, m in scan:
            fh.write(f"{threshold:.0e}\t{cm[0]}\t{cm[1]}\t{cm[2]}\t{cm[3]}\t"
                     f"{m['accuracy']:.4f}\t{m['precision']:.4f}\t{m['recall']:.4f}\t"
                     f"{m['specificity']:.4f}\t{m['f1']:.4f}\t{m['mcc']:.4f}\n")

    best = max(scan, key=lambda x: x[2]["mcc"])
    threshold, cm, m = best
    print("=== OPTIMAL THRESHOLD ON LEAK-FREE SET (max MCC) ===")
    print(f"Threshold: {threshold:.0e}")
    print(f"TP={cm[0]}  TN={cm[1]}  FP={cm[2]}  FN={cm[3]}")
    for k, v in m.items():
        print(f"  {k:12s} {v:.4f}")
    print(f"\nWrote leak-free threshold scan to {OUT_TSV}")


if __name__ == "__main__":
    main()