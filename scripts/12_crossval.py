#!/usr/bin/env python
"""
Step 12: Two-fold cross-validation.

Shuffle positives and negatives independently, split each in half,
combine into fold A and fold B. Optimize threshold (max MCC) on fold A,
evaluate that threshold on fold B, and vice versa.

Input:  results/metrics/combined_predictions.tsv  (id, evalue, label)
Output: results/metrics/crossval_results.tsv
        prints a summary table

Usage:
    python scripts/12_crossval.py
"""
import random
import numpy as np

COMBINED_IN = "results/metrics/combined_predictions.tsv"
OUT_TSV = "results/metrics/crossval_results.tsv"

RANDOM_SEED = 42


def load_rows(path):
    rows = []
    with open(path) as fh:
        next(fh)  # header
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


def find_optimal_threshold(rows, exponents=range(1, 16)):
    best_threshold, best_mcc, best_metrics, best_cm = None, -2.0, None, None
    for e in exponents:
        threshold = 10.0 ** (-e)
        cm = get_confusion_matrix(rows, threshold)
        metrics = get_metrics(*cm)
        if metrics["mcc"] > best_mcc:
            best_mcc = metrics["mcc"]
            best_threshold = threshold
            best_metrics = metrics
            best_cm = cm
    return best_threshold, best_cm, best_metrics


def split_fold(rows, seed):
    positives = [r for r in rows if r[2] == 1]
    negatives = [r for r in rows if r[2] == 0]

    rng = random.Random(seed)
    rng.shuffle(positives)
    rng.shuffle(negatives)

    pos_mid = len(positives) // 2
    neg_mid = len(negatives) // 2

    fold_a = positives[:pos_mid] + negatives[:neg_mid]
    fold_b = positives[pos_mid:] + negatives[neg_mid:]
    return fold_a, fold_b


def main():
    rows = load_rows(COMBINED_IN)
    n_pos = sum(1 for r in rows if r[2] == 1)
    n_neg = sum(1 for r in rows if r[2] == 0)
    print(f"Loaded {len(rows)} total ({n_pos} positives, {n_neg} negatives)")

    fold_a, fold_b = split_fold(rows, RANDOM_SEED)
    print(f"Fold A: {len(fold_a)} ({sum(1 for r in fold_a if r[2]==1)} pos, {sum(1 for r in fold_a if r[2]==0)} neg)")
    print(f"Fold B: {len(fold_b)} ({sum(1 for r in fold_b if r[2]==1)} pos, {sum(1 for r in fold_b if r[2]==0)} neg)\n")

    # Direction 1: optimize on A, test on B
    thr_a, cm_a, metrics_a = find_optimal_threshold(fold_a)
    cm_a_on_b = get_confusion_matrix(fold_b, thr_a)
    metrics_a_on_b = get_metrics(*cm_a_on_b)

    # Direction 2: optimize on B, test on A
    thr_b, cm_b, metrics_b = find_optimal_threshold(fold_b)
    cm_b_on_a = get_confusion_matrix(fold_a, thr_b)
    metrics_b_on_a = get_metrics(*cm_b_on_a)

    print("=== Direction 1: optimize on Fold A, evaluate on Fold B ===")
    print(f"Optimal threshold on A: {thr_a:.0e}  (MCC on A = {metrics_a['mcc']:.4f})")
    print(f"Applying threshold {thr_a:.0e} to Fold B: TP={cm_a_on_b[0]} TN={cm_a_on_b[1]} FP={cm_a_on_b[2]} FN={cm_a_on_b[3]}")
    for k, v in metrics_a_on_b.items():
        print(f"  {k:12s} {v:.4f}")

    print("\n=== Direction 2: optimize on Fold B, evaluate on Fold A ===")
    print(f"Optimal threshold on B: {thr_b:.0e}  (MCC on B = {metrics_b['mcc']:.4f})")
    print(f"Applying threshold {thr_b:.0e} to Fold A: TP={cm_b_on_a[0]} TN={cm_b_on_a[1]} FP={cm_b_on_a[2]} FN={cm_b_on_a[3]}")
    for k, v in metrics_b_on_a.items():
        print(f"  {k:12s} {v:.4f}")

    with open(OUT_TSV, "w") as fh:
        fh.write("direction\tthreshold\tTP\tTN\tFP\tFN\taccuracy\tprecision\trecall\tspecificity\tf1\tmcc\n")
        fh.write(f"train_A_test_B\t{thr_a:.0e}\t{cm_a_on_b[0]}\t{cm_a_on_b[1]}\t{cm_a_on_b[2]}\t{cm_a_on_b[3]}\t"
                 f"{metrics_a_on_b['accuracy']:.4f}\t{metrics_a_on_b['precision']:.4f}\t{metrics_a_on_b['recall']:.4f}\t"
                 f"{metrics_a_on_b['specificity']:.4f}\t{metrics_a_on_b['f1']:.4f}\t{metrics_a_on_b['mcc']:.4f}\n")
        fh.write(f"train_B_test_A\t{thr_b:.0e}\t{cm_b_on_a[0]}\t{cm_b_on_a[1]}\t{cm_b_on_a[2]}\t{cm_b_on_a[3]}\t"
                 f"{metrics_b_on_a['accuracy']:.4f}\t{metrics_b_on_a['precision']:.4f}\t{metrics_b_on_a['recall']:.4f}\t"
                 f"{metrics_b_on_a['specificity']:.4f}\t{metrics_b_on_a['f1']:.4f}\t{metrics_b_on_a['mcc']:.4f}\n")
    print(f"\nWrote cross-validation results to {OUT_TSV}")


if __name__ == "__main__":
    main()