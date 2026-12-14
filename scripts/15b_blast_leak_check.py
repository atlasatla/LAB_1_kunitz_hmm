#!/usr/bin/env python
"""
Step 15b: Parse the BLAST redundancy-check output (training sequences vs
benchmark positives) and recompute leak-free performance using the UNION
of (a) exact UniProt accession overlap (step 13) and (b) sequence-similarity
overlap at >=95% identity over >=40 aligned residues (this step), per the
approach discussed in the 26-04-23 lecture and used in prior student
implementations of this project.

Input:  results/blast_check/train_vs_positives.blast   (blastp -outfmt 7)
        results/metrics/combined_predictions.tsv        (id, evalue, label)
Output: results/metrics/leak_free_blast_threshold_scan.tsv
        prints the combined exclusion list and final metrics

Usage:
    python scripts/15b_blast_leak_check.py
"""
import numpy as np

BLAST_OUT = "results/blast_check/train_vs_positives.blast"
COMBINED_IN = "results/metrics/combined_predictions.tsv"
OUT_TSV = "results/metrics/leak_free_blast_threshold_scan.tsv"

IDENTITY_THRESHOLD = 95.0   # percent identity
MIN_ALI_LEN = 40            # minimum alignment length (residues), matches our PDB search length filter

# accessions already found via exact PDB->UniProt ID mapping (step 13)
EXACT_ID_OVERLAP = {
    "P05067", "P00974", "P10646", "O43278", "P48307", "O43291",
}


def parse_blast_hits(path):
    """blastp -outfmt 7: qseqid sseqid pident length ... (tab-separated, '#' comment lines)."""
    hits = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split("\t")
            qseqid, sseqid = fields[0], fields[1]
            pident = float(fields[2])
            length = int(fields[3])
            hits.append((qseqid, sseqid, pident, length))
    return hits


def extract_accession(sseqid):
    """sseqid format: sp|ACCESSION|NAME or similar; extract the accession."""
    parts = sseqid.split("|")
    return parts[1] if len(parts) >= 2 else sseqid


def get_redundant_accessions(hits):
    redundant = set()
    for qseqid, sseqid, pident, length in hits:
        if pident >= IDENTITY_THRESHOLD and length >= MIN_ALI_LEN:
            redundant.add(extract_accession(sseqid))
    return redundant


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
    hits = parse_blast_hits(BLAST_OUT)
    print(f"Parsed {len(hits)} BLAST hit lines from {BLAST_OUT}")

    blast_redundant = get_redundant_accessions(hits)
    print(f"\nAccessions with >={IDENTITY_THRESHOLD}% identity and >={MIN_ALI_LEN}aa alignment "
          f"to a training sequence: {len(blast_redundant)}")
    for acc in sorted(blast_redundant):
        flag = " (already found via exact ID mapping)" if acc in EXACT_ID_OVERLAP else " (NEW - found only via BLAST)"
        print(f"  {acc}{flag}")

    combined_exclusion = EXACT_ID_OVERLAP | blast_redundant
    new_found = blast_redundant - EXACT_ID_OVERLAP
    print(f"\nExact-ID overlap set:  {len(EXACT_ID_OVERLAP)} accessions")
    print(f"BLAST similarity set:  {len(blast_redundant)} accessions")
    print(f"New accessions found only via BLAST (missed by exact ID mapping): {len(new_found)}")
    print(f"Combined exclusion set: {len(combined_exclusion)} accessions\n")

    rows = load_rows(COMBINED_IN)
    n_pos_raw = sum(1 for r in rows if r[2] == 1)
    clean_rows = [r for r in rows if not (r[0] in combined_exclusion and r[2] == 1)]
    n_pos_clean = sum(1 for r in clean_rows if r[2] == 1)
    print(f"Positives: {n_pos_raw} raw -> {n_pos_clean} after BLAST+ID leak removal "
          f"({n_pos_raw - n_pos_clean} excluded)\n")

    scan = scan_thresholds(clean_rows)
    with open(OUT_TSV, "w") as fh:
        fh.write("threshold\tTP\tTN\tFP\tFN\taccuracy\tprecision\trecall\tspecificity\tf1\tmcc\n")
        for threshold, cm, m in scan:
            fh.write(f"{threshold:.0e}\t{cm[0]}\t{cm[1]}\t{cm[2]}\t{cm[3]}\t"
                     f"{m['accuracy']:.4f}\t{m['precision']:.4f}\t{m['recall']:.4f}\t"
                     f"{m['specificity']:.4f}\t{m['f1']:.4f}\t{m['mcc']:.4f}\n")

    best = max(scan, key=lambda x: x[2]["mcc"])
    threshold, cm, m = best
    print("=== OPTIMAL THRESHOLD ON BLAST-LEAK-FREE SET (max MCC) ===")
    print(f"Threshold: {threshold:.0e}")
    print(f"TP={cm[0]}  TN={cm[1]}  FP={cm[2]}  FN={cm[3]}")
    for k, v in m.items():
        print(f"  {k:12s} {v:.4f}")
    print(f"\nWrote scan to {OUT_TSV}")


if __name__ == "__main__":
    main()