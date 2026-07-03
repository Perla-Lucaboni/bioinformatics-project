#!/usr/bin/env python3
"""hmmsearch su set di test + metriche a più soglie E-value."""

from __future__ import annotations

import csv
import math
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, EVAL_THRESHOLDS, MODELS, RESULTS, rel_path  # noqa: E402
from eval_common import (  # noqa: E402
    accession_to_best_e,
    parse_uniprot_acc as _parse_uniprot_acc,
    sanitize_domtblout_headers,
)
from progress import (  # noqa: E402
    add_artifacts,
    append_log,
    bump_phase,
    load_state,
    save_state,
    set_task_status,
)


def mcc(tp: int, tn: int, fp: int, fn: int) -> float:
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if denom == 0:
        return 0.0
    return (tp * tn - fp * fn) / denom


def metrics(tp: int, tn: int, fp: int, fn: int) -> dict[str, float]:
    # Metriche standard richieste dal brief del corso:
    #   accuracy    = (TP+TN) / N
    #   precision   = TP / (TP+FP) (Positive Predictive Value)
    #   sensitivity = TP / (TP+FN) (alias di recall / True Positive Rate)
    #   specificity = TN / (TN+FP) (True Negative Rate)
    # MCC e' aggiunto come metrica robusta su classi sbilanciate.
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    sens = tp / (tp + fn) if (tp + fn) else 0.0
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    acc = (tp + tn) / (tp + tn + fp + fn) if (tp + tn + fp + fn) else 0.0
    fpr = fp / (fp + tn) if (fp + tn) else 0.0
    fnr = fn / (fn + tp) if (fn + tp) else 0.0
    return {
        "accuracy": acc,
        "precision": prec,
        "recall": sens,
        "sensitivity": sens,
        "specificity": spec,
        "mcc": mcc(tp, tn, fp, fn),
        "fpr": fpr,
        "fnr": fnr,
    }


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "E - Valutazione",
        "hmmsearch e metriche per soglia",
        "Generazione figure",
    )

    pos = DATA_PROC / "val_pos_decontam.fasta"
    neg = DATA_PROC / "val_neg.fasta"
    combined = DATA_PROC / "test_combined.fasta"
    labels_csv = RESULTS / "test_labels.csv"

    records = []
    labels = []
    for rec in SeqIO.parse(pos, "fasta"):
        acc = _parse_uniprot_acc(rec.id)
        if acc:
            labels.append((acc, 1))
        records.append(rec)
    for rec in SeqIO.parse(neg, "fasta"):
        acc = _parse_uniprot_acc(rec.id)
        if acc:
            labels.append((acc, 0))
        records.append(rec)
    SeqIO.write(records, combined, "fasta")

    with open(labels_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["accession", "label"])
        w.writerows(labels)

    nseq = len(records)
    hmm = MODELS / "kunitz.hmm"
    domtbl = RESULTS / "hmmsearch_test.domtblout"
    cmd = [
        "hmmsearch",
        "--domtblout",
        rel_path(domtbl),
        "-Z",
        str(max(1, nseq)),
        rel_path(hmm),
        rel_path(combined),
    ]
    append_log(state, f"hmmsearch test: {' '.join(cmd)}")
    save_state(state)
    with open(RESULTS / "hmmsearch_test.txt", "w") as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
    sanitize_domtblout_headers(domtbl)

    acc_to_eval = accession_to_best_e(domtbl)

    rows = []
    for thr in EVAL_THRESHOLDS:
        tp = tn = fp = fn = 0
        for acc, y in labels:
            e = acc_to_eval.get(acc, 10.0)
            pred = 1 if e <= thr else 0
            if y == 1 and pred == 1:
                tp += 1
            elif y == 1 and pred == 0:
                fn += 1
            elif y == 0 and pred == 0:
                tn += 1
            else:
                fp += 1
        m = metrics(tp, tn, fp, fn)
        rows.append(
            {
                "threshold": thr,
                "tp": tp,
                "tn": tn,
                "fp": fp,
                "fn": fn,
                **m,
            }
        )

    metrics_path = RESULTS / "metrics_by_threshold.csv"
    with open(metrics_path, "w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "threshold",
                "tp",
                "tn",
                "fp",
                "fn",
                "mcc",
                "accuracy",
                "sensitivity",
                "specificity",
                "precision",
                "recall",
                "fpr",
                "fnr",
            ],
        )
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # Tie-break a parità di MCC: soglia più stringente = E-value numerico più piccolo
    best_row = max(rows, key=lambda r: (r["mcc"], -float(r["threshold"])))
    with open(RESULTS / "chosen_threshold.txt", "w") as fh:
        fh.write(
            f"threshold={best_row['threshold']}\n"
            f"mcc={best_row['mcc']:.6f}\n"
            f"tp={best_row['tp']} tn={best_row['tn']} fp={best_row['fp']} fn={best_row['fn']}\n"
            "tie_break=at_equal_mcc_pick_smaller_E_threshold\n"
        )

    append_log(
        state,
        f"Metriche calcolate per {len(EVAL_THRESHOLDS)} soglie; scelta finale MCC max: {best_row['threshold']}.",
    )
    add_artifacts(state, [combined, labels_csv, domtbl, metrics_path, RESULTS / "chosen_threshold.txt"])
    set_task_status(state, "evaluate-thresholds", "completed")
    save_state(state)
    print(f"OK metrics -> {metrics_path} best={best_row['threshold']}")


if __name__ == "__main__":
    main()
