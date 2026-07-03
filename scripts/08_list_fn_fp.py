#!/usr/bin/env python3
"""Elenca falsi negativi e falsi positivi alla soglia scelta (chosen_threshold.txt)."""

from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from config import RESULTS  # noqa: E402
from eval_common import accession_to_best_e  # noqa: E402


def _read_chosen_threshold() -> float:
    p = RESULTS / "chosen_threshold.txt"
    thr = None
    with open(p, encoding="utf-8") as f:
        for line in f:
            if line.startswith("threshold="):
                thr = float(line.strip().split("=", 1)[1])
                break
    if thr is None:
        raise RuntimeError(f"Cannot parse threshold from {p}")
    return thr


def main() -> None:
    thr = _read_chosen_threshold()
    labels_path = RESULTS / "test_labels.csv"
    domtbl = RESULTS / "hmmsearch_test.domtblout"
    acc_e = accession_to_best_e(domtbl)

    labels: list[tuple[str, int]] = []
    with open(labels_path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            labels.append((row["accession"], int(row["label"])))

    fn_list: list[tuple[str, float]] = []
    fp_list: list[tuple[str, float]] = []
    for acc, y in labels:
        e = acc_e.get(acc, 10.0)
        pred = 1 if e <= thr else 0
        if y == 1 and pred == 0:
            fn_list.append((acc, e))
        if y == 0 and pred == 1:
            fp_list.append((acc, e))

    fn_list.sort(key=lambda x: x[1])
    fp_list.sort(key=lambda x: x[1])

    out_csv = RESULTS / "fn_fp_lists.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["type", "accession", "best_domain_evalue"])
        for acc, e in fn_list:
            w.writerow(["FN", acc, e])
        for acc, e in fp_list:
            w.writerow(["FP", acc, e])

    print(f"OK -> {out_csv} (FN={len(fn_list)} FP={len(fp_list)})")


if __name__ == "__main__":
    main()
