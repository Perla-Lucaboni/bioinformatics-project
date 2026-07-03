#!/usr/bin/env python3
"""Benchmark: hmmsearch con HMM Pfam ufficiale PF00014 sullo stesso test set."""

from __future__ import annotations

import csv
import gzip
import math
import os
import ssl
import subprocess
import sys
import urllib.request
from pathlib import Path

import certifi  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, EVAL_THRESHOLDS, MODELS, RESULTS, rel_path  # noqa: E402
from eval_common import accession_to_best_e, sanitize_domtblout_headers  # noqa: E402


def mcc(tp: int, tn: int, fp: int, fn: int) -> float:
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if denom == 0:
        return 0.0
    return (tp * tn - fp * fn) / denom


def metrics_row(thr: float, labels: list[tuple[str, int]], acc_e: dict[str, float]) -> dict:
    tp = tn = fp = fn = 0
    for acc, y in labels:
        e = acc_e.get(acc, 10.0)
        pred = 1 if e <= thr else 0
        if y == 1 and pred == 1:
            tp += 1
        elif y == 1 and pred == 0:
            fn += 1
        elif y == 0 and pred == 0:
            tn += 1
        else:
            fp += 1
    # Stesse metriche standard del modello custom (vedi 07_hmmsearch_and_metrics.py).
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    sens = tp / (tp + fn) if (tp + fn) else 0.0
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    acc = (tp + tn) / (tp + tn + fp + fn) if (tp + tn + fp + fn) else 0.0
    return {
        "threshold": thr,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "mcc": mcc(tp, tn, fp, fn),
        "accuracy": acc,
        "sensitivity": sens,
        "specificity": spec,
        "precision": prec,
        "recall": sens,
    }


def _hmm_block_matches_family(block: list[str], fam_base: str) -> bool:
    """True if ACC line family base matches fam_base (e.g. PF00014 vs PF00014.24)."""
    for line in block:
        if not line.startswith("ACC"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        acc_base = parts[1].split(".", 1)[0].upper()
        if acc_base == fam_base.upper():
            return True
    return False


def download_pfam_hmm(dest_hmm: Path, fam: str = "PF00014") -> None:
    """Scarica lo stream Pfam-A.hmm.gz (EBI) ed estrae un solo modello per accessione famiglia.

    Gli URL per-famiglia `PF00014.hmm.gz` non sono più serviti come file singoli (404); la
    estrazione sequenziale evita di salvare l'intero database (~400 MB) e memorizza solo l'HMM.
    """
    url = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
    ctx = ssl.create_default_context(cafile=certifi.where())
    req = urllib.request.Request(url)  # noqa: S310
    buf: list[str] = []
    found: str | None = None
    last_err: Exception | None = None
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=900) as resp:
            with gzip.GzipFile(fileobj=resp) as gz:
                for raw in gz:
                    line = raw.decode("utf-8", errors="replace")
                    if line.startswith("HMMER3/f"):
                        if buf and _hmm_block_matches_family(buf, fam):
                            found = "".join(buf)
                            break
                        buf = [line]
                    else:
                        buf.append(line)
                if found is None and buf and _hmm_block_matches_family(buf, fam):
                    found = "".join(buf)
    except Exception as e:  # pragma: no cover
        last_err = e
    if found is None:
        raise RuntimeError(
            f"Impossibile ottenere l'HMM Pfam {fam} da {url}"
            + (f": {last_err}" if last_err else " (modello non trovato nello stream)")
        )
    dest_hmm.write_text(found, encoding="utf-8")


def main() -> None:
    hmm_pfam = MODELS / "PF00014_pfam.hmm"
    if not hmm_pfam.is_file():
        download_pfam_hmm(hmm_pfam)

    combined = DATA_PROC / "test_combined.fasta"
    nseq = sum(1 for _ in SeqIO.parse(combined, "fasta"))
    domtbl = RESULTS / "hmmsearch_pfam_test.domtblout"
    cmd = [
        "hmmsearch",
        "--domtblout",
        rel_path(domtbl),
        "-Z",
        str(max(1, nseq)),
        rel_path(hmm_pfam),
        rel_path(combined),
    ]
    with open(RESULTS / "hmmsearch_pfam_test.txt", "w") as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
    sanitize_domtblout_headers(domtbl)

    acc_e = accession_to_best_e(domtbl)
    labels: list[tuple[str, int]] = []
    with open(RESULTS / "test_labels.csv", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            labels.append((row["accession"], int(row["label"])))

    rows = [metrics_row(thr, labels, acc_e) for thr in EVAL_THRESHOLDS]
    out_csv = RESULTS / "pfam_metrics_by_threshold.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Soglia Pfam con stessa regola tie-break del modello custom
    best_pfam = max(rows, key=lambda r: (r["mcc"], -float(r["threshold"])))

    # Carica metriche custom per confronto alla stessa soglia (da CSV)
    custom_by_thr: dict[float, dict] = {}
    with open(RESULTS / "metrics_by_threshold.csv", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            custom_by_thr[float(row["threshold"])] = row

    thr_official = float(
        open(RESULTS / "chosen_threshold.txt", encoding="utf-8").read().splitlines()[0].split("=", 1)[1]
    )

    def _close(a: float, b: float) -> bool:
        return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))

    c = None
    for k, row in custom_by_thr.items():
        if _close(float(k), thr_official):
            c = row
            break
    if c is None:
        raise RuntimeError("Cannot match official threshold to custom metrics CSV rows")
    p = None
    for x in rows:
        if _close(float(x["threshold"]), thr_official):
            p = x
            break
    if p is None:
        raise RuntimeError("Cannot match official threshold to Pfam metrics rows")

    # Helper di lettura robusto sia su dict custom (DictReader -> stringhe) che su row Pfam (numeri).
    def _f(d: dict, k: str) -> float:
        return float(d[k]) if d.get(k) is not None else 0.0

    def _i(d: dict, k: str) -> int:
        return int(float(d[k])) if d.get(k) is not None else 0

    # Controllo finale a soglia scelta: utile per fallire presto se i CSV non sono allineati.
    _ = (_f(c, "mcc"), _i(c, "tp"), p["mcc"], p["tp"], best_pfam["threshold"])
    print(f"OK -> {out_csv}")


if __name__ == "__main__":
    main()
