#!/usr/bin/env python3
"""Rimuove leakage: overlap training e BLASTp alta identità."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import (  # noqa: E402
    BLAST_IDENTITY_THRESHOLD,
    BLAST_MIN_ALIGN_LEN,
    DATA_PROC,
    DATA_RAW,
    RESULTS,
)
from progress import (  # noqa: E402
    add_artifacts,
    append_log,
    bump_phase,
    load_state,
    save_state,
    set_task_status,
)


def _parse_uniprot_acc(seqid: str) -> str | None:
    """Estrae accession da header sp|ACC|... o tr|ACC|..."""
    m = re.match(r"sp\|([^|]+)\|", seqid) or re.match(r"tr\|([^|]+)\|", seqid)
    if m:
        return m.group(1)
    if "|" in seqid:
        return seqid.split("|")[1]
    return seqid.split()[0] if seqid else None


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "D - Validazione Swiss-Prot",
        "Rimozione leakage (BLAST vs training)",
        "hmmsearch su set di test",
    )

    train = DATA_PROC / "train_cluster_rep.fasta"
    val_pos_all = DATA_RAW / "val_pos_all.fasta"
    out_pos = DATA_PROC / "val_pos_decontam.fasta"
    out_neg = DATA_PROC / "val_neg.fasta"

    train_accs = set()
    for rec in SeqIO.parse(train, "fasta"):
        acc = _parse_uniprot_acc(rec.id)
        if acc:
            train_accs.add(acc)

    # BLAST+ può fallire con path che contengono spazi: esegui tutto in /tmp
    blast_out = RESULTS / "blast_train_vs_valpos.tsv"
    work = Path(tempfile.mkdtemp(prefix="kunitz_blast_", dir="/tmp"))
    try:
        local_train = work / "train.fasta"
        local_query = work / "val_pos.fasta"
        shutil.copy(train, local_train)
        shutil.copy(val_pos_all, local_query)
        db_base = work / "train_rep"
        subprocess.run(
            ["makeblastdb", "-in", str(local_train), "-dbtype", "prot", "-out", str(db_base)],
            check=True,
        )

        blast_tmp = work / "blast.tsv"
        cmd = [
            "blastp",
            "-query",
            str(local_query),
            "-db",
            str(db_base),
            "-outfmt",
            "6 qseqid sseqid pident length",
            "-max_target_seqs",
            "10",
            "-evalue",
            "0.01",
            "-num_threads",
            "4",
        ]
        append_log(state, f"Eseguo BLAST leakage in {work}: {' '.join(cmd)}")
        save_state(state)
        with open(blast_tmp, "w") as fh:
            subprocess.run(cmd, check=True, stdout=fh)
        RESULTS.mkdir(parents=True, exist_ok=True)
        shutil.copy(blast_tmp, blast_out)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    bad_by_blast: set[str] = set()
    best_hit: dict[str, tuple[float, int]] = defaultdict(lambda: (0.0, 0))
    with open(blast_out) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            qid, _sid, pident_s, length_s = parts[:4]
            try:
                pident = float(pident_s)
                alen = int(length_s)
            except ValueError:
                continue
            acc = _parse_uniprot_acc(qid)
            if not acc:
                continue
            prev = best_hit[acc]
            if pident > prev[0] or (pident == prev[0] and alen > prev[1]):
                best_hit[acc] = (pident, alen)
            if pident >= BLAST_IDENTITY_THRESHOLD and alen >= BLAST_MIN_ALIGN_LEN:
                bad_by_blast.add(acc)

    kept_records = []
    for rec in SeqIO.parse(val_pos_all, "fasta"):
        acc = _parse_uniprot_acc(rec.id)
        if not acc:
            continue
        if acc in train_accs or acc in bad_by_blast:
            continue
        kept_records.append(rec)

    SeqIO.write(kept_records, out_pos, "fasta")

    # Negativi: copia senza modifiche (già campionati)
    shutil.copy(DATA_RAW / "val_neg_sample.fasta", out_neg)

    append_log(
        state,
        f"Leakage: train_accs={len(train_accs)}, esclusi_blast>={BLAST_IDENTITY_THRESHOLD}% "
        f"e len>={BLAST_MIN_ALIGN_LEN}: {len(bad_by_blast)}; positivi finali: {len(kept_records)}.",
    )
    add_artifacts(state, [out_pos, out_neg, blast_out])
    set_task_status(state, "prepare-validation", "completed")
    save_state(state)
    print(f"OK val_pos_decontam={len(kept_records)} -> {out_pos}")


if __name__ == "__main__":
    main()
