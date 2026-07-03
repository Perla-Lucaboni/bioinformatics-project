#!/usr/bin/env python3
"""Clustering non ridondante con mmseqs2 easy-cluster."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, DATA_RAW, MMSEQS_COVERAGE, MMSEQS_MIN_SEQ_ID, RESULTS  # noqa: E402
from training_pdb_export import write_training_pdb_table  # noqa: E402
from progress import (  # noqa: E402
    add_artifacts,
    append_log,
    bump_phase,
    load_state,
    save_state,
    set_task_status,
)


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "B - Dataset training",
        "Clustering mmseqs2 (90% identità)",
        "Allineamento PDBeFold",
    )
    inp = DATA_RAW / "train_swissprot_cys6.fasta"
    if not inp.is_file():
        inp = DATA_RAW / "train_swissprot_raw.fasta"
    # mmseqs2 può troncare percorsi con spazi: lavora in /tmp senza spazi nel path
    work = Path(tempfile.mkdtemp(prefix="kunitz_mmseqs_", dir="/tmp"))
    try:
        local_in = work / "input.fasta"
        shutil.copy(inp, local_in)
        prefix = work / "clu"
        mm_tmp = work / "mmseqs_work"
        mm_tmp.mkdir(parents=True, exist_ok=True)
        cmd = [
            "mmseqs",
            "easy-cluster",
            str(local_in),
            str(prefix),
            str(mm_tmp),
            "--min-seq-id",
            str(MMSEQS_MIN_SEQ_ID),
            "-c",
            str(MMSEQS_COVERAGE),
            "--cov-mode",
            "1",
        ]
        append_log(state, f"Eseguo mmseqs in workdir senza spazi: {work}")
        save_state(state)
        subprocess.run(cmd, check=True)
        rep = work / "clu_rep_seq.fasta"
        out = DATA_PROC / "train_cluster_rep.fasta"
        shutil.copy(rep, out)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    n = sum(1 for _ in SeqIO.parse(out, "fasta"))
    append_log(state, f"Representative dopo clustering: {n} sequenze -> {out}")
    # Tabella PDB per report (§2.2): xref UniProt dei rappresentanti post-MMseqs2.
    pdb_csv = RESULTS / "training_pdb_table.csv"
    n_pdb = write_training_pdb_table(out, pdb_csv)
    append_log(state, f"training_pdb_table.csv: {n_pdb} righe -> {pdb_csv}")
    add_artifacts(state, [out, pdb_csv])
    set_task_status(state, "build-training-set", "completed")
    save_state(state)
    print(f"OK representatives={n} -> {out}")


if __name__ == "__main__":
    main()
