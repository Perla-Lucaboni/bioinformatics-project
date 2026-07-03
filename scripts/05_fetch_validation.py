#!/usr/bin/env python3
"""Scarica positivi (tutti Kunitz Swiss-Prot) e campiona negativi."""

from __future__ import annotations

import os
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import (  # noqa: E402
    DATA_PROC,
    DATA_RAW,
    NEGATIVE_SAMPLE_TARGET,
    QUERY_VAL_NEG,
    QUERY_VAL_POS,
    RANDOM_SEED,
    SEARCH_PAGE_SIZE,
)
from progress import add_artifacts, append_log, bump_phase, load_state, save_state  # noqa: E402
from uniprot_io import fetch_fasta_by_accession_batches, fetch_query_fasta, search_accessions_paginated  # noqa: E402


def main() -> None:
    random.seed(RANDOM_SEED)
    state = load_state()
    bump_phase(
        state,
        "D - Validazione Swiss-Prot",
        "Download positivi e campionamento negativi",
        "Rimozione leakage con BLAST",
    )

    pos_all = DATA_RAW / "val_pos_all.fasta"
    fetch_query_fasta(QUERY_VAL_POS, pos_all)
    n_pos = sum(1 for _ in SeqIO.parse(pos_all, "fasta"))
    append_log(state, f"Positivi Swiss-Prot PF00014: {n_pos} -> {pos_all}")

    acc_neg = search_accessions_paginated(
        QUERY_VAL_NEG,
        NEGATIVE_SAMPLE_TARGET,
        SEARCH_PAGE_SIZE,
    )
    random.shuffle(acc_neg)
    acc_neg = acc_neg[:NEGATIVE_SAMPLE_TARGET]
    neg_fa = DATA_RAW / "val_neg_sample.fasta"
    fetch_fasta_by_accession_batches(acc_neg, neg_fa, batch=80)
    n_neg = sum(1 for _ in SeqIO.parse(neg_fa, "fasta"))
    append_log(state, f"Negativi campionati: richiesti={NEGATIVE_SAMPLE_TARGET}, scaricati={n_neg} -> {neg_fa}")

    add_artifacts(state, [pos_all, neg_fa])
    save_state(state)
    print(f"OK pos={n_pos} neg={n_neg}")


if __name__ == "__main__":
    main()
