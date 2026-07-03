#!/usr/bin/env python3
"""Scarica sequenze training da UniProt (query in config)."""

from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_RAW, QUERY_TRAINING  # noqa: E402
from fasta_utils import count_sequences, filter_min_cysteines  # noqa: E402
from progress import add_artifacts, append_log, bump_phase, load_state, save_state  # noqa: E402
from uniprot_io import fetch_query_fasta  # noqa: E402


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "B - Dataset training",
        "Download training FASTA da UniProt",
        "Clustering mmseqs2",
        "Avviato download training UniProt.",
    )
    raw = DATA_RAW / "train_swissprot_raw.fasta"
    fetch_query_fasta(QUERY_TRAINING, raw)
    n_raw = count_sequences(raw)
    append_log(state, f"Training raw: {n_raw} sequenze in {raw}.")

    filtered = DATA_RAW / "train_swissprot_cys6.fasta"
    kept, total = filter_min_cysteines(raw, filtered, min_cys=6)
    append_log(state, f"Filtro cisteine >=6: {kept}/{total} sequenze.")

    add_artifacts(state, [raw, filtered])
    save_state(state)
    print(f"OK raw={n_raw} filtered={kept} -> {filtered}")


if __name__ == "__main__":
    main()
