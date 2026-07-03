#!/usr/bin/env python3
"""hmmbuild sul MSA + hmmsearch di controllo sul training."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, MODELS, RESULTS, ROOT, rel_path  # noqa: E402
from eval_common import sanitize_domtblout_headers  # noqa: E402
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
        "C - Allineamento e HMM",
        "hmmbuild e self-check hmmsearch",
        "Preparazione set validazione Swiss-Prot",
    )
    aln = DATA_PROC / "train_aln.fasta"
    hmm = MODELS / "kunitz.hmm"
    hmm.parent.mkdir(parents=True, exist_ok=True)
    cmd_build = ["hmmbuild", "--amino", rel_path(hmm), rel_path(aln)]
    append_log(state, f"Eseguo: {' '.join(cmd_build)}")
    save_state(state)
    subprocess.run(cmd_build, check=True, cwd=ROOT)

    train_rep = DATA_PROC / "train_pdb_chains.fasta"
    if not train_rep.is_file():
        train_rep = DATA_PROC / "train_cluster_rep.fasta"
    out_tbl = RESULTS / "hmmsearch_train_self.domtblout"
    RESULTS.mkdir(parents=True, exist_ok=True)
    nseq = sum(1 for _ in SeqIO.parse(train_rep, "fasta"))
    z = max(1, nseq * 2)
    cmd_search = [
        "hmmsearch",
        "--domtblout",
        rel_path(out_tbl),
        "-Z",
        str(z),
        rel_path(hmm),
        rel_path(train_rep),
    ]
    append_log(state, f"Eseguo self-check: {' '.join(cmd_search)}")
    save_state(state)
    with open(RESULTS / "hmmsearch_train_self.txt", "w") as fh:
        subprocess.run(cmd_search, check=True, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT)
    sanitize_domtblout_headers(out_tbl)

    add_artifacts(state, [hmm, out_tbl, RESULTS / "hmmsearch_train_self.txt"])
    append_log(state, f"HMM creato {hmm}; self-check domtblout {out_tbl}.")
    set_task_status(state, "build-hmm", "completed")
    save_state(state)
    print(f"OK hmm={hmm}")


if __name__ == "__main__":
    main()
