#!/usr/bin/env python3
"""Sequence logo a partire dal MSA di training (`data_processed/train_aln.fasta`).

Approccio equivalente a un logo HMM rispetto alle match states del modello custom:
- ignora le colonne 'gap-dominated' (>50% gap) -> sono colonne insert nel modello;
- converte le frequenze residue->bit (information content) con logomaker;
- evidenzia le posizioni 'Cys-conserved' con marker (la guida del corso richiede
  l'esistenza delle 6 cisteine canoniche).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, FIGURES  # noqa: E402


AA20 = list("ACDEFGHIKLMNPQRSTVWY")


def _load_msa_matrix(fasta: Path) -> np.ndarray:
    """Ritorna matrice (n_seqs, n_cols) di caratteri uppercase dal MSA."""
    seqs = [str(rec.seq).upper() for rec in SeqIO.parse(fasta, "fasta")]
    if not seqs:
        raise SystemExit(f"no sequences in {fasta}")
    L = len(seqs[0])
    if any(len(s) != L for s in seqs):
        raise SystemExit("MSA columns are not aligned (different lengths)")
    return np.array([list(s) for s in seqs])


def _counts_matrix(msa: np.ndarray) -> pd.DataFrame:
    """DataFrame (colonne MSA x AA20) con conteggi di ogni residuo per colonna."""
    n_cols = msa.shape[1]
    df = pd.DataFrame(0, index=range(n_cols), columns=AA20, dtype=float)
    for c in range(n_cols):
        col = msa[:, c]
        for aa in AA20:
            df.at[c, aa] = int((col == aa).sum())
    return df


def _filter_match_columns(counts: pd.DataFrame, msa: np.ndarray, max_gap_frac: float = 0.5) -> pd.DataFrame:
    """Tiene solo le colonne con frazione di gap < max_gap_frac (approx. match states)."""
    n_seqs = msa.shape[0]
    keep = []
    for c in range(msa.shape[1]):
        gaps = int((msa[:, c] == "-").sum())
        if gaps / n_seqs < max_gap_frac:
            keep.append(c)
    kept = counts.loc[keep].reset_index(drop=True)
    return kept


def main() -> None:
    try:
        import logomaker
    except ImportError as e:
        raise SystemExit(
            "logomaker non installato. Aggiungilo a requirements.txt e rilancia pip install -r requirements.txt"
        ) from e

    msa_fa = DATA_PROC / "train_aln.fasta"
    msa = _load_msa_matrix(msa_fa)
    counts = _counts_matrix(msa)
    match_counts = _filter_match_columns(counts, msa)

    info_df = logomaker.transform_matrix(
        match_counts,
        from_type="counts",
        to_type="information",
    )

    FIGURES.mkdir(parents=True, exist_ok=True)
    out_png = FIGURES / "fig_hmm_logo.png"

    fig_w = max(8.0, 0.35 * len(info_df))
    fig, ax = plt.subplots(figsize=(fig_w, 3.2))
    logomaker.Logo(info_df, ax=ax, color_scheme="chemistry")
    ax.set_ylabel("Information (bits)")
    ax.set_xlabel("Match-state position")
    ax.set_title("Custom Kunitz HMM \u2013 sequence logo from training MSA match columns")

    # Evidenzia le colonne con cisteina dominante (>= 50% Cys) -> 6 Cys canoniche.
    cys_positions = [i for i, row in info_df.iterrows() if match_counts.iloc[i].get("C", 0) / max(1, msa.shape[0]) >= 0.5]
    for cp in cys_positions:
        ax.annotate(
            "C*",
            xy=(cp, info_df.iloc[cp].max() + 0.1),
            ha="center",
            va="bottom",
            fontsize=9,
        )

    fig.tight_layout()
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"OK -> {out_png} (match cols={len(info_df)}, Cys-conserved={len(cys_positions)})")


if __name__ == "__main__":
    main()
