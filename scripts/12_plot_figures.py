#!/usr/bin/env python3
"""Figure minime: MCC vs soglia, confusion matrix alla soglia scelta."""

from __future__ import annotations

import csv
import math
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from Bio import SeqIO  # noqa: E402

from config import DATA_PROC, FIGURES, RESULTS  # noqa: E402
from progress import (  # noqa: E402
    add_artifacts,
    append_log,
    bump_phase,
    load_state,
    save_state,
    set_task_status,
)


def _read_official_threshold() -> float:
    p = RESULTS / "chosen_threshold.txt"
    with open(p, encoding="utf-8") as f:
        for line in f:
            if line.startswith("threshold="):
                return float(line.strip().split("=", 1)[1])
    raise RuntimeError(f"Missing threshold in {p}")


def _plot_alignment_frequency_heatmap(aln_fasta: Path, out_png: Path) -> None:
    """Heatmap posizione x aminoacido (frequenze colonna, gap esclusi dal denominatore)."""
    aas = "ACDEFGHIKLMNPQRSTVW"
    aa_index = {a: i for i, a in enumerate(aas)}
    seqs = [str(r.seq).upper() for r in SeqIO.parse(aln_fasta, "fasta")]
    if not seqs:
        return
    L = len(seqs[0])
    counts = [[0] * L for _ in range(len(aas))]
    for s in seqs:
        for j, ch in enumerate(s):
            if ch == "-" or ch == ".":
                continue
            if ch in aa_index:
                counts[aa_index[ch]][j] += 1
    arr = []
    for j in range(L):
        col = [counts[i][j] for i in range(len(aas))]
        tot = sum(col)
        if tot == 0:
            arr.append([0.0] * len(aas))
        else:
            arr.append([c / tot for c in col])

    M = np.array(arr).T  # 20 x L
    fig, ax = plt.subplots(figsize=(min(14, max(6, L * 0.12)), 4))
    im = ax.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_yticks(range(len(aas)))
    ax.set_yticklabels(list(aas))
    ax.set_xlabel("Alignment column")
    ax.set_title("Training alignment: per-position amino acid frequencies")
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="Frequency")
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def _plot_pdbe_fold_rmsd(qc_csv: Path, out_png: Path) -> None:
    """Scatter RMSD per catena PDBeFold (QC outlier, stile report Es2)."""
    if not qc_csv.is_file():
        return
    df = pd.read_csv(qc_csv)
    if df.empty or "mean_rmsd" not in df.columns:
        return
    df = df.copy()
    df["mean_rmsd"] = pd.to_numeric(df["mean_rmsd"], errors="coerce")
    df = df.dropna(subset=["mean_rmsd"])
    fig, ax = plt.subplots(figsize=(7, 4))
    colors = ["#d73027" if s == "excluded" else "#2c7fb8" for s in df.get("status", ["kept"] * len(df))]
    ax.scatter(df["efold_id"], df["mean_rmsd"], c=colors, s=80, edgecolors="k", linewidths=0.4)
    ax.axhline(df["mean_rmsd"].mean(), color="gray", linestyle="--", linewidth=1, label="Ensemble mean")
    ax.set_xlabel("PDB chain")
    ax.set_ylabel("Mean RMSD (Å)")
    ax.set_title("PDBeFold structural alignment QC")
    ax.tick_params(axis="x", rotation=45)
    plt.setp(ax.get_xticklabels(), ha="right", fontsize=8)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "F - Figure",
        "Grafici MCC e confusion matrix",
        "Stesura report finale",
    )
    df = pd.read_csv(RESULTS / "metrics_by_threshold.csv")
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(-df["threshold"].apply(math.log10), df["mcc"], marker="o")
    ax.set_xlabel("-log10(E-value soglia)")
    ax.set_ylabel("MCC")
    ax.set_title("MCC in funzione della soglia")
    ax.grid(True, alpha=0.3)
    p1 = FIGURES / "fig_mcc_vs_threshold.png"
    fig.tight_layout()
    fig.savefig(p1, dpi=150)
    plt.close(fig)

    thr = _read_official_threshold()
    mask = np.isclose(df["threshold"].astype(float).values, float(thr), rtol=0.0, atol=1e-12)
    if mask.any():
        best = df.iloc[int(np.where(mask)[0][0])]
    else:
        max_mcc = df["mcc"].max()
        bests = df[df["mcc"] == max_mcc]
        best = bests.loc[bests["threshold"].astype(float).idxmin()]
    tp, tn, fp, fn = int(best["tp"]), int(best["tn"]), int(best["fp"]), int(best["fn"])

    fig2, ax2 = plt.subplots(figsize=(4.5, 4))
    mat = [[tn, fp], [fn, tp]]
    im = ax2.imshow(mat, cmap="Blues")
    ax2.set_xticks([0, 1])
    ax2.set_yticks([0, 1])
    ax2.set_xticklabels(["Pred neg", "Pred pos"])
    ax2.set_yticklabels(["True neg", "True pos"])
    for (i, j), val in [((0, 0), tn), ((0, 1), fp), ((1, 0), fn), ((1, 1), tp)]:
        ax2.text(j, i, str(val), ha="center", va="center", color="black", fontsize=12)
    ax2.set_title(f"Confusion matrix (E<={thr:g})")
    fig2.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    p2 = FIGURES / "fig_confusion_matrix.png"
    fig2.tight_layout()
    fig2.savefig(p2, dpi=150)
    plt.close(fig2)

    fig3, ax3 = plt.subplots(figsize=(8, 2.2))
    ax3.axis("off")
    steps = [
        "UniProt training",
        "MMseqs2 cluster",
        "PDBeFold",
        "hmmbuild",
        "Swiss-Prot val",
        "BLAST decontam",
        "hmmsearch",
        "Metrics",
    ]
    x = [i * 1.15 for i in range(len(steps))]
    ax3.scatter(x, [0] * len(steps), s=120, c="#2c7fb8")
    for xi, t in zip(x, steps):
        ax3.text(xi, 0.12, t, ha="center", va="bottom", fontsize=9)
    for i in range(len(x) - 1):
        ax3.plot([x[i], x[i + 1]], [0, 0], c="gray", linewidth=1)
    ax3.set_xlim(-0.6, x[-1] + 0.6)
    ax3.set_ylim(-0.35, 0.35)
    ax3.set_title("Pipeline (riproducibile via script)")
    p3 = FIGURES / "fig_pipeline.png"
    fig3.tight_layout()
    fig3.savefig(p3, dpi=150)
    plt.close(fig3)

    p4 = FIGURES / "fig_training_alignment_frequencies.png"
    _plot_alignment_frequency_heatmap(DATA_PROC / "train_aln.fasta", p4)

    p5 = FIGURES / "fig_pdbe_fold_rmsd.png"
    _plot_pdbe_fold_rmsd(RESULTS / "pdbe_fold_qc.csv", p5)

    tab = RESULTS / "table_metrics_summary.csv"
    with open(tab, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["threshold", "mcc", "precision", "recall", "tp", "tn", "fp", "fn"])
        for _, r in df.iterrows():
            w.writerow(
                [
                    r["threshold"],
                    f"{r['mcc']:.6f}",
                    f"{r['precision']:.6f}",
                    f"{r['recall']:.6f}",
                    int(r["tp"]),
                    int(r["tn"]),
                    int(r["fp"]),
                    int(r["fn"]),
                ]
            )

    append_log(state, f"Figure salvate: {p1}, {p2}, {p3}, {p4}, {p5}; tabella {tab}.")
    add_artifacts(state, [p1, p2, p3, p4, p5, tab])
    set_task_status(state, "produce-figures", "completed")
    save_state(state)
    print("OK figures")


if __name__ == "__main__":
    main()
