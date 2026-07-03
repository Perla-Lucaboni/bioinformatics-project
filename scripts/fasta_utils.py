from __future__ import annotations

from pathlib import Path

from Bio import SeqIO


def count_sequences(path: Path) -> int:
    return sum(1 for _ in SeqIO.parse(path, "fasta"))


def filter_min_cysteines(in_fasta: Path, out_fasta: Path, min_cys: int = 6) -> tuple[int, int]:
    """Mantiene sequenze con almeno min_cys cisteine (letterale)."""
    kept, total = 0, 0
    out_records = []
    for rec in SeqIO.parse(in_fasta, "fasta"):
        total += 1
        if str(rec.seq).count("C") >= min_cys:
            kept += 1
            out_records.append(rec)
    SeqIO.write(out_records, out_fasta, "fasta")
    return kept, total
