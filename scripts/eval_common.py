"""Funzioni condivise per parsing hmmsearch domtblout e accessioni."""

from __future__ import annotations

import math
import re
from pathlib import Path

from Bio import SearchIO

from config import ROOT, rel_path


def sanitize_domtblout_headers(domtblout: Path) -> None:
    """Rimuove path assoluti dall'header HMMER (righe che iniziano con #)."""
    if not domtblout.is_file():
        return
    root = str(ROOT.resolve())
    lines = domtblout.read_text(encoding="utf-8").splitlines(keepends=True)
    out: list[str] = []
    for line in lines:
        if line.startswith("#"):
            line = line.replace(root + "/", "").replace(root, ".")
        out.append(line)
    domtblout.write_text("".join(out), encoding="utf-8")


def parse_uniprot_acc(seqid: str) -> str | None:
    m = re.match(r"sp\|([^|]+)\|", seqid) or re.match(r"tr\|([^|]+)\|", seqid)
    if m:
        return m.group(1)
    return seqid.split()[0] if seqid else None


def parse_best_domain_eval(domtblout: Path) -> dict[str, float]:
    """Seq id (header) -> miglior domain E-value."""
    best: dict[str, float] = {}
    for qresult in SearchIO.parse(str(domtblout), "hmmsearch3-domtab"):
        for hit in qresult:
            tid = hit.id
            ev_min = math.inf
            for hsp in hit.hsps:
                ev_min = min(ev_min, hsp.evalue)
            if ev_min < math.inf:
                prev = best.get(tid, math.inf)
                best[tid] = min(prev, ev_min)
    return best


def accession_to_best_e(domtblout: Path) -> dict[str, float]:
    """Accession UniProt -> min E-value su tutti i match per quella accession."""
    raw = parse_best_domain_eval(domtblout)
    acc_to: dict[str, float] = {}
    for seqid, ev in raw.items():
        acc = parse_uniprot_acc(seqid)
        if not acc:
            continue
        prev = acc_to.get(acc, math.inf)
        acc_to[acc] = min(prev, ev)
    return acc_to
