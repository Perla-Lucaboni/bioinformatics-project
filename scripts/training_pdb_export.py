"""Esporta metadati PDB/UniProt per i rappresentanti del training (tabella report §2.2)."""

from __future__ import annotations

import csv
import re
import time
from pathlib import Path

import requests
from Bio import SeqIO

UNIPROT_JSON = "https://rest.uniprot.org/uniprotkb/{acc}.json"

# Catene escluse dal submit PDBeFold dopo pre-screening RMSD (vedi pdbe_fold_outliers.txt).
_PDEBFOLD_EXCLUDED = {"2JOT:A", "2M01:A"}

# Header FASTA UniProt: sp|ACCESSION|...
_ACC_RE = re.compile(r"sp\|([A-Z0-9]+)\|")


def _accession_from_record(record_id: str) -> str:
    m = _ACC_RE.search(record_id)
    if m:
        return m.group(1)
    # fallback: primo token dopo sp| o id grezzo
    parts = record_id.split("|")
    if len(parts) >= 2:
        return parts[1]
    return record_id.split()[0]


def _primary_pdb(entry: dict) -> tuple[str, str, str, int]:
    """Primo xref PDB + numero totale xref PDB nell'entry UniProt."""
    pdbs = [r for r in entry.get("uniProtKBCrossReferences", []) if r.get("database") == "PDB"]
    if not pdbs:
        return "-", "-", "-", 0
    r0 = pdbs[0]
    props = {p["key"]: p["value"] for p in r0.get("properties", [])}
    chains = props.get("Chains", "?")
    chain = chains.split("=")[0] if "=" in chains else chains.split("/")[0]
    return r0["id"], chain, props.get("Method", "?"), len(pdbs)


def _short_name(entry: dict) -> str:
    rec = (entry.get("proteinDescription") or {}).get("recommendedName") or {}
    full = (rec.get("fullName") or {}).get("value", "")
    return (full[:48] + "…") if len(full) > 49 else full


def fetch_training_pdb_rows(rep_fasta: Path) -> list[dict[str, str]]:
    """Interroga UniProt REST per ogni rappresentante nel FASTA post-cluster."""
    rows: list[dict[str, str]] = []
    for rec in SeqIO.parse(rep_fasta, "fasta"):
        acc = _accession_from_record(rec.id)
        r = requests.get(UNIPROT_JSON.format(acc=acc), timeout=60)
        r.raise_for_status()
        entry = r.json()
        pdb_id, chain, method, n_pdb = _primary_pdb(entry)
        efold_id = f"{pdb_id}:{chain.split('/')[0]}"
        in_msa = "no" if efold_id.upper() in _PDEBFOLD_EXCLUDED else "yes"
        seq = entry.get("sequence") or {}
        length = str(seq.get("length", len(str(rec.seq))))
        n_cys = str(seq.get("value", str(rec.seq)).count("C"))
        rows.append(
            {
                "uniprot_accession": acc,
                "pdb_id": pdb_id,
                "pdb_chain": chain,
                "sequence_length": length,
                "cysteine_count": n_cys,
                "structure_method": method,
                "pdb_xref_count": str(n_pdb),
                "in_pdbe_msa": in_msa,
                "protein_name": _short_name(entry),
            }
        )
        time.sleep(0.25)
    return rows


def write_training_pdb_table(rep_fasta: Path, out_csv: Path) -> int:
    """Scrive results/training_pdb_table.csv; ritorna numero righe."""
    rows = fetch_training_pdb_rows(rep_fasta)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "uniprot_accession",
        "pdb_id",
        "pdb_chain",
        "sequence_length",
        "cysteine_count",
        "structure_method",
        "pdb_xref_count",
        "in_pdbe_msa",
        "protein_name",
    ]
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return len(rows)

