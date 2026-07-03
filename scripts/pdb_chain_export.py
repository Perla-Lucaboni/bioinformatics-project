#!/usr/bin/env python3
"""
Esporta catene PDB per PDBeFold a partire da results/training_pdb_table.csv.

Genera:
  - data_processed/pdb_efold_ids.txt  (formato PDBID:CHAIN, una riga per entry)
  - data_processed/train_pdb_chains.fasta  (sequenze estratte dalle catene PDB)
  - data_processed/pdb_seed/*.pdb  (file a catena singola per Foldseek/QC)
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import requests
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, PPBuilder, Select
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from config import DATA_PROC, PDB_CHAIN_MAX_LEN, PDB_CHAIN_MIN_LEN, RESULTS


class _ChainSelect(Select):
    """Filtra il parser PDB per scrivere solo la catena indicata."""

    def __init__(self, chain_id: str) -> None:
        self.chain_id = chain_id

    def accept_chain(self, chain) -> bool:  # noqa: ANN001
        return chain.id == self.chain_id


def parse_chain_spec(chain_field: str) -> str:
    """UniProt 'Chains' puo' essere 'A', 'A/B/C' o 'A=1-58': prende la prima lettera."""
    token = chain_field.split("/")[0].strip()
    if "=" in token:
        token = token.split("=")[0].strip()
    return token


def download_pdb(pdb_id: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = f"https://files.rcsb.org/download/{pdb_id.lower()}.pdb"
    resp = requests.get(url, timeout=120)
    resp.raise_for_status()
    dest.write_bytes(resp.content)
    return dest


def extract_chain_sequence(full_pdb: Path, chain_id: str) -> str:
    """Ricostruisce la sequenza aminoacidica dalla catena PDB (residui risolti)."""
    structure = PDBParser(QUIET=True).get_structure("x", full_pdb)
    model = structure[0]
    ppb = PPBuilder()
    peptides = ppb.build_peptides(model[chain_id])
    return "".join(str(p.get_sequence()) for p in peptides)


def write_single_chain_pdb(full_pdb: Path, chain_id: str, out_pdb: Path) -> None:
    structure = PDBParser(QUIET=True).get_structure("x", full_pdb)
    io = PDBIO()
    io.set_structure(structure)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(out_pdb), select=_ChainSelect(chain_id))


@dataclass
class ChainExportRow:
    uniprot_accession: str
    pdb_id: str
    pdb_chain: str
    efold_id: str
    chain_length: int
    length_flag: str  # ok | short | long


def export_pdb_chains(
    table_csv: Path | None = None,
    pdb_dir: Path | None = None,
    ids_out: Path | None = None,
    fasta_out: Path | None = None,
) -> list[ChainExportRow]:
    """
    Scarica le catene PDB dei rappresentanti e scrive input PDBeFold + FASTA catene.
    Ritorna metadati per QC lunghezza (40-80 aa come da guida corso).
    """
    table_csv = table_csv or (RESULTS / "training_pdb_table.csv")
    pdb_dir = pdb_dir or (DATA_PROC / "pdb_seed")
    ids_out = ids_out or (DATA_PROC / "pdb_efold_ids.txt")
    fasta_out = fasta_out or (DATA_PROC / "train_pdb_chains.fasta")

    cache = pdb_dir / "_full"
    cache.mkdir(parents=True, exist_ok=True)

    rows_meta: list[ChainExportRow] = []
    records: list[SeqRecord] = []
    efold_lines: list[str] = []

    for row in csv.DictReader(open(table_csv, newline="", encoding="utf-8")):
        acc = row["uniprot_accession"]
        pdb_id = row["pdb_id"].upper()
        chain = parse_chain_spec(row["pdb_chain"])
        efold_id = f"{pdb_id}:{chain}"

        full = cache / f"{pdb_id}.pdb"
        if not full.is_file():
            download_pdb(pdb_id, full)

        out_pdb = pdb_dir / f"{acc}_{pdb_id}_{chain}.pdb"
        write_single_chain_pdb(full, chain, out_pdb)
        seq = extract_chain_sequence(full, chain)
        chain_len = len(seq)

        if chain_len < PDB_CHAIN_MIN_LEN:
            flag = "short"
        elif chain_len > PDB_CHAIN_MAX_LEN:
            flag = "long"
        else:
            flag = "ok"

        rows_meta.append(
            ChainExportRow(
                uniprot_accession=acc,
                pdb_id=pdb_id,
                pdb_chain=chain,
                efold_id=efold_id,
                chain_length=chain_len,
                length_flag=flag,
            )
        )
        efold_lines.append(efold_id)
        # Header traccia UniProt e PDB per hmmsearch self-check e report.
        records.append(
            SeqRecord(
                Seq(seq),
                id=f"{acc}|{efold_id}",
                description=f"UniProt={acc} PDB={efold_id} len={chain_len}",
            )
        )

    ids_out.parent.mkdir(parents=True, exist_ok=True)
    ids_out.write_text("\n".join(efold_lines) + "\n", encoding="utf-8")
    SeqIO.write(records, fasta_out, "fasta")
    return rows_meta
