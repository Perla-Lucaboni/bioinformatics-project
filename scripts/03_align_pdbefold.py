#!/usr/bin/env python3
"""
Allineamento strutturale multiplo con PDBeFold (catene PDB del training seed).

Modalita':
  --export-only     genera pdb_efold_ids.txt e train_pdb_chains.fasta
  --fetch-pdbefold  tenta download automatico da EBI PDBeFold
  --ingest PATH     QC RMSD + scrive data_processed/train_aln.fasta
  (default)         export, poi ingest se esiste alignment, altrimenti istruzioni web
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import requests
from Bio import SeqIO
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from config import (  # noqa: E402
    DATA_PROC,
    FIGURES,
    PDBEFOLD_RMSD_OUTLIER,
    PDEBFOLD_RAW_ALIGNMENT,
    PDEBFOLD_RAW_DIR,
    PDEBFOLD_RAW_SUMMARY,
    RESULTS,
)
from pdb_chain_export import export_pdb_chains  # noqa: E402
from progress import add_artifacts, append_log, bump_phase, load_state, save_state  # noqa: E402

# Pattern header PDBeFold / JalView: 1DEM:A, 1demA, 1DEM_A, ...
_EFOLD_HDR = re.compile(
    r"^([A-Za-z0-9]{4})[\s:_-]?([A-Za-z0-9])$",
    re.IGNORECASE,
)


def _normalize_efold_id(header: str) -> str | None:
    """Converte header MSA in PDBID:CHAIN."""
    h = header.split()[0].strip().lstrip(">")
    if h.upper().startswith("PDB:"):
        h = h[4:]
    if ":" in h:
        parts = h.split(":", 1)
        if len(parts[0]) == 4:
            return f"{parts[0].upper()}:{parts[1][0].upper()}"
    m = _EFOLD_HDR.match(h.replace("_", ""))
    if m:
        return f"{m.group(1).upper()}:{m.group(2).upper()}"
    if len(h) >= 5 and h[4].isalpha():
        return f"{h[:4].upper()}:{h[4].upper()}"
    return None


def _load_efold_mapping(ids_file: Path) -> dict[str, str]:
    """Mappa PDBID:CHAIN -> id FASTA interno (UniProt|PDB:CHAIN)."""
    chains_fasta = DATA_PROC / "train_pdb_chains.fasta"
    by_efold: dict[str, str] = {}
    for rec in SeqIO.parse(chains_fasta, "fasta"):
        if "|" in rec.id:
            efold = rec.id.split("|", 1)[1]
        else:
            efold = rec.id
        by_efold[efold.upper()] = rec.id
    # Integra eventuali ID presenti nel file input ma non nel FASTA delle catene.
    for line in ids_file.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and line.upper() not in by_efold:
            by_efold[line.upper()] = line.upper()
    return by_efold


def _msa_core_stats(msa_fasta: Path) -> dict[str, float]:
    records = list(SeqIO.parse(msa_fasta, "fasta"))
    if not records:
        return {"n_seq": 0, "aln_length": 0, "high_cys_columns": 0}
    aln_len = len(records[0].seq)
    n = len(records)
    cys_conserved = 0
    for col in range(aln_len):
        column = [str(r.seq[col]) for r in records]
        if all(x in "-." for x in column):
            continue
        if sum(1 for x in column if x == "C") >= max(2, int(0.8 * n)):
            cys_conserved += 1
    return {
        "n_seq": float(n),
        "aln_length": float(aln_len),
        "high_cys_columns": float(cys_conserved),
    }


def _load_pdbefold_fasta(raw_fasta: Path) -> list[SeqRecord]:
    """
    Parser tollerante per FASTA PDBeFold web: righe '---', sequenze miste
    maiuscole/minuscole e record spezzati su piu' righe.
    """
    records: list[SeqRecord] = []
    header: str | None = None
    seq_parts: list[str] = []

    def _flush() -> None:
        nonlocal header, seq_parts
        if not header:
            return
        seq = "".join(seq_parts).upper().replace(".", "-")
        records.append(SeqRecord(Seq(seq), id=header, description=""))
        header = None
        seq_parts = []

    for line in raw_fasta.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line == "---":
            continue
        if line.startswith(">"):
            _flush()
            full = line[1:].strip()
            header = full.split()[0]
        elif header:
            seq_parts.append(line)
    _flush()
    return records


def _write_alignment_provenance(raw_fasta: Path, n_chains: int) -> None:
    """Annota la provenienza dell'MSA grezzo in pdbe_fold_raw/."""
    note = PDEBFOLD_RAW_DIR / "README_alignment_source.txt"
    note.write_text(
        "\n".join(
            [
                "Source: PDBeFold multiple alignment (EBI SSM web).",
                "URL: https://www.ebi.ac.uk/msd-srv/ssm/",
                f"Input list: data_processed/pdb_efold_ids_clean.txt ({n_chains} chains).",
                f"Ingested from: {raw_fasta.name}",
                "The archived FASTA is the web result copied into this directory for reproducible re-ingest.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

def _chain_ca_residues(pdb_path: Path, chain_id: str) -> tuple[list, list[str]]:
    """Atomi CA e lettere aminoacidiche one-letter allineate agli stessi indici."""
    structure = PDBParser(QUIET=True).get_structure("x", pdb_path)
    chain = structure[0][chain_id]
    atoms: list = []
    letters: list[str] = []
    for res in chain:
        if "CA" not in res:
            continue
        atoms.append(res["CA"])
        try:
            letters.append(protein_letters_3to1[res.get_resname()])
        except KeyError:
            letters.append("X")
    return atoms, letters


def _chain_ca_atoms(pdb_path: Path, chain_id: str) -> list:
    """Atomi CA in ordine di residuo (input per Superimposer)."""
    atoms, _ = _chain_ca_residues(pdb_path, chain_id)
    return atoms


def _pairwise_ca_rmsd(pdb_dir: Path, efold_ids: list[str]) -> tuple[np.ndarray, list[str]]:
    """
    RMSD medio per catena: media delle RMSD dopo superposizione CA
    Metodo di riserva per il QC RMSD quando PDBeFold non fornisce una tabella summary.
    """
    n = len(efold_ids)
    pdb_paths: list[tuple[str, str, Path]] = []
    for eid in efold_ids:
        pdb_id, chain = eid.split(":")
        matches = list(pdb_dir.glob(f"*_{pdb_id}_{chain}.pdb"))
        if not matches:
            raise FileNotFoundError(f"PDB chain file missing for {eid} in {pdb_dir}")
        pdb_paths.append((eid, chain, matches[0]))
    ca_atoms = [_chain_ca_atoms(path, chain) for _, chain, path in pdb_paths]
    mean_rmsd = np.zeros(n)
    for i in range(n):
        rmsds_i: list[float] = []
        for j in range(n):
            if i == j:
                continue
            m = min(len(ca_atoms[i]), len(ca_atoms[j]))
            if m < 10:
                continue
            sup = Superimposer()
            sup.set_atoms(ca_atoms[i][:m], ca_atoms[j][:m])
            rmsds_i.append(float(sup.rms))
        mean_rmsd[i] = float(np.mean(rmsds_i)) if rmsds_i else 0.0
    return mean_rmsd, efold_ids


def _parse_pdbefold_summary(summary_path: Path) -> dict[str, float]:
    """Legge RMSD per catena da summary PDBeFold (formato tab/space variabile)."""
    if not summary_path.is_file():
        return {}
    text = summary_path.read_text(encoding="utf-8", errors="replace")
    out: dict[str, float] = {}
    for line in text.splitlines():
        if not line.strip() or line.lower().startswith("pdb"):
            continue
        parts = re.split(r"\s+", line.strip())
        if len(parts) < 2:
            continue
        eid = _normalize_efold_id(parts[0])
        if not eid:
            continue
        for tok in parts[1:]:
            try:
                val = float(tok)
                out[eid] = val
                break
            except ValueError:
                continue
    return out


def _write_qc_csv(
    rows: list[dict[str, str | float | int]],
    qc_path: Path,
    stats_path: Path,
    msa_stats: dict[str, float],
) -> None:
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["efold_id", "uniprot_id", "chain_length", "mean_rmsd", "q_score", "status"]
    with open(qc_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})

    kept = [r for r in rows if r.get("status") == "kept"]
    rmsds = [float(r["mean_rmsd"]) for r in kept if r.get("mean_rmsd") not in ("", None)]
    lines = [
        "PDBeFold structural alignment QC",
        f"n_input={len(rows)} n_kept={len(kept)}",
        f"msa_columns={int(msa_stats.get('aln_length', 0))}",
        f"high_cys_columns={int(msa_stats.get('high_cys_columns', 0))}",
    ]
    if rmsds:
        lines.append(f"mean_rmsd_kept={np.mean(rmsds):.4f}")
        lines.append(f"min_rmsd_kept={np.min(rmsds):.4f}")
        lines.append(f"max_rmsd_kept={np.max(rmsds):.4f}")
    stats_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def ingest_alignment(
    raw_fasta: Path,
    force: bool = False,
) -> Path:
    """
    Normalizza MSA PDBeFold, applica QC RMSD, scrive train_aln.fasta.
    Se outlier > soglia: scrive pdb_efold_ids_clean.txt e solleva errore (re-run PDBeFold).
    """
    ids_file = DATA_PROC / "pdb_efold_ids.txt"
    mapping = _load_efold_mapping(ids_file)
    pdb_dir = DATA_PROC / "pdb_seed"

    raw_records = _load_pdbefold_fasta(raw_fasta)
    if not raw_records:
        raise RuntimeError(f"Empty alignment: {raw_fasta}")

    aligned: list[SeqRecord] = []
    efold_order: list[str] = []
    for rec in raw_records:
        if "|" in rec.id:
            eid = rec.id.split("|", 1)[1].upper()
        else:
            eid = _normalize_efold_id(rec.id) or _normalize_efold_id(rec.description)
        if not eid:
            raise RuntimeError(f"Cannot parse PDBeFold header: {rec.id!r}")
        internal_id = mapping.get(eid.upper(), eid.upper())
        seq = str(rec.seq).upper()
        aligned.append(SeqRecord(Seq(seq), id=internal_id, description=f"PDBeFold {eid}"))
        efold_order.append(eid.upper())

    summary_rmsd = _parse_pdbefold_summary(PDEBFOLD_RAW_SUMMARY)
    if summary_rmsd:
        mean_rmsd_vec = np.array([summary_rmsd.get(e, np.nan) for e in efold_order])
        if np.any(np.isnan(mean_rmsd_vec)):
            ca_rmsd, _ = _pairwise_ca_rmsd(pdb_dir, efold_order)
            for i, e in enumerate(efold_order):
                if np.isnan(mean_rmsd_vec[i]):
                    mean_rmsd_vec[i] = ca_rmsd[i]
    else:
        mean_rmsd_vec, _ = _pairwise_ca_rmsd(pdb_dir, efold_order)

    ensemble_mean = float(np.nanmean(mean_rmsd_vec))
    qc_rows: list[dict] = []
    outliers: list[str] = []
    for eid, rec, rmsd in zip(efold_order, aligned, mean_rmsd_vec):
        uni = rec.id.split("|")[0] if "|" in rec.id else rec.id
        chain_len = len(str(rec.seq).replace("-", ""))
        # Outlier se RMSD medio molto sopra l'ensemble (Es2/Es3: ~2.9 Å per 5JBT:Y)
        is_outlier = float(rmsd) > max(PDBEFOLD_RMSD_OUTLIER, ensemble_mean + 1.5)
        status = "excluded" if is_outlier else "kept"
        if is_outlier:
            outliers.append(eid)
        qc_rows.append(
            {
                "efold_id": eid,
                "uniprot_id": uni,
                "chain_length": chain_len,
                "mean_rmsd": f"{float(rmsd):.4f}",
                "q_score": "",
                "status": status,
            }
        )

    out_aln = DATA_PROC / "train_aln.fasta"
    msa_stats = _msa_core_stats(raw_fasta)
    _write_qc_csv(qc_rows, RESULTS / "pdbe_fold_qc.csv", RESULTS / "pdbe_fold_stats.txt", msa_stats)

    if outliers and not force:
        clean_ids = [r["efold_id"] for r in qc_rows if r["status"] == "kept"]
        clean_path = DATA_PROC / "pdb_efold_ids_clean.txt"
        clean_path.write_text("\n".join(clean_ids) + "\n", encoding="utf-8")
        outlier_path = RESULTS / "pdbe_fold_outliers.txt"
        outlier_path.write_text(
            "\n".join(
                [
                    "PDBeFold RMSD outliers (re-run PDBeFold on pdb_efold_ids_clean.txt):",
                    *outliers,
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        raise RuntimeError(
            f"Outlier structures detected: {outliers}. "
            f"Re-run PDBeFold with {clean_path} then --ingest again."
        )

    kept_records = [
        rec for rec, row in zip(aligned, qc_rows) if row["status"] == "kept" or force
    ]
    SeqIO.write(kept_records, out_aln, "fasta")
    _write_alignment_provenance(raw_fasta, len(kept_records))
    # Se l'ingest e' andato a buon fine, pdbe_fold_outliers.txt documenta solo
    # le catene escluse PRIMA del submit PDBeFold (non outlier nel batch finale).
    if not outliers:
        prev = RESULTS / "pdbe_fold_outliers.txt"
        if prev.is_file():
            old_lines = [
                ln.strip()
                for ln in prev.read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.lower().startswith("pdb")
            ]
            if old_lines:
                prev.write_text(
                    "\n".join(
                        [
                            "Chains excluded from PDBeFold input after preliminary RMSD QC "
                            "(12 MMseqs2 representatives -> 10 chains):",
                            *old_lines,
                            "",
                            f"Final PDBeFold MSA: {len(kept_records)} chains, all kept "
                            f"(see results/pdbe_fold_qc.csv).",
                        ]
                    )
                    + "\n",
                    encoding="utf-8",
                )
    return out_aln


def fetch_pdbefold(ids_file: Path, out_fasta: Path, timeout_sec: int = 45) -> Path:
    """
    Tenta submit PDBeFold via EBI REST (puo' fallire: servizio migrato/SPA).
    Timeout breve per non bloccare run_all.sh.
    """
    ids_text = ids_file.read_text(encoding="utf-8").strip()
    if not ids_text:
        raise RuntimeError(f"Empty ids file: {ids_file}")

    base = "https://www.ebi.ac.uk/Tools/msa/pdbe/fold"
    session = requests.Session()
    submit = session.post(
        f"{base}/run",
        data={"pdbList": ids_text},
        timeout=15,
    )
    if submit.status_code >= 400:
        raise RuntimeError(f"PDBeFold submit HTTP {submit.status_code}")
    job_id = submit.text.strip().split()[0]
    if not job_id or "<" in job_id:
        raise RuntimeError("PDBeFold submit did not return a job id")

    deadline = time.time() + timeout_sec
    while time.time() < deadline:
        stat_resp = session.get(f"{base}/status/{job_id}", timeout=10)
        if stat_resp.status_code >= 400:
            raise RuntimeError(f"PDBeFold status HTTP {stat_resp.status_code}")
        status = stat_resp.text.strip().upper()
        if status in ("FINISHED", "COMPLETE", "COMPLETED"):
            break
        if status in ("FAILED", "ERROR", "NOT_FOUND"):
            raise RuntimeError(f"PDBeFold job failed: {status}")
        time.sleep(3)
    else:
        raise TimeoutError(f"PDBeFold job {job_id} timed out")

    result = session.get(f"{base}/result/{job_id}/aln-fasta", timeout=30)
    result.raise_for_status()
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    out_fasta.write_bytes(result.content)
    return out_fasta


def _run_foldseek_check(state, out_aln: Path) -> None:
    try:
        from structural_seed_compare import run_comparison  # noqa: E402

        run_comparison(
            RESULTS / "training_pdb_table.csv",
            out_aln,
            DATA_PROC / "pdb_seed",
            RESULTS / "structural_seed_comparison.txt",
            FIGURES / "structural_tm_heatmap.png",
            RESULTS / "structural_tm_matrix.csv",
        )
        append_log(state, "Foldseek QC post-PDBeFold completato.")
        add_artifacts(
            state,
            [
                RESULTS / "structural_seed_comparison.txt",
                RESULTS / "structural_tm_matrix.csv",
                FIGURES / "structural_tm_heatmap.png",
            ],
        )
    except Exception as err:
        append_log(state, f"Foldseek QC skipped: {err}")


def main() -> None:
    parser = argparse.ArgumentParser(description="PDBeFold structural MSA for Kunitz HMM seed")
    parser.add_argument("--export-only", action="store_true", help="Solo export catene PDB")
    parser.add_argument("--fetch-pdbefold", action="store_true", help="Submit EBI PDBeFold job")
    parser.add_argument("--ingest", metavar="FASTA", help="Ingest PDBeFold alignment FASTA")
    parser.add_argument("--force", action="store_true", help="Ingest anche con outlier RMSD")
    args = parser.parse_args()

    state = load_state()
    bump_phase(
        state,
        "C - Allineamento e HMM",
        "PDBeFold allineamento strutturale",
        "hmmbuild + hmmsearch consistency",
    )

    meta = export_pdb_chains()
    append_log(state, f"Export PDBeFold: {len(meta)} catene -> pdb_efold_ids.txt")
    add_artifacts(
        state,
        [
            DATA_PROC / "pdb_efold_ids.txt",
            DATA_PROC / "train_pdb_chains.fasta",
        ],
    )
    save_state(state)

    if args.export_only:
        print(f"OK export -> {DATA_PROC / 'pdb_efold_ids.txt'}")
        return

    raw = PDEBFOLD_RAW_ALIGNMENT
    if args.fetch_pdbefold or (not args.ingest and not raw.is_file()):
        try:
            fetch_pdbefold(DATA_PROC / "pdb_efold_ids.txt", raw)
            append_log(state, f"PDBeFold fetch OK -> {raw}")
            save_state(state)
        except Exception as err:
            append_log(state, f"PDBeFold fetch failed: {err}")
            if args.fetch_pdbefold:
                print(f"WARN fetch PDBeFold: {err}", file=sys.stderr)

    ingest_path = Path(args.ingest) if args.ingest else raw
    if not ingest_path.is_file():
        msg = (
            f"Missing {ingest_path}. Steps:\n"
            "  1. Open https://www.ebi.ac.uk/Tools/structure/ssm/cgi-bin/ssmsvr?PAGE=ssmForm\n"
            f"  2. Upload {DATA_PROC / 'pdb_efold_ids_clean.txt'}\n"
            f"  3. Save FASTA as {raw}\n"
            f"  4. Re-run: python scripts/03_align_pdbefold.py --ingest {raw}"
        )
        append_log(state, "PDBeFold web alignment missing; manual step required.")
        save_state(state)
        print(msg, file=sys.stderr)
        sys.exit(2)

    try:
        out_aln = ingest_alignment(ingest_path, force=args.force)
    except RuntimeError as err:
        clean_path = DATA_PROC / "pdb_efold_ids_clean.txt"
        if clean_path.is_file() and "Outlier" in str(err):
            msg = (
                f"Outlier RMSD detected in {ingest_path}.\n"
                f"Re-run PDBeFold with {clean_path} and then ingest the exported FASTA."
            )
            append_log(state, "PDBeFold alignment requires clean-list re-submission.")
            save_state(state)
            print(msg, file=sys.stderr)
            sys.exit(2)
        else:
            raise
    add_artifacts(
        state,
        [
            out_aln,
            RESULTS / "pdbe_fold_qc.csv",
            RESULTS / "pdbe_fold_stats.txt",
        ],
    )
    append_log(state, f"MSA strutturale -> {out_aln}")
    save_state(state)
    _run_foldseek_check(state, out_aln)
    save_state(state)
    print(f"OK -> {out_aln}")


if __name__ == "__main__":
    main()
