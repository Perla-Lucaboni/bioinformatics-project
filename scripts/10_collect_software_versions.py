#!/usr/bin/env python3
"""Raccoglie versioni degli eseguibili esterni (HMMER, MMseqs2, BLAST+, Foldseek) per riproducibilità."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path.insert(0, str(Path(__file__).parent))

from config import RESULTS  # noqa: E402
from progress import (  # noqa: E402
    add_artifacts,
    append_log,
    bump_phase,
    load_state,
    save_state,
    set_task_status,
)


def _run(cmd: list[str], timeout: int = 15) -> str:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, check=False)
        out = (p.stdout or "") + (p.stderr or "")
        return out.strip() or f"(exit {p.returncode}, no output)"
    except FileNotFoundError:
        return "(executable not found on PATH)"
    except Exception as e:  # noqa: BLE001
        return f"(error: {e!r})"


def _first_lines(text: str, n: int = 4) -> str:
    ls = [ln for ln in text.splitlines() if ln.strip()][:n]
    return "\n".join(ls) if ls else text[:200]


def main() -> None:
    state = load_state()
    bump_phase(
        state,
        "G - Report / versioni software",
        "Raccolta versioni HMMER, MMseqs2, BLAST+, Foldseek",
        "Eseguire plot figure e report",
    )
    set_task_status(state, "collect-software-versions", "in_progress")
    save_state(state)

    chunks: list[str] = [
        "Software versions captured from external tools on PATH during pipeline execution.",
        "",
    ]

    specs = [
        ("hmmbuild", ["hmmbuild", "-h"]),
        ("hmmsearch", ["hmmsearch", "-h"]),
        ("mmseqs", ["mmseqs", "version"]),
        ("blastp", ["blastp", "-version"]),
        ("foldseek", ["foldseek", "version"]),
    ]

    for name, cmd in specs:
        raw = _run(cmd)
        chunks.append(f"{name}")
        chunks.append("")
        if name in ("hmmbuild", "hmmsearch"):
            # prime righe contengono tipicamente la versione HMMER
            excerpt = _first_lines(raw, 6)
        else:
            excerpt = _first_lines(raw, 8)
        chunks.append("```")
        chunks.append(excerpt)
        chunks.append("```")
        chunks.append("")

    chunks.append("PDBeFold")
    chunks.append("")
    chunks.append(
        "Web service: https://www.ebi.ac.uk/msa/pdbe/fold/ "
        "(multiple structural alignment; input `data_processed/pdb_efold_ids.txt`)."
    )
    chunks.append("")

    out = RESULTS / "software_versions.txt"
    out.write_text("\n".join(chunks), encoding="utf-8")

    set_task_status(state, "collect-software-versions", "completed")
    add_artifacts(state, [out])
    append_log(state, f"Versioni software scritte: {out}")
    save_state(state)
    print(f"OK -> {out}")


if __name__ == "__main__":
    main()
