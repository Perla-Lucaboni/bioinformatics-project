"""Download sequenze da UniProt REST (streaming)."""

from __future__ import annotations

import logging
import re
import time
from collections.abc import Mapping
from datetime import datetime, timezone
from pathlib import Path

import requests

log = logging.getLogger(__name__)


def _append_uniprot_fetch_log(out_fasta: Path, headers: Mapping[str, str]) -> None:
    """Annota data/ora e header release (se presente) per tracciabilità nel report."""
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    logp = out_fasta.parent / "uniprot_fetch_log.txt"
    rel = (
        headers.get("X-UniProt-Release")
        or headers.get("x-uniprot-release")
        or headers.get("X-API-Deprecation")
        or "n/a"
    )
    when = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    line = f"{when}\t{out_fasta.name}\trelease_header={rel}\n"
    with open(logp, "a", encoding="utf-8") as fh:
        fh.write(line)


def stream_fasta_to_file(url: str, params: dict, out_fasta: Path, timeout: int = 600) -> int:
    """Scarica FASTA in streaming. Ritorna numero di byte scritti."""
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with requests.get(url, params=params, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        _append_uniprot_fetch_log(out_fasta, r.headers)
        with open(out_fasta, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 256):
                if chunk:
                    fh.write(chunk)
                    n += len(chunk)
                time.sleep(0)  # cooperative yield
    return n


def fetch_query_fasta(query: str, out_fasta: Path) -> int:
    params = {
        "query": query,
        "format": "fasta",
        "compressed": "false",
    }
    return stream_fasta_to_file(
        "https://rest.uniprot.org/uniprotkb/stream",
        params,
        out_fasta,
    )


def _next_url_from_link_header(link_header: str | None) -> str | None:
    if not link_header:
        return None
    for part in link_header.split(","):
        if 'rel="next"' in part:
            m = re.search(r"<([^>]+)>", part)
            if m:
                return m.group(1)
    return None


def search_accessions_paginated(
    query: str,
    max_accessions: int,
    page_size: int,
) -> list[str]:
    """Raccoglie accessioni UniProtKB via search API (JSON + header Link)."""
    accessions: list[str] = []
    url = "https://rest.uniprot.org/uniprotkb/search"
    params: dict | None = {
        "query": query,
        "format": "json",
        "fields": "accession",
        "size": str(min(page_size, max_accessions)),
    }
    while len(accessions) < max_accessions:
        r = requests.get(url, params=params, timeout=120)
        r.raise_for_status()
        data = r.json()
        for item in data.get("results", []):
            acc = item.get("primaryAccession")
            if acc:
                accessions.append(acc)
            if len(accessions) >= max_accessions:
                return accessions
        next_url = _next_url_from_link_header(r.headers.get("Link"))
        if not next_url:
            break
        url = next_url
        params = None
    return accessions


def fetch_fasta_by_accession_batches(
    accessions: list[str],
    out_fasta: Path,
    batch: int = 80,
) -> None:
    """
    Scarica FASTA per lista di accessioni, usando query accession:(A OR B ...).
    Batch piccoli per evitare URL troppo lunghi.
    """
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fasta, "wb") as out:
        for i in range(0, len(accessions), batch):
            chunk = accessions[i : i + batch]
            inner = " OR ".join(chunk)
            query = f"accession:({inner})"
            params = {"query": query, "format": "fasta", "compressed": "false"}
            r = requests.get(
                "https://rest.uniprot.org/uniprotkb/stream",
                params=params,
                timeout=600,
            )
            r.raise_for_status()
            _append_uniprot_fetch_log(out_fasta, r.headers)
            out.write(r.content)
