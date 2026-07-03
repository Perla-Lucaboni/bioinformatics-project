"""Parametri centralizzati per riproducibilità."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rel_path(path: Path | str) -> str:
    """Percorso relativo alla root del repo (mai path assoluti in log/output)."""
    p = Path(path)
    try:
        return str(p.resolve().relative_to(ROOT.resolve()))
    except ValueError:
        return p.name


DATA_RAW = ROOT / "data_raw"
DATA_PROC = ROOT / "data_processed"
MODELS = ROOT / "models"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
REPORT = ROOT / "report"

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"

# Training: Swiss-Prot, dominio Pfam Kunitz, con struttura PDB, lunghezza tipica dominio
QUERY_TRAINING = (
    "(reviewed:true) AND (fragment:false) AND (length:[45 TO 90]) "
    "AND (xref:pdb-*) AND (xref:pfam-PF00014)"
)

# Validazione positivi: tutte le entry Swiss-Prot con PF00014 (senza filtro PDB)
QUERY_VAL_POS = "(reviewed:true) AND (fragment:false) AND (xref:pfam-PF00014)"

# Negativi: reviewed senza annotazione Pfam PF00014 (campionamento via search)
QUERY_VAL_NEG = "(reviewed:true) AND (fragment:false) AND NOT (xref:pfam-PF00014)"

MMSEQS_MIN_SEQ_ID = 0.9
MMSEQS_COVERAGE = 0.8

# Catene PDB per PDBeFold (dominio Kunitz singolo, guida corso/Es3)
PDB_CHAIN_MIN_LEN = 40
PDB_CHAIN_MAX_LEN = 80

# QC outlier PDBeFold: escludi catene con RMSD medio verso le altre > soglia (Å)
PDBEFOLD_RMSD_OUTLIER = 2.0

# Percorsi PDBeFold (download web manuale o --fetch-pdbefold)
PDEBFOLD_RAW_DIR = DATA_PROC / "pdbe_fold_raw"
PDEBFOLD_RAW_ALIGNMENT = PDEBFOLD_RAW_DIR / "alignment.fasta"
PDEBFOLD_RAW_SUMMARY = PDEBFOLD_RAW_DIR / "summary.txt"

# Leakage: escludere positivi con identità >= rispetto a qualunque sequenza training
BLAST_IDENTITY_THRESHOLD = 95.0
BLAST_MIN_ALIGN_LEN = 50

# Soglie E-value da confrontare nella griglia di valutazione
EVAL_THRESHOLDS = (1e-4, 1e-5, 1e-6)

# Negativi: numero target (bilanciamento pratico per tempi e disco)
NEGATIVE_SAMPLE_TARGET = 8000
SEARCH_PAGE_SIZE = 500

RANDOM_SEED = 42

# Identita' autrice (intestazione report LaTeX / PDF)
REPORT_AUTHOR_NAME = "Perla Lucaboni"
REPORT_AUTHOR_EMAIL = "perla.lucaboni@studio.unibo.it"

# Conteggio UniProt: tutte le entry reviewed non framment (contesto Swiss-Prot)
QUERY_SWISSPROT_REVIEWED_NONFRAG = "(reviewed:true) AND (fragment:false)"
