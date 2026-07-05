Profile HMM for the Kunitz-type protease inhibitor domain (Pfam PF00014)
========================================================================

Author: Perla Lucaboni
Course: Laboratory of Bioinformatics I — Module 2 (University of Bologna)
Contact: perla.lucaboni@studio.unibo.it

Report: report/REPORT_KUNITZ_HMM.pdf (main deliverable) and
report/REPORT_KUNITZ_HMM.tex (LaTeX source; compile with Tectonic)

Selected operating point:
results/chosen_threshold.txt
(E ≤ 1e−5, MCC = 0.9892, TP = 331, TN = 8000, FP = 0, FN = 7)

Build the PDF from LaTeX (requires Tectonic in your PATH):
  cd report && tectonic REPORT_KUNITZ_HMM.tex

Quick start
-----------
  bash scripts/00_setup_venv.sh
  bash scripts/run_all.sh

Required software:
- HMMER 3.4
- MMseqs2
- BLAST+ 2.17

Structural alignment: PDBeFold/SSM web server
https://www.ebi.ac.uk/Tools/structure/ssm/cgi-bin/ssmsvr?PAGE=ssmForm

Input files for PDBeFold can be generated with:
  scripts/03_align_pdbefold.py --export-only

Optional (structural QC, Section 2.4):
Foldseek (brew install foldseek)

Re-run the evaluation only (FASTA files and HMM already available in the repository):
  source .venv/bin/activate
  python scripts/07_hmmsearch_and_metrics.py
  python scripts/08_list_fn_fp.py
  python scripts/09_pfam_benchmark.py
  python scripts/12_plot_figures.py

Training PDB metadata (Table 1 of the report):
results/training_pdb_table.csv

File-level comments for the GitHub supplementary material are provided in Section 6 of the report.
