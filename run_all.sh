#!/usr/bin/env bash
# Full pipeline.
#   conda env create -f environment.yml && conda activate incp1-corridors && bash run_all.sh
# Runtime: ~40 min on 2 cores (gene calling and the backbone tree dominate).
set -euo pipefail
export NCBI_EMAIL="${NCBI_EMAIL:-anonymous@example.org}"

python scripts/00_download.py                 # PLSDB tables + NCBI sequences and metadata
md5sum -c data/raw_checksums.md5 || echo "WARNING: raw data differ from the analysed snapshot"
python scripts/01_select_incp.py              # element class -> data/incp1_meta_raw.tsv
python scripts/03_genes_backbone.py           # Prodigal + MMseqs2 -> orthogroups, R751 share
python scripts/02_ecology.py                  # compartments (needs the R751 share from step 03)
python scripts/04_backbone_tree.py            # core backbone alignment + ML tree
python scripts/05_corridors.py                # corridor, bridge, host-jump, timing, AMR tests
python scripts/06_figures.py                  # Fig1-Fig3
echo "Done: results/figures, results/tables, results/stats.txt"
