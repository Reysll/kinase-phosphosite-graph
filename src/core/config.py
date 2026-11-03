# src/core/config.py
from __future__ import annotations
import os

# Project root = two folders above /src/core (reorganized 2026-06-25; was one folder
# above /src before the src/core/ split — update this if config.py ever moves again).
PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

DATA_DIR = os.path.join(PROJECT_ROOT, "data")
RAW_DIR = os.path.join(DATA_DIR, "raw")
PROCESSED_DIR = os.path.join(DATA_DIR, "processed")


OUTPUT_DIR = os.path.join(PROJECT_ROOT, "outputs")

# Input files (keep all paths consistent)
KINASE_SUBSTRATE_FILE = os.path.join(RAW_DIR, "Kinase_Substrate_Dataset.tsv")
PTMSIGDB_FILE = os.path.join(RAW_DIR, "PTMsigDB.txt")
PPASE_FILE = os.path.join(RAW_DIR, "PPase_protSubtrates_201903.xls")

MSIGDB_FILE = os.path.join(RAW_DIR, "MsigDB.txt")
PPI_FILE = os.path.join(RAW_DIR, "high_confidence_score.csv")
# STRING id-to-symbol tables. The former gene_protein.csv was truncated at
# the Excel row limit and is archived under data/raw/archive/.
GENE_PROTEIN_MAP = os.path.join(RAW_DIR, "9606.protein.info.v12.5.txt.gz")
STRING_ALIASES_FILE = os.path.join(RAW_DIR, "9606.protein.aliases.v12.5.txt.gz")
PTMCODE_FILE = os.path.join(RAW_DIR, "PTMcode2_associations_between_proteins.txt.gz")

# Safeguards (for later steps if needed)
MAX_SITE_CLIQUE = 50
MAX_PROTEIN_CLIQUE = 100
