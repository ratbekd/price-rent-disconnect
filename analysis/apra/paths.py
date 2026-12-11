"""Repository paths shared by the APRA and instrument-search scripts.

The repository root is two levels above this file. Set the environment
variable REPO to read the R pipeline's outputs from another copy. The scripts
write to results/apra/ (lpiv, common, event) and results/instrument_search/
(the others), the copies the paper uses; set OUT to write somewhere else.
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get('REPO', Path(__file__).resolve().parents[2]))
_base = Path(os.environ['OUT']) if 'OUT' in os.environ else ROOT / 'results'
OUT = _base / 'apra'
OUT_SEARCH = _base / 'instrument_search'
OUT.mkdir(parents=True, exist_ok=True)
OUT_SEARCH.mkdir(parents=True, exist_ok=True)
