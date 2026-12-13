import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "bin"
if str(BIN) not in sys.path:
    sys.path.insert(0, str(BIN))

os.environ.setdefault("COVFHIR_FIXED_TIMESTAMP", "2026-01-15T12:00:00+00:00")
