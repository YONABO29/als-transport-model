"""Study-specific secondary analyses. No pooled endpoints or patient-level records."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REFERENCE = ROOT / "evidence" / "strength"
CATALOG = json.loads(
    Path(__file__).with_name("sources.json").read_text(encoding="utf8")
)
