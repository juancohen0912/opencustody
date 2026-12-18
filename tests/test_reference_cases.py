"""Checks against published example cases supplied by the user.

The standards' worked examples are copyrighted and are NOT distributed with
opencustody. If you hold a licensed copy, add its example cases to
``validation/reference_cases.csv`` (one row per case) and this test will
compare every factor exactly, after rounding with the CTPL_2004 profile.
"""

import csv
from pathlib import Path

import pytest

from opencustody.liquids import compute_ctpl

CSV = Path(__file__).resolve().parents[1] / "validation" / "reference_cases.csv"


def _cases():
    with CSV.open(newline="", encoding="utf-8") as fh:
        return [row for row in csv.DictReader(fh) if row.get("case_id")]


CASES = _cases()


@pytest.mark.skipif(not CASES, reason="no reference cases loaded (see validation/README.md)")
@pytest.mark.parametrize("row", CASES, ids=[c["case_id"] for c in CASES] or None)
def test_reference_case(row):
    alpha = float(row["alpha60"]) if row.get("alpha60") else None
    r = compute_ctpl(float(row["density60_kgm3"]), float(row["temperature_f"]), float(row["pressure_psig"] or 0),
                     row["commodity"], alpha60=alpha)
    for field in ("ctl", "cpl", "ctpl"):
        expected = row.get(f"expected_{field}")
        if expected:
            assert getattr(r, field) == pytest.approx(float(expected), abs=1e-9), field
