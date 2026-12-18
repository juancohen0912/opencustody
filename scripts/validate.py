"""Compare opencustody with the cases in validation/reference_cases.csv.

Prints a Markdown table and exits with status 1 if any case differs.
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from opencustody.liquids import compute_ctpl  # noqa: E402

CSV = Path(__file__).resolve().parents[1] / "validation" / "reference_cases.csv"


def main() -> int:
    with CSV.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("case_id")]
    if not rows:
        print("No reference cases loaded. See validation/README.md.")
        return 0
    print("| case | source | field | expected | opencustody | match |")
    print("|---|---|---|---:|---:|:---:|")
    failures = 0
    for r in rows:
        alpha = float(r["alpha60"]) if r.get("alpha60") else None
        res = compute_ctpl(float(r["density60_kgm3"]), float(r["temperature_f"]), float(r["pressure_psig"] or 0), r["commodity"], alpha60=alpha)
        for field in ("ctl", "cpl", "ctpl"):
            exp = r.get(f"expected_{field}")
            if not exp:
                continue
            got = getattr(res, field)
            ok = abs(got - float(exp)) < 1e-9
            failures += not ok
            print(f"| {r['case_id']} | {r.get('source', '')} | {field.upper()} | {float(exp)} | {got} | {'✅' if ok else '❌'} |")
    print(f"\n{len(rows)} cases, {failures} mismatches")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
