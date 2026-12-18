"""Regenerate the README figure and the example HTML report."""

import base64
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from opencustody.cli import build_model  # noqa: E402
from opencustody.uncertainty import Model, to_html  # noqa: E402
from opencustody.uncertainty.report import _charts  # noqa: E402

cfg = json.loads((ROOT / "examples" / "uncertainty_meter.json").read_text())
model = build_model(cfg)
g = model.gum()
mc = model.monte_carlo(seed=1)
(ROOT / "docs" / "img").mkdir(parents=True, exist_ok=True)
(ROOT / "docs" / "examples").mkdir(parents=True, exist_ok=True)
budget_png, _ = _charts(g, None)
(ROOT / "docs" / "img" / "meter_budget.png").write_bytes(base64.b64decode(budget_png))
(ROOT / "docs" / "examples" / "meter_budget_report.html").write_text(
    to_html(model, g, mc, title=cfg["title"], notes=cfg["notes"], validation=Model.validate(g, mc)), encoding="utf-8"
)
print("assets written")
