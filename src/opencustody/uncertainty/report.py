"""Uncertainty-budget reports: Markdown, JSON and a self-contained HTML page.

The HTML report embeds its charts as base64 PNG (Matplotlib, optional), loads
nothing from the network and escapes every user-supplied string, so it can
be emailed or archived as a single file.
"""

from __future__ import annotations

import base64
import html
import io
import json
import math
from datetime import datetime, timezone
from typing import Optional

from .. import __version__
from .core import GUMResult, MCResult, Model, Validation


def _fmt(x: float, sig: int = 6) -> str:
    if x is None:
        return ""
    if isinstance(x, float) and not math.isfinite(x):
        return "inf"
    if x == 0:
        return "0"
    return f"{x:.{sig}g}"


def _dof(v: float) -> str:
    return "inf" if not math.isfinite(v) else f"{v:.0f}"


# ---------------------------------------------------------------------------
# Markdown / JSON
# ---------------------------------------------------------------------------


def to_markdown(g: GUMResult, mc: Optional[MCResult] = None) -> str:
    lines = [
        f"### {g.model}",
        "",
        "| Input | Estimate | Unit | u(x) | Distribution | dof | c | u(y) | % |",
        "|---|---:|---|---:|---|---:|---:|---:|---:|",
    ]
    for r in sorted(g.rows, key=lambda r: r.percent, reverse=True):
        lines.append(
            f"| {r.name} | {_fmt(r.value)} | {r.unit} | {_fmt(r.u, 3)} | {r.distribution} | {_dof(r.dof)} "
            f"| {_fmt(r.sensitivity, 4)} | {_fmt(r.contribution, 3)} | {r.percent:.1f} |"
        )
    lines += [
        "",
        f"**{g.output_name} = {_fmt(g.y, 8)} {g.output_unit}**, u_c = {_fmt(g.uc, 3)}, "
        f"v_eff = {_dof(g.veff)}, k = {g.k:.2f}, U({g.coverage:.0%}) = {_fmt(g.U, 3)} "
        f"({g.relative_U_percent:.3f} %)",
    ]
    if mc is not None:
        lines.append(
            f"Monte Carlo (n = {mc.n:,}): mean = {_fmt(mc.mean, 8)}, u = {_fmt(mc.u, 3)}, "
            f"{mc.coverage:.0%} interval = [{_fmt(mc.low, 8)}, {_fmt(mc.high, 8)}]"
        )
    return "\n".join(lines)


def to_dict(g: GUMResult, mc: Optional[MCResult] = None, v: Optional[Validation] = None) -> dict:
    d = {
        "model": g.model,
        "output": {"name": g.output_name, "unit": g.output_unit, "value": g.y},
        "gum": {
            "uc": g.uc,
            "veff": g.veff if math.isfinite(g.veff) else None,
            "k": g.k,
            "U": g.U,
            "coverage": g.coverage,
            "relative_U_percent": g.relative_U_percent,
            "correlation_variance": g.correlation_variance,
        },
        "budget": [
            {**r.__dict__, "dof": r.dof if math.isfinite(r.dof) else None}
            for r in g.rows
        ],
        "opencustody_version": __version__,
    }
    if mc is not None:
        d["monte_carlo"] = {
            "n": mc.n,
            "mean": mc.mean,
            "u": mc.u,
            "low": mc.low,
            "high": mc.high,
            "shortest_low": mc.shortest_low,
            "shortest_high": mc.shortest_high,
        }
    if v is not None:
        d["validation"] = {"tolerance": v.tolerance, "d_low": v.d_low, "d_high": v.d_high, "passed": v.passed}
    return d


def to_json(g: GUMResult, mc: Optional[MCResult] = None, v: Optional[Validation] = None, **kw) -> str:
    return json.dumps(to_dict(g, mc, v), indent=2, **kw)


# ---------------------------------------------------------------------------
# Charts
# ---------------------------------------------------------------------------


def _charts(g: GUMResult, mc: Optional[MCResult]):
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from scipy import stats
    except Exception:  # pragma: no cover - optional dependency
        return None, None

    ink, muted, accent, accent2 = "#1f2937", "#6b7280", "#0f766e", "#b45309"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": muted, "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink})

    def png(fig) -> str:
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
        plt.close(fig)
        return base64.b64encode(buf.getvalue()).decode("ascii")

    rows = sorted(g.rows, key=lambda r: r.percent)
    fig, ax = plt.subplots(figsize=(7, 0.42 * len(rows) + 1.0))
    ax.barh([r.name for r in rows], [r.percent for r in rows], color=accent)
    for i, r in enumerate(rows):
        ax.text(r.percent + 0.8, i, f"{r.percent:.1f} %", va="center", color=ink, fontsize=9)
    ax.set_xlabel("Share of combined variance (%)")
    ax.set_xlim(0, max(100, max(r.percent for r in rows) + 12))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    budget_png = png(fig)

    mc_png = None
    if mc is not None:
        fig, ax = plt.subplots(figsize=(7, 3.4))
        ax.hist(mc.samples, bins=120, density=True, color=accent, alpha=0.55, label="Monte Carlo")
        xs = __import__("numpy").linspace(mc.samples.min(), mc.samples.max(), 400)
        dist = stats.norm(g.y, g.uc) if not math.isfinite(g.veff) or g.veff > 1e6 else stats.t(g.veff, g.y, g.uc)
        ax.plot(xs, dist.pdf(xs), color=accent2, lw=1.8, label="GUM")
        for x in mc.interval:
            ax.axvline(x, color=accent, ls="--", lw=1)
        for x in g.interval:
            ax.axvline(x, color=accent2, ls=":", lw=1.2)
        ax.set_xlabel(f"{g.output_name} ({g.output_unit})")
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.legend(frameon=False)
        mc_png = png(fig)
    return budget_png, mc_png


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------

_CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:#1f2937;max-width:960px;margin:2rem auto;padding:0 1rem;line-height:1.45}
h1{font-size:1.6rem;margin-bottom:.2rem}h2{font-size:1.15rem;margin-top:2rem;border-bottom:1px solid #e5e7eb;padding-bottom:.3rem}
.meta{color:#6b7280;font-size:.9rem}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:.8rem;margin:1.2rem 0}
.kpi{border:1px solid #e5e7eb;border-radius:8px;padding:.7rem .9rem}.kpi b{display:block;font-size:1.25rem;font-variant-numeric:tabular-nums}
.kpi span{color:#6b7280;font-size:.85rem}
table{border-collapse:collapse;width:100%;font-size:.88rem;font-variant-numeric:tabular-nums}
th,td{padding:.35rem .5rem;border-bottom:1px solid #e5e7eb;text-align:right}th{background:#f9fafb}
td:first-child,th:first-child,td.l,th.l{text-align:left}
.ok{color:#047857;font-weight:600}.warn{color:#b45309;font-weight:600}
img{max-width:min(100%,720px);display:block;margin:1rem auto}.note{background:#f9fafb;border-left:3px solid #0f766e;padding:.6rem .9rem;font-size:.88rem}
footer{margin-top:2.5rem;color:#6b7280;font-size:.8rem}
"""


def to_html(
    model: Model,
    g: GUMResult,
    mc: Optional[MCResult] = None,
    *,
    title: Optional[str] = None,
    notes: str = "",
    validation: Optional[Validation] = None,
) -> str:
    """Self-contained HTML report (no external resources)."""
    e = html.escape
    title = title or g.model
    if mc is not None and validation is None:
        validation = Model.validate(g, mc)
    budget_png, mc_png = _charts(g, mc)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    rows_html = "".join(
        f"<tr><td>{e(r.name)}</td><td class='l'>{e(r.description)}</td><td>{e(_fmt(r.value))}</td><td class='l'>{e(r.unit)}</td>"
        f"<td>{e(_fmt(r.u, 3))}</td><td class='l'>{e(r.distribution)} ({e(r.kind)})</td><td>{_dof(r.dof)}</td>"
        f"<td>{e(_fmt(r.sensitivity, 4))}</td><td>{e(_fmt(r.contribution, 3))}</td><td>{r.percent:.1f}</td></tr>"
        for r in sorted(g.rows, key=lambda r: r.percent, reverse=True)
    )
    unit = e(g.output_unit)
    kpis = (
        f"<div class='kpi'><span>{e(g.output_name)}</span><b>{e(_fmt(g.y, 8))} {unit}</b></div>"
        f"<div class='kpi'><span>Standard uncertainty u<sub>c</sub></span><b>{e(_fmt(g.uc, 3))} {unit}</b></div>"
        f"<div class='kpi'><span>Expanded U ({g.coverage:.0%}, k = {g.k:.2f})</span><b>{e(_fmt(g.U, 3))} {unit}</b></div>"
        f"<div class='kpi'><span>Relative U</span><b>{g.relative_U_percent:.3f} %</b></div>"
    )
    corr = ""
    if model.correlations:
        corr = "<p>Correlations: " + ", ".join(f"r({e(a)}, {e(b)}) = {r:+.2f}" for (a, b), r in model.correlations.items()) + "</p>"

    mc_html = ""
    if mc is not None:
        status = "ok" if validation.passed else "warn"
        verdict = "GUM result validated by Monte Carlo" if validation.passed else "GUM and Monte Carlo differ: report the Monte Carlo interval"
        mc_html = (
            "<h2>Monte Carlo (JCGM 101)</h2>"
            f"<table><tr><th class='l'>Quantity</th><th>GUM</th><th>Monte Carlo</th></tr>"
            f"<tr><td>Estimate</td><td>{e(_fmt(g.y, 8))}</td><td>{e(_fmt(mc.mean, 8))}</td></tr>"
            f"<tr><td>Standard uncertainty</td><td>{e(_fmt(g.uc, 4))}</td><td>{e(_fmt(mc.u, 4))}</td></tr>"
            f"<tr><td>{mc.coverage:.0%} interval low</td><td>{e(_fmt(g.interval[0], 8))}</td><td>{e(_fmt(mc.low, 8))}</td></tr>"
            f"<tr><td>{mc.coverage:.0%} interval high</td><td>{e(_fmt(g.interval[1], 8))}</td><td>{e(_fmt(mc.high, 8))}</td></tr></table>"
            f"<p class='{status}'>{verdict} (tolerance {e(_fmt(validation.tolerance, 2))}, "
            f"d<sub>low</sub> = {e(_fmt(validation.d_low, 2))}, d<sub>high</sub> = {e(_fmt(validation.d_high, 2))}; n = {mc.n:,}).</p>"
        )
        if mc_png:
            mc_html += f"<img alt='Monte Carlo distribution of the output' src='data:image/png;base64,{mc_png}'>"

    chart = f"<img alt='Contribution of each input to the combined variance' src='data:image/png;base64,{budget_png}'>" if budget_png else ""
    notes_html = f"<div class='note'>{e(notes)}</div>" if notes else ""
    desc = f"<p>{e(model.description)}</p>" if model.description else ""

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'">
<title>{e(title)}</title><style>{_CSS}</style></head><body>
<h1>{e(title)}</h1>
<div class="meta">Uncertainty budget generated {now} with opencustody {e(__version__)} - JCGM 100 (GUM) and JCGM 101</div>
{desc}{notes_html}
<div class="kpis">{kpis}</div>
<h2>Uncertainty budget</h2>
<table><tr><th>Input</th><th class='l'>Description</th><th>Estimate</th><th class='l'>Unit</th><th>u(x)</th><th class='l'>Distribution (type)</th><th>dof</th><th>Sensitivity c</th><th>|c|u(x)</th><th>% of variance</th></tr>
{rows_html}</table>
<p>Effective degrees of freedom v<sub>eff</sub> = {_dof(g.veff)} (Welch-Satterthwaite).</p>{corr}
{chart}
{mc_html}
<footer>Generated by opencustody. Results depend entirely on the inputs supplied; review them before use in custody transfer.
This report contains no data beyond what was entered and loads no external resources.</footer>
</body></html>"""
