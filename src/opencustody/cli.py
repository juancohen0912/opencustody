"""Command-line interface: ``opencustody <command> ...``.

Commands
--------
ctpl         Correction factors for one condition.
ticket       Net standard volume of a metered batch.
prove        Meter factor from a JSON proving file.
uncertainty  Uncertainty budget from a JSON configuration (optional HTML report).

Configuration files are parsed as plain JSON only; nothing in them is
executed.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__
from .liquids import compute_ctpl, compute_ctpl_15c, dynamic_ticket
from .proving import Prover, ProvingRun, prove_meter
from .rounding import CTPL_2004, NO_ROUNDING, PROVING_PROVISIONAL
from .uncertainty import (
    Input,
    Model,
    coriolis_mass_input,
    coriolis_nsv,
    meter_nsv,
    proving_meter_factor_from_runs,
    tank_nsv,
    to_html,
    to_json,
    to_markdown,
)
from .units import api_to_density

MAX_CONFIG_BYTES = 5_000_000


def _load_json(path: str) -> Dict[str, Any]:
    p = Path(path)
    if p.stat().st_size > MAX_CONFIG_BYTES:
        raise SystemExit(f"{path}: file larger than {MAX_CONFIG_BYTES} bytes")
    with p.open(encoding="utf-8") as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise SystemExit(f"{path}: top-level JSON value must be an object")
    return data


def input_from_spec(name: str, spec: Dict[str, Any]) -> Input:
    """Build an :class:`Input` from a JSON spec.

    Accepted forms (plus optional ``unit`` and ``description``)::

        {"value": v, "u": u, "distribution": "normal"}
        {"value": v, "U": U, "k": 2}
        {"value": v, "half_width": a, "distribution": "rectangular"|"triangular"|"u_shaped"}
        {"value": v, "rel_u": 0.0005}
        {"readings": [..]}
    """
    meta = {k: spec[k] for k in ("unit", "description") if k in spec}
    if "readings" in spec:
        return Input.from_readings(name, spec["readings"], **meta)
    v = float(spec["value"])
    if "U" in spec:
        return Input.from_expanded(name, v, float(spec["U"]), float(spec.get("k", 2.0)), **meta)
    if "half_width" in spec:
        dist = spec.get("distribution", "rectangular")
        ctor = {"rectangular": Input.rectangular, "triangular": Input.triangular, "u_shaped": Input.u_shaped}.get(dist)
        if ctor is None:
            raise SystemExit(f"{name}: half_width needs a rectangular, triangular or u_shaped distribution")
        return ctor(name, v, float(spec["half_width"]), **meta)
    if "rel_u" in spec:
        return Input.from_relative(name, v, float(spec["rel_u"]), **meta)
    return Input(name, v, float(spec["u"]), distribution=spec.get("distribution", "normal"), dof=float(spec.get("dof", float("inf"))), **meta)


def _prover_from(cfg: Dict[str, Any]) -> Prover:
    allowed = set(Prover.__dataclass_fields__)
    unknown = set(cfg) - allowed
    if unknown:
        raise SystemExit(f"unknown prover fields: {sorted(unknown)}")
    return Prover(**cfg)


def _runs_from(items: List[Dict[str, Any]]) -> List[ProvingRun]:
    allowed = set(ProvingRun.__dataclass_fields__)
    out = []
    for i, r in enumerate(items):
        unknown = set(r) - allowed
        if unknown:
            raise SystemExit(f"run {i}: unknown fields {sorted(unknown)}")
        out.append(ProvingRun(**r))
    return out


def build_model(cfg: Dict[str, Any]) -> Model:
    template = cfg.get("template")
    opts = cfg.get("options", {})
    inputs = {n: input_from_spec(n, s) for n, s in cfg.get("inputs", {}).items()}
    if template == "meter_nsv":
        return meter_nsv(**inputs, **opts)
    if template == "coriolis_nsv":
        if "coriolis" in cfg:
            inputs["M"] = coriolis_mass_input(**cfg["coriolis"])
        return coriolis_nsv(**inputs, **opts)
    if template == "tank_nsv":
        st = cfg["strapping"]
        return tank_nsv(**inputs, strapping_levels=st["levels"], strapping_volumes=st["volumes"], **opts)
    if template == "proving_from_runs":
        return proving_meter_factor_from_runs(_prover_from(cfg["prover"]), _runs_from(cfg["runs"]), **opts)
    raise SystemExit("template must be one of: meter_nsv, coriolis_nsv, tank_nsv, proving_from_runs")


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------


def cmd_ctpl(a) -> int:
    rnd = NO_ROUNDING if a.no_rounding else CTPL_2004
    if a.temp_c is not None:
        if a.density15 is None:
            raise SystemExit("--temp-c requires --density15 (15 degC base)")
        r = compute_ctpl_15c(a.density15, a.temp_c, a.kpa or 0.0, a.commodity, alpha60=a.alpha60, rounding=rnd)
    else:
        if a.temp_f is None:
            raise SystemExit("give --temp-f (60 degF base) or --temp-c with --density15")
        rho = a.density if a.density is not None else (api_to_density(a.api) if a.api is not None else None)
        if rho is None:
            raise SystemExit("give --density (kg/m3 @60F) or --api")
        r = compute_ctpl(rho, a.temp_f, a.psig or 0.0, a.commodity, alpha60=a.alpha60, rounding=rnd)
    if a.json:
        print(json.dumps(r.as_dict(), indent=2))
    else:
        print(f"commodity  {r.commodity.value}\ndensity60  {r.density60_kgm3:.4f} kg/m3\nalpha60    {r.alpha60:.7e} 1/degF")
        print(f"Fp         {r.fp}\nCTL        {r.ctl}\nCPL        {r.cpl}\nCTPL       {r.ctpl}\nprofile    {r.profile}")
    return 0


def cmd_ticket(a) -> int:
    rho = a.density if a.density is not None else api_to_density(a.api)
    r = dynamic_ticket(
        meter_factor=a.mf,
        density60_kgm3=rho,
        temperature_f=a.temp_f,
        pressure_psig=a.psig,
        sw_percent=a.sw,
        indicated_volume=a.iv,
        commodity=a.commodity,
        rounding=NO_ROUNDING if a.no_rounding else PROVING_PROVISIONAL,
    )
    if a.json:
        print(json.dumps(r.as_dict(), indent=2))
    else:
        for k, v in r.as_dict().items():
            print(f"{k:<24}{v}")
    return 0


def cmd_prove(a) -> int:
    cfg = _load_json(a.config)
    res = prove_meter(
        _prover_from(cfg["prover"]),
        _runs_from(cfg["runs"]),
        rounding=NO_ROUNDING if a.no_rounding else PROVING_PROVISIONAL,
        **cfg.get("options", {}),
    )
    if a.json:
        print(json.dumps(res.as_dict(), indent=2))
        return 0
    print(f"{'run':>3} {'pulses':>12} {'CCFp':>8} {'GSVp':>11} {'CCFm':>8} {'ISVm':>11} {'MF':>8}")
    for i, d in enumerate(res.runs, 1):
        print(f"{i:>3} {d.pulses:>12.3f} {d.ccf_p:>8.4f} {d.gsv_p:>11.5f} {d.ccf_m:>8.4f} {d.isv_m:>11.5f} {d.intermediate_mf:>8.4f}")
    ok = {None: "no limit for this run count", True: "PASS", False: "FAIL"}[res.repeatability_ok]
    print(f"\nmethod           {res.method}\nmeter factor     {res.meter_factor}")
    print(f"repeatability    {res.repeatability_pct:.4f} % (limit {res.repeatability_limit_pct}) {ok}")
    print(f"composite KF     {res.composite_k_factor:.4f}")
    return 0 if res.repeatability_ok is not False else 2


def cmd_uncertainty(a) -> int:
    cfg = _load_json(a.config)
    model = build_model(cfg)
    g = model.gum(coverage=a.coverage)
    mc = None if a.no_mc else model.monte_carlo(a.mc, coverage=a.coverage, seed=a.seed)
    v = Model.validate(g, mc) if mc else None
    if a.json:
        print(to_json(g, mc, v))
    else:
        print(to_markdown(g, mc))
        if v:
            print(f"\nGUM vs Monte Carlo: {'validated' if v.passed else 'NOT validated - use the Monte Carlo interval'}")
    if a.html:
        Path(a.html).write_text(to_html(model, g, mc, title=cfg.get("title"), notes=cfg.get("notes", ""), validation=v), encoding="utf-8")
        print(f"\nHTML report written to {a.html}", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="opencustody", description="Open-source custody-transfer calculations for liquid hydrocarbons.")
    p.add_argument("--version", action="version", version=f"opencustody {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("ctpl", help="CTL/CPL correction factors")
    c.add_argument("--density", type=float, help="density at 60 degF, kg/m3")
    c.add_argument("--api", type=float, help="API gravity at 60 degF")
    c.add_argument("--density15", type=float, help="density at 15 degC, kg/m3 (metric base)")
    c.add_argument("--temp-f", type=float)
    c.add_argument("--temp-c", type=float)
    c.add_argument("--psig", type=float)
    c.add_argument("--kpa", type=float, help="gauge pressure, kPa (metric)")
    c.add_argument("--commodity", default="crude")
    c.add_argument("--alpha60", type=float)
    c.add_argument("--no-rounding", action="store_true")
    c.add_argument("--json", action="store_true")
    c.set_defaults(func=cmd_ctpl)

    t = sub.add_parser("ticket", help="net standard volume of a metered batch")
    t.add_argument("--iv", type=float, required=True, help="indicated volume")
    t.add_argument("--mf", type=float, required=True, help="meter factor")
    g = t.add_mutually_exclusive_group(required=True)
    g.add_argument("--density", type=float)
    g.add_argument("--api", type=float)
    t.add_argument("--temp-f", type=float, required=True)
    t.add_argument("--psig", type=float, default=0.0)
    t.add_argument("--sw", type=float, default=0.0, help="S&W, %%")
    t.add_argument("--commodity", default="crude")
    t.add_argument("--no-rounding", action="store_true")
    t.add_argument("--json", action="store_true")
    t.set_defaults(func=cmd_ticket)

    pr = sub.add_parser("prove", help="meter factor from a JSON proving file")
    pr.add_argument("config")
    pr.add_argument("--no-rounding", action="store_true")
    pr.add_argument("--json", action="store_true")
    pr.set_defaults(func=cmd_prove)

    u = sub.add_parser("uncertainty", help="uncertainty budget from a JSON configuration")
    u.add_argument("config")
    u.add_argument("--mc", type=int, default=None, help="fixed number of Monte Carlo trials (default: adaptive, GUM-S1 7.9)")
    u.add_argument("--no-mc", action="store_true", help="skip Monte Carlo")
    u.add_argument("--seed", type=int)
    u.add_argument("--coverage", type=float, default=0.95)
    u.add_argument("--html", help="write a self-contained HTML report")
    u.add_argument("--json", action="store_true")
    u.set_defaults(func=cmd_uncertainty)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, KeyError, TypeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
