"""Ready-made uncertainty models for fiscal (custody-transfer) systems.

Every template returns a :class:`~opencustody.uncertainty.core.Model`. The
liquid corrections inside the models call the *same* CTL/CPL kernel used for
tickets (:func:`opencustody.liquids.ctpl.ctpl_raw`), unrounded and
vectorised, so sensitivity coefficients come from the real equations rather
than from rule-of-thumb coefficients.

Templates
---------
* :func:`meter_nsv` - turbine/ultrasonic/PD meter with a meter factor
  (net standard volume of a batch).
* :func:`proving_meter_factor` - meter factor from a displacement prover.
* :func:`proving_meter_factor_from_runs` - same, built from proving runs.
* :func:`coriolis_nsv` - Coriolis mass meter converted to net standard volume.
* :func:`tank_nsv` - static measurement in an atmospheric vertical tank.

Commodity groups are fixed from the nominal base density so that Monte Carlo
samples never jump between refined-product groups.

Input names are fixed by each template (shown in each docstring); pass
:class:`Input` objects with those names. Missing names raise a clear error.
"""

from __future__ import annotations

import math
from typing import Dict, Iterable, Optional, Sequence, Tuple

import numpy as np

from ..liquids.ctpl import ctpl_raw, resolve_commodity
from ..proving.prover import MATERIALS, Prover, ProvingRun
from ..units import BBL_TO_M3
from .core import Input, Model


def _need(inputs: Iterable[Input], names: Sequence[str]) -> Dict[str, Input]:
    by = {i.name: i for i in inputs}
    missing = [n for n in names if n not in by]
    extra = [n for n in by if n not in names]
    if missing:
        raise ValueError(f"missing inputs: {missing} (template needs {list(names)})")
    if extra:
        raise ValueError(f"unexpected inputs: {extra} (template needs {list(names)})")
    return by


def _k(commodity, rho60, alpha60=None) -> Tuple[float, float, float]:
    return resolve_commodity(commodity, rho60, alpha60)[1]


# ---------------------------------------------------------------------------
# 1. Meter with meter factor -> NSV
# ---------------------------------------------------------------------------

METER_NSV_INPUTS = ("IV", "MF", "rho60", "T", "P", "SW")


def meter_nsv(
    IV: Input,
    MF: Input,
    rho60: Input,
    T: Input,
    P: Input,
    SW: Input,
    *,
    commodity="crude",
    alpha60: Optional[float] = None,
    correlations=None,
) -> Model:
    """NSV = IV * MF * CTL(rho60, T) * CPL(rho60, T, P) * (1 - SW/100).

    Inputs: ``IV`` indicated volume, ``MF`` meter factor, ``rho60`` density at
    60 degF (kg/m3), ``T`` meter temperature (degF), ``P`` meter pressure
    (psig), ``SW`` sediment & water (%).
    """
    _need([IV, MF, rho60, T, P, SW], METER_NSV_INPUTS)
    k0, k1, k2 = _k(commodity, rho60.value, alpha60)

    def f(IV, MF, rho60, T, P, SW):
        ctl, cpl, *_ = ctpl_raw(rho60, T, P, k0, k1, k2)
        return IV * MF * ctl * cpl * (1.0 - SW / 100.0)

    return Model(
        "Meter with meter factor - net standard volume",
        f,
        [IV, MF, rho60, T, P, SW],
        output_name="NSV",
        output_unit=IV.unit,
        correlations=correlations,
        description="Dynamic measurement: NSV = IV x MF x CTL x CPL x CSW",
    )


# ---------------------------------------------------------------------------
# 2. Meter factor from a displacement prover
# ---------------------------------------------------------------------------

PROVING_INPUTS = ("BPV", "N", "dN", "Tp", "Pp", "Tm", "Pm", "rho60", "Gc")


def proving_meter_factor(
    prover: Prover,
    *,
    BPV: Input,
    N: Input,
    dN: Input,
    Tp: Input,
    Pp: Input,
    Tm: Input,
    Pm: Input,
    rho60: Input,
    Gc: Input,
    nominal_k_factor: float,
    commodity="crude",
    alpha60: Optional[float] = None,
    correlations=None,
) -> Model:
    """MF = BPV*CTSp*CPSp*CTLp*CPLp / ((N + dN)/KF * CTLm*CPLm).

    Inputs: ``BPV`` base prover volume (certificate), ``N`` mean pulses per
    run (Type A, from the runs), ``dN`` pulse resolution (usually 0 +/- 0.5
    pulse, or the interpolation limit), ``Tp``/``Pp`` prover temperature and
    pressure, ``Tm``/``Pm`` meter temperature and pressure, ``rho60`` base
    density, ``Gc`` cubical expansion coefficient of the prover steel.

    For small-volume provers ``Gc`` stands for the area coefficient and the
    detector-rod term is taken at prover temperature.

    Tip: if prover and meter temperatures are measured with transmitters
    calibrated against the same reference, pass a positive correlation
    ``{("Tp", "Tm"): r}``; it reduces the temperature contribution.
    """
    _need([BPV, N, dN, Tp, Pp, Tm, Pm, rho60, Gc], PROVING_INPUTS)
    k0, k1, k2 = _k(commodity, rho60.value, alpha60)
    kf = float(nominal_k_factor)
    tb = prover.base_temperature_f
    gl_rod = prover.gl_rod_eff
    idia, wt, e = prover.inside_diameter, prover.wall_thickness, prover.e_eff
    svp = prover.kind == "svp"

    def f(BPV, N, dN, Tp, Pp, Tm, Pm, rho60, Gc):
        if svp:
            cts = (1.0 + (Tp - tb) * Gc) * (1.0 + (Tp - tb) * gl_rod)
        else:
            cts = 1.0 + (Tp - tb) * Gc
        cps = 1.0 + Pp * idia / (e * wt)
        ctlp, cplp, *_ = ctpl_raw(rho60, Tp, Pp, k0, k1, k2)
        ctlm, cplm, *_ = ctpl_raw(rho60, Tm, Pm, k0, k1, k2)
        gsvp = BPV * cts * cps * ctlp * cplp
        isvm = (N + dN) / kf * ctlm * cplm
        return gsvp / isvm

    return Model(
        "Meter factor from displacement prover",
        f,
        [BPV, N, dN, Tp, Pp, Tm, Pm, rho60, Gc],
        output_name="MF",
        output_unit="-",
        correlations=correlations,
        description="Proving: MF = GSVp / ISVm",
    )


def proving_meter_factor_from_runs(
    prover: Prover,
    runs: Sequence[ProvingRun],
    *,
    nominal_k_factor: float,
    bpv_expanded: float,
    bpv_k: float = 2.0,
    density60_kgm3: float,
    u_density: float,
    u_prover_temperature_f: float,
    u_meter_temperature_f: float,
    u_prover_pressure_psig: float,
    u_meter_pressure_psig: float,
    pulse_half_width: float = 0.5,
    gc_relative_half_width: float = 0.05,
    commodity="crude",
    alpha60: Optional[float] = None,
    temperature_correlation: float = 0.0,
) -> Model:
    """Build :func:`proving_meter_factor` straight from proving runs.

    Pulses become a Type A input (mean, s/sqrt(n), n-1 dof). Temperatures and
    pressures use the run averages with the stated standard uncertainties.
    ``gc_relative_half_width`` is the relative half-width (rectangular) of
    the steel expansion coefficient.
    """
    if len(runs) < 2:
        raise ValueError("need at least two runs")
    mean = lambda xs: float(np.mean(list(xs)))  # noqa: E731
    gc = prover.gc_eff if prover.kind == "pipe" else prover.ga_eff
    corr = {("Tp", "Tm"): temperature_correlation} if temperature_correlation else None
    return proving_meter_factor(
        prover,
        BPV=Input.from_expanded("BPV", prover.base_volume, bpv_expanded, bpv_k, unit="bbl", description="Base prover volume (certificate)"),
        N=Input.from_readings("N", [r.pulses for r in runs], unit="pulses", description="Mean meter pulses per run (repeatability)"),
        dN=Input.rectangular("dN", 0.0, pulse_half_width, unit="pulses", description="Pulse resolution / interpolation"),
        Tp=Input.normal("Tp", mean(r.prover_temperature_f for r in runs), u_prover_temperature_f, unit="degF", description="Prover temperature"),
        Pp=Input.normal("Pp", mean(r.prover_pressure_psig for r in runs), u_prover_pressure_psig, unit="psig", description="Prover pressure"),
        Tm=Input.normal("Tm", mean(r.meter_temperature_f for r in runs), u_meter_temperature_f, unit="degF", description="Meter temperature"),
        Pm=Input.normal("Pm", mean(r.meter_pressure_psig for r in runs), u_meter_pressure_psig, unit="psig", description="Meter pressure"),
        rho60=Input.normal("rho60", density60_kgm3, u_density, unit="kg/m3", description="Density at 60 degF"),
        Gc=Input.rectangular("Gc", gc, gc * gc_relative_half_width, unit="1/degF", description="Prover steel expansion coefficient"),
        nominal_k_factor=nominal_k_factor,
        commodity=commodity,
        alpha60=alpha60,
        correlations=corr,
    )


# ---------------------------------------------------------------------------
# 3. Coriolis mass meter -> NSV
# ---------------------------------------------------------------------------

CORIOLIS_INPUTS = ("M", "rho60", "SW")


def coriolis_mass_input(mass_kg: float, accuracy_pct: float, zero_stability_kgh: float = 0.0, flow_rate_kgh: Optional[float] = None) -> Input:
    """Mass input from a Coriolis specification.

    ``accuracy_pct`` (of reading) and the zero-stability term
    (``zero_stability_kgh / flow_rate_kgh``) are treated as rectangular
    half-widths and combined in quadrature.
    """
    rel_acc = accuracy_pct / 100.0
    rel_zero = 0.0
    if zero_stability_kgh:
        if not flow_rate_kgh:
            raise ValueError("flow_rate_kgh is required with zero_stability_kgh")
        rel_zero = zero_stability_kgh / flow_rate_kgh
    rel_half = math.hypot(rel_acc, rel_zero)
    return Input.rectangular("M", mass_kg, mass_kg * rel_half, unit="kg", description="Coriolis mass (spec + zero stability)")


def coriolis_nsv(M: Input, rho60: Input, SW: Input, *, output_unit: str = "bbl", correlations=None) -> Model:
    """NSV = M / rho60 * (1 - SW/100), in bbl (default) or m3 at 60 degF.

    Inputs: ``M`` mass (kg), ``rho60`` density at 60 degF (kg/m3), ``SW`` (%).
    """
    _need([M, rho60, SW], CORIOLIS_INPUTS)
    if output_unit not in ("bbl", "m3"):
        raise ValueError("output_unit must be 'bbl' or 'm3'")
    scale = 1.0 / BBL_TO_M3 if output_unit == "bbl" else 1.0

    def f(M, rho60, SW):
        return M / rho60 * (1.0 - SW / 100.0) * scale

    return Model(
        "Coriolis mass meter - net standard volume",
        f,
        [M, rho60, SW],
        output_name="NSV",
        output_unit=output_unit,
        correlations=correlations,
        description="NSV = M / rho60 x CSW",
    )


# ---------------------------------------------------------------------------
# 4. Atmospheric tank -> NSV
# ---------------------------------------------------------------------------

TANK_INPUTS = ("L", "Kcal", "TL", "TA", "rho60", "FW", "SW")


def tank_nsv(
    *,
    L: Input,
    Kcal: Input,
    TL: Input,
    TA: Input,
    rho60: Input,
    FW: Input,
    SW: Input,
    strapping_levels: Sequence[float],
    strapping_volumes: Sequence[float],
    shell_material: str = "carbon_steel",
    shell_base_temperature_f: float = 60.0,
    insulated: bool = False,
    volume_unit: str = "m3",
    commodity="crude",
    alpha60: Optional[float] = None,
    correlations=None,
) -> Model:
    """Static measurement in a vertical atmospheric tank.

    ::

        TOV  = table(L) * Kcal
        Ts   = TL (insulated) or (7*TL + TA)/8 (non-insulated)
        CTSh = 1 + 2*a*(Ts - Tb) + (a*(Ts - Tb))**2
        GSV  = (TOV*CTSh - FW) * CTL(rho60, TL)
        NSV  = GSV * (1 - SW/100)

    Inputs: ``L`` innage level (strapping-table units), ``Kcal`` multiplicative
    strapping-table factor (1 +/- its relative uncertainty), ``TL`` liquid
    temperature, ``TA`` ambient temperature (degF), ``rho60`` (kg/m3), ``FW``
    free water volume (table units), ``SW`` (%). Roof corrections are not
    included.
    """
    _need([L, Kcal, TL, TA, rho60, FW, SW], TANK_INPUTS)
    lv = np.asarray(strapping_levels, dtype=float)
    vv = np.asarray(strapping_volumes, dtype=float)
    if lv.ndim != 1 or lv.shape != vv.shape or lv.size < 2 or np.any(np.diff(lv) <= 0):
        raise ValueError("strapping table must be two equal-length 1-D arrays with increasing levels")
    if not (lv[0] <= L.value <= lv[-1]):
        raise ValueError("level outside the strapping table")
    a = MATERIALS[shell_material]["gl"]
    tb = shell_base_temperature_f
    k0, k1, k2 = _k(commodity, rho60.value, alpha60)

    def f(L, Kcal, TL, TA, rho60, FW, SW):
        tov = np.interp(L, lv, vv) * Kcal
        ts = TL if insulated else (7.0 * TL + TA) / 8.0
        dt = a * (ts - tb)
        ctsh = 1.0 + 2.0 * dt + dt * dt
        ctl, *_ = ctpl_raw(rho60, TL, 0.0, k0, k1, k2)
        return (tov * ctsh - FW) * ctl * (1.0 - SW / 100.0)

    return Model(
        "Atmospheric tank - net standard volume",
        f,
        [L, Kcal, TL, TA, rho60, FW, SW],
        output_name="NSV",
        output_unit=volume_unit,
        correlations=correlations,
        description="Static measurement: NSV = (TOV x CTSh - FW) x CTL x CSW",
    )
