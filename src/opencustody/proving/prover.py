"""Meter proving with displacement provers (pipe and small-volume provers).

For each proving run::

    CTSp = 1 + (Tp - Tb) * Gc                       (pipe prover)
         = [1 + (Tp - Tb) * Ga] * [1 + (Td - Tb) * Gl]  (SVP, detectors on a rod)
    CPSp = 1 + P * ID / (E * WT)
    CCFp = CTSp * CPSp * CTLp * CPLp
    GSVp = BPV * CCFp                               (prover volume at base)

    IVm  = N / KF                                   (meter indicated volume)
    CCFm = CTLm * CPLm
    ISVm = IVm * CCFm                               (meter volume at base)

    MF   = GSVp / ISVm

Two averaging methods are offered:

* ``average_data``: average pulses, temperatures and pressures over the runs,
  then compute one meter factor. Repeatability is evaluated on pulses.
* ``average_mf``: compute an intermediate meter factor per run and average
  them. Repeatability is evaluated on the intermediate meter factors.

Material constants and repeatability limits below are typical published
values provided for convenience. **Always use the coefficients from your
prover's calibration certificate and the limits from the edition of the
proving standard in your contract.**
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from statistics import mean
from typing import Dict, List, Optional, Sequence

from ..liquids.ctpl import compute_ctpl
from ..rounding import PROVING_PROVISIONAL, RoundingProfile

# ---------------------------------------------------------------------------
# Typical material constants (per degF; modulus in psi)
# ---------------------------------------------------------------------------

MATERIALS: Dict[str, Dict[str, float]] = {
    "carbon_steel": {"gl": 6.2e-6, "ga": 1.24e-5, "gc": 1.86e-5, "e_psi": 3.0e7},
    "stainless_304": {"gl": 9.6e-6, "ga": 1.92e-5, "gc": 2.88e-5, "e_psi": 2.8e7},
    "stainless_316": {"gl": 8.83e-6, "ga": 1.766e-5, "gc": 2.649e-5, "e_psi": 2.8e7},
    "stainless_17_4ph": {"gl": 6.0e-6, "ga": 1.2e-5, "gc": 1.8e-5, "e_psi": 2.85e7},
    "invar": {"gl": 8.0e-7, "ga": 1.6e-6, "gc": 2.4e-6, "e_psi": 2.05e7},
}

#: Typical run-count / repeatability-range pairs (percent) for a meter-factor
#: uncertainty of about +/-0.027 %. Verify against your edition.
REPEATABILITY_LIMITS_PCT: Dict[int, float] = {
    3: 0.02,
    4: 0.03,
    5: 0.05,
    6: 0.06,
    7: 0.08,
    8: 0.09,
    9: 0.10,
    10: 0.12,
}


# ---------------------------------------------------------------------------
# Steel corrections
# ---------------------------------------------------------------------------


def cts_pipe(tp_f: float, gc: float, tb_f: float = 60.0) -> float:
    """Temperature correction for steel of a pipe (or tank) prover."""
    return 1.0 + (tp_f - tb_f) * gc


def cts_svp(tp_f: float, td_f: float, ga: float, gl: float, tb_f: float = 60.0) -> float:
    """Temperature correction for a small-volume prover whose detector
    mounting (rod) is at temperature ``td_f`` and expands with ``gl``."""
    return (1.0 + (tp_f - tb_f) * ga) * (1.0 + (td_f - tb_f) * gl)


def cps(p_psig: float, inside_diameter: float, wall_thickness: float, modulus_psi: float) -> float:
    """Pressure correction for steel (thin-wall approximation).

    ``inside_diameter`` and ``wall_thickness`` must share the same unit.
    """
    if wall_thickness <= 0 or modulus_psi <= 0:
        raise ValueError("wall_thickness and modulus must be positive")
    return 1.0 + p_psig * inside_diameter / (modulus_psi * wall_thickness)


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Prover:
    """Calibrated displacement prover."""

    base_volume: float  # BPV, same unit as the meter K-factor (bbl or m3)
    inside_diameter: float
    wall_thickness: float
    kind: str = "pipe"  # "pipe" or "svp"
    material: str = "carbon_steel"
    gc: Optional[float] = None  # cubical, overrides material
    ga: Optional[float] = None  # area, overrides material (SVP)
    gl_rod: Optional[float] = None  # linear coefficient of detector rod (SVP)
    modulus_psi: Optional[float] = None
    base_temperature_f: float = 60.0
    name: str = ""

    def _m(self, key):
        return MATERIALS[self.material][key]

    @property
    def gc_eff(self) -> float:
        return self.gc if self.gc is not None else self._m("gc")

    @property
    def ga_eff(self) -> float:
        return self.ga if self.ga is not None else self._m("ga")

    @property
    def gl_rod_eff(self) -> float:
        return self.gl_rod if self.gl_rod is not None else MATERIALS["invar"]["gl"]

    @property
    def e_eff(self) -> float:
        return self.modulus_psi if self.modulus_psi is not None else self._m("e_psi")

    def cts(self, tp_f: float, td_f: Optional[float] = None) -> float:
        if self.kind == "pipe":
            return cts_pipe(tp_f, self.gc_eff, self.base_temperature_f)
        if self.kind == "svp":
            return cts_svp(tp_f, tp_f if td_f is None else td_f, self.ga_eff, self.gl_rod_eff, self.base_temperature_f)
        raise ValueError(f"Unknown prover kind {self.kind!r}")

    def cps(self, p_psig: float) -> float:
        return cps(p_psig, self.inside_diameter, self.wall_thickness, self.e_eff)


@dataclass(frozen=True)
class ProvingRun:
    """One proving run (pass or set of passes)."""

    pulses: float  # whole or interpolated meter pulses
    prover_temperature_f: float
    prover_pressure_psig: float
    meter_temperature_f: float
    meter_pressure_psig: float
    detector_temperature_f: Optional[float] = None  # SVP rod temperature


@dataclass
class RunDetail:
    pulses: float
    cts_p: float
    cps_p: float
    ctl_p: float
    cpl_p: float
    ccf_p: float
    gsv_p: float
    iv_m: float
    ctl_m: float
    cpl_m: float
    ccf_m: float
    isv_m: float
    intermediate_mf: float
    intermediate_mf_raw: float


@dataclass
class ProvingResult:
    meter_factor: float
    method: str
    n_runs: int
    repeatability_pct: float
    repeatability_limit_pct: Optional[float]
    repeatability_ok: Optional[bool]
    nominal_k_factor: float
    composite_k_factor: float
    runs: List[RunDetail] = field(default_factory=list)
    profile: str = ""

    def as_dict(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------
# Calculation
# ---------------------------------------------------------------------------


def _range_pct(values: Sequence[float]) -> float:
    lo = min(values)
    return (max(values) - lo) / lo * 100.0


def _run_detail(prover, run, k_factor, density60, commodity, alpha60, rnd) -> RunDetail:
    cts_p = rnd.r("cts", prover.cts(run.prover_temperature_f, run.detector_temperature_f))
    cps_p = rnd.r("cps", prover.cps(run.prover_pressure_psig))
    fp = compute_ctpl(density60, run.prover_temperature_f, run.prover_pressure_psig, commodity, alpha60=alpha60, rounding=rnd)
    fm = compute_ctpl(density60, run.meter_temperature_f, run.meter_pressure_psig, commodity, alpha60=alpha60, rounding=rnd)

    if rnd.chain_rounding:
        ccf_p = rnd.r("ccf", cts_p * cps_p * fp.ctl * fp.cpl)
        ccf_m = rnd.r("ccf", fm.ctl * fm.cpl)
    else:
        ccf_p = cts_p * cps_p * fp.ctl * fp.cpl
        ccf_m = fm.ctl * fm.cpl

    gsv_p = rnd.r("prover_volume", prover.base_volume * ccf_p)
    iv_m = rnd.r("prover_volume", run.pulses / k_factor)
    isv_m = rnd.r("prover_volume", iv_m * ccf_m)
    return RunDetail(
        pulses=run.pulses,
        cts_p=cts_p,
        cps_p=cps_p,
        ctl_p=fp.ctl,
        cpl_p=fp.cpl,
        ccf_p=ccf_p,
        gsv_p=gsv_p,
        iv_m=iv_m,
        ctl_m=fm.ctl,
        cpl_m=fm.cpl,
        ccf_m=ccf_m,
        isv_m=isv_m,
        intermediate_mf=rnd.r("meter_factor", gsv_p / isv_m),
        intermediate_mf_raw=gsv_p / isv_m,
    )


def prove_meter(
    prover: Prover,
    runs: Sequence[ProvingRun],
    *,
    nominal_k_factor: float,
    density60_kgm3: float,
    commodity="crude",
    alpha60: Optional[float] = None,
    method: str = "average_data",
    rounding: RoundingProfile = PROVING_PROVISIONAL,
    repeatability_limits: Optional[Dict[int, float]] = None,
) -> ProvingResult:
    """Compute the meter factor from a set of proving runs.

    ``nominal_k_factor`` is in pulses per unit volume of ``prover.base_volume``.
    """
    if len(runs) < 2:
        raise ValueError("At least two proving runs are required")
    limits = REPEATABILITY_LIMITS_PCT if repeatability_limits is None else repeatability_limits
    rnd = rounding
    details = [_run_detail(prover, r, nominal_k_factor, density60_kgm3, commodity, alpha60, rnd) for r in runs]

    if method == "average_data":
        avg = ProvingRun(
            pulses=mean(r.pulses for r in runs),
            prover_temperature_f=mean(r.prover_temperature_f for r in runs),
            prover_pressure_psig=mean(r.prover_pressure_psig for r in runs),
            meter_temperature_f=mean(r.meter_temperature_f for r in runs),
            meter_pressure_psig=mean(r.meter_pressure_psig for r in runs),
            detector_temperature_f=(
                mean(r.detector_temperature_f for r in runs)
                if all(r.detector_temperature_f is not None for r in runs)
                else None
            ),
        )
        d = _run_detail(prover, avg, nominal_k_factor, density60_kgm3, commodity, alpha60, rnd)
        mf = d.intermediate_mf
        rep = _range_pct([r.pulses for r in runs])
    elif method == "average_mf":
        mf = rnd.r("meter_factor", mean(d.intermediate_mf for d in details))
        # repeatability on unrounded intermediate factors (rounding to the
        # MF discrimination level would hide the spread)
        rep = _range_pct([d.intermediate_mf_raw for d in details])
    else:
        raise ValueError("method must be 'average_data' or 'average_mf'")

    limit = limits.get(len(runs))
    return ProvingResult(
        meter_factor=mf,
        method=method,
        n_runs=len(runs),
        repeatability_pct=rep,
        repeatability_limit_pct=limit,
        repeatability_ok=None if limit is None else rep <= limit + 1e-12,
        nominal_k_factor=nominal_k_factor,
        composite_k_factor=nominal_k_factor / mf,
        runs=details,
        profile=rnd.name,
    )
