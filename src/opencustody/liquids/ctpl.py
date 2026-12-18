"""Temperature and pressure volume correction factors for liquid hydrocarbons.

Implements the calculation *procedure* of the 2004 generation of the
temperature/pressure volume-correction algorithm (API MPMS Ch. 11.1-2004 /
ASTM D1250-04 / IP 200/04) for crude oils, refined products, lubricating
oils and special applications.

What is implemented
-------------------
* CTL (temperature), CPL (pressure), CTPL and the scaled compressibility Fp.
* ITS-90 to IPTS-68 temperature conversion and the base-density shift.
* Automatic refined-product group selection from base density.
* Base density from observed density (iterative), 60 degF and 15 degC bases.

What is NOT included
--------------------
No text, tables or worked examples of any standard are reproduced here.
Users with a licensed copy of the standard should load its published example
cases into ``validation/reference_cases.csv``; the test-suite then checks this
implementation against them (see ``scripts/validate.py``).

The raw kernel :func:`ctpl_raw` is NumPy-vectorised so the uncertainty module
can run Monte Carlo simulations through the *same* equations used for
tickets.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Optional, Tuple

import numpy as np

from ..rounding import CTPL_2004, NO_ROUNDING, RoundingProfile
from ..units import api_to_density, c_to_f, kpa_to_psi

# ---------------------------------------------------------------------------
# Constants of the 2004 procedure
# ---------------------------------------------------------------------------

#: Temperature shift term (degF) used in the CTL equation.
DELTA_60 = 0.01374979547

#: 60 degF on ITS-90 expressed on IPTS-68 (degF).
T_BASE_IPTS68_F = 60.0068749

#: Coefficients of the ITS-90 -> IPTS-68 conversion polynomial (tau = t/630).
_ITS_COEFFS = (
    -0.148759,
    -0.267408,
    1.080760,
    1.269056,
    -4.089591,
    -1.871251,
    7.438081,
    -3.536296,
)

#: Validity limits.
T_MIN_F, T_MAX_F = -58.0, 302.0
P_MIN_PSIG, P_MAX_PSIG = 0.0, 1500.0
ALPHA_MIN, ALPHA_MAX = 230.0e-6, 930.0e-6


class Commodity(str, Enum):
    """Commodity groups of the 2004 procedure."""

    CRUDE = "crude"
    REFINED = "refined"  # automatic selection of the sub-group below
    GASOLINE = "gasoline"
    TRANSITION = "transition"
    JET = "jet"
    FUEL_OIL = "fuel_oil"
    LUBE = "lube"
    SPECIAL = "special"  # user supplies alpha60


#: K0, K1, K2 constants per commodity group.
K_CONSTANTS = {
    Commodity.CRUDE: (341.0957, 0.0, 0.0),
    Commodity.GASOLINE: (192.4571, 0.2438, 0.0),
    Commodity.TRANSITION: (1489.0670, 0.0, -0.00186840),
    Commodity.JET: (330.3010, 0.0, 0.0),
    Commodity.FUEL_OIL: (103.8720, 0.2701, 0.0),
    Commodity.LUBE: (0.0, 0.34878, 0.0),
}

#: Density limits at 60 degF (kg/m3), lower inclusive / upper exclusive
#: except the last refined group.
DENSITY_LIMITS = {
    Commodity.CRUDE: (610.6, 1163.5),
    Commodity.GASOLINE: (610.6, 770.352),
    Commodity.TRANSITION: (770.352, 787.5195),
    Commodity.JET: (787.5195, 838.3127),
    Commodity.FUEL_OIL: (838.3127, 1163.5),
    Commodity.LUBE: (800.9, 1163.5),
}


class OutOfRangeError(ValueError):
    """An input is outside the validity range of the procedure."""


class ConvergenceError(RuntimeError):
    """The iterative base-density search did not converge."""


# ---------------------------------------------------------------------------
# Raw (vectorised, unrounded) kernel
# ---------------------------------------------------------------------------


def its90_to_ipts68_f(t_f):
    """Convert an ITS-90 temperature (degF) to IPTS-68 (degF)."""
    t_c = (np.asarray(t_f, dtype=float) - 32.0) / 1.8
    tau = t_c / 630.0
    dt = np.zeros_like(tau)
    for a in reversed(_ITS_COEFFS):  # Horner form
        dt = (dt + a) * tau
    t68_c = t_c - dt
    out = t68_c * 1.8 + 32.0
    return float(out) if np.ndim(out) == 0 else out


def ctpl_raw(rho60, t_f, p_psig, k0, k1, k2, pe_psig=0.0):
    """Unrounded CTL, CPL, Fp, alpha60 and shifted density.

    Every argument may be a scalar or a NumPy array (broadcasting applies).

    Returns
    -------
    (ctl, cpl, fp, alpha60, rho_star)
        ``fp`` is the scaled compressibility in units of 1e-5 / psi, so that
        ``CPL = 1 / (1 - 1e-5 * Fp * (P - Pe))``.
    """
    rho60 = np.asarray(rho60, dtype=float)
    t = np.asarray(its90_to_ipts68_f(t_f), dtype=float)
    p = np.asarray(p_psig, dtype=float)

    # Shift base density from ITS-90 to IPTS-68 basis.
    a = DELTA_60 / 2.0 * ((k0 / rho60 + k1) / rho60 + k2)
    b = (2.0 * k0 + k1 * rho60) / (k0 + (k1 + k2 * rho60) * rho60)
    rho_star = rho60 * (1.0 + (np.exp(a * (1.0 + 0.8 * a)) - 1.0) / (1.0 + a * (1.0 + 1.6 * a) * b))

    alpha = (k0 / rho_star + k1) / rho_star + k2
    dtemp = t - T_BASE_IPTS68_F
    ctl = np.exp(-alpha * dtemp * (1.0 + 0.8 * alpha * (dtemp + DELTA_60)))

    fp = np.exp(-1.9947 + 0.00013427 * t + (793920.0 + 2326.0 * t) / rho_star**2)
    cpl = 1.0 / (1.0 - 1.0e-5 * fp * (p - pe_psig))

    def _s(x):
        return float(x) if np.ndim(x) == 0 else x

    return _s(ctl), _s(cpl), _s(fp), _s(alpha), _s(rho_star)


# ---------------------------------------------------------------------------
# Commodity handling
# ---------------------------------------------------------------------------


def select_refined_group(rho60: float) -> Commodity:
    """Pick the refined-product sub-group from base density (kg/m3 @ 60 degF)."""
    for group in (Commodity.GASOLINE, Commodity.TRANSITION, Commodity.JET):
        lo, hi = DENSITY_LIMITS[group]
        if lo <= rho60 < hi:
            return group
    lo, hi = DENSITY_LIMITS[Commodity.FUEL_OIL]
    if lo <= rho60 <= hi:
        return Commodity.FUEL_OIL
    raise OutOfRangeError(f"Base density {rho60:.4f} kg/m3 is outside the refined-product range")


def resolve_commodity(commodity, rho60: float, alpha60: Optional[float] = None) -> Tuple[Commodity, Tuple[float, float, float]]:
    """Return the concrete commodity group and its (K0, K1, K2)."""
    c = Commodity(commodity)
    if c is Commodity.SPECIAL:
        if alpha60 is None:
            raise ValueError("Commodity 'special' requires alpha60 (1/degF)")
        return c, (0.0, 0.0, float(alpha60))
    if c is Commodity.REFINED:
        c = select_refined_group(rho60)
    return c, K_CONSTANTS[c]


def _check_ranges(commodity: Commodity, rho60, t_f, p_psig, alpha60):
    if not (T_MIN_F <= t_f <= T_MAX_F):
        raise OutOfRangeError(f"Temperature {t_f} degF outside [{T_MIN_F}, {T_MAX_F}]")
    if not (P_MIN_PSIG <= p_psig <= P_MAX_PSIG):
        raise OutOfRangeError(f"Pressure {p_psig} psig outside [{P_MIN_PSIG}, {P_MAX_PSIG}]")
    if commodity is Commodity.SPECIAL:
        if not (ALPHA_MIN <= alpha60 <= ALPHA_MAX):
            raise OutOfRangeError(f"alpha60 {alpha60} outside [{ALPHA_MIN}, {ALPHA_MAX}] 1/degF")
        return
    lo, hi = DENSITY_LIMITS[commodity]
    if not (lo <= rho60 <= hi):
        raise OutOfRangeError(f"Base density {rho60} kg/m3 outside [{lo}, {hi}] for {commodity.value}")


# ---------------------------------------------------------------------------
# Public, rounded API
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CTPLResult:
    """Correction factors for one set of conditions."""

    commodity: Commodity
    density60_kgm3: float
    temperature_f: float
    pressure_psig: float
    alpha60: float
    fp: float
    ctl: float
    cpl: float
    ctpl: float
    profile: str

    def as_dict(self) -> dict:
        d = self.__dict__.copy()
        d["commodity"] = self.commodity.value
        return d


def compute_ctpl(
    density60_kgm3: float,
    temperature_f: float,
    pressure_psig: float = 0.0,
    commodity="crude",
    *,
    alpha60: Optional[float] = None,
    pe_psig: float = 0.0,
    rounding: RoundingProfile = CTPL_2004,
    check_ranges: bool = True,
) -> CTPLResult:
    """CTL, CPL and CTPL from base density at 60 degF.

    Parameters
    ----------
    density60_kgm3:
        Density at 60 degF, kg/m3 (use :func:`compute_ctpl_api` for API gravity).
    temperature_f:
        Liquid temperature, degF (ITS-90).
    pressure_psig:
        Liquid pressure, psig.
    commodity:
        ``crude``, ``refined`` (automatic sub-group), ``gasoline``,
        ``transition``, ``jet``, ``fuel_oil``, ``lube`` or ``special``.
    alpha60:
        Thermal expansion coefficient at 60 degF (1/degF), only for ``special``.
    pe_psig:
        Equilibrium vapour pressure, psig (0 for most crudes at ambient).
    rounding:
        Discrimination profile applied to inputs and outputs.
    """
    rho = rounding.r("density_kgm3", density60_kgm3)
    t = rounding.r("temperature_f", temperature_f)
    p = rounding.r("pressure_psig", pressure_psig)

    group, (k0, k1, k2) = resolve_commodity(commodity, rho, alpha60)
    if check_ranges:
        _check_ranges(group, rho, t, p, k2 if group is Commodity.SPECIAL else None)

    ctl, cpl, fp, alpha, _ = ctpl_raw(rho, t, p, k0, k1, k2, pe_psig)

    ctl_r = rounding.r("ctl", ctl)
    cpl_r = rounding.r("cpl", cpl)
    if rounding.chain_rounding:
        ctpl = rounding.r("ctpl", ctl_r * cpl_r)
    else:
        ctpl = rounding.r("ctpl", ctl * cpl)

    return CTPLResult(
        commodity=group,
        density60_kgm3=rho,
        temperature_f=t,
        pressure_psig=p,
        alpha60=alpha,
        fp=rounding.r("fp", fp),
        ctl=ctl_r,
        cpl=cpl_r,
        ctpl=ctpl,
        profile=rounding.name,
    )


def compute_ctpl_api(api_gravity60: float, temperature_f: float, pressure_psig: float = 0.0, commodity="crude", **kw) -> CTPLResult:
    """Same as :func:`compute_ctpl` but with API gravity at 60 degF."""
    return compute_ctpl(api_to_density(api_gravity60), temperature_f, pressure_psig, commodity, **kw)


def density60_from_observed(
    observed_density_kgm3: float,
    temperature_f: float,
    pressure_psig: float = 0.0,
    commodity="crude",
    *,
    alpha60: Optional[float] = None,
    pe_psig: float = 0.0,
    tol: float = 1.0e-10,
    max_iter: int = 100,
) -> float:
    """Base density at 60 degF from a density observed at (T, P).

    Solves ``rho_obs = rho60 * CTPL(rho60, T, P)`` by fixed-point iteration
    on unrounded factors. Refined-product sub-groups are re-selected at each
    iteration. Glass-hydrometer corrections are out of scope.
    """
    rho60 = float(observed_density_kgm3)
    for _ in range(max_iter):
        _, (k0, k1, k2) = resolve_commodity(commodity, rho60, alpha60)
        ctl, cpl, *_ = ctpl_raw(rho60, temperature_f, pressure_psig, k0, k1, k2, pe_psig)
        new = observed_density_kgm3 / (ctl * cpl)
        if abs(new - rho60) < tol:
            return new
        rho60 = new
    raise ConvergenceError(
        f"No convergence after {max_iter} iterations (last {rho60:.6f} kg/m3); "
        "the density may sit on a refined-product group boundary"
    )


# ---------------------------------------------------------------------------
# Metric (15 degC base) convenience
# ---------------------------------------------------------------------------

_T15C_F = c_to_f(15.0)  # 59 degF


def density60_from_density15(density15_kgm3: float, commodity="crude", alpha60=None) -> float:
    """Density at 60 degF equivalent to a density at 15 degC (kg/m3)."""
    return density60_from_observed(density15_kgm3, _T15C_F, 0.0, commodity, alpha60=alpha60)


def compute_ctpl_15c(
    density15_kgm3: float,
    temperature_c: float,
    pressure_kpa: float = 0.0,
    commodity="crude",
    *,
    alpha60: Optional[float] = None,
    rounding: RoundingProfile = CTPL_2004,
) -> CTPLResult:
    """CTL/CPL to a 15 degC base from density at 15 degC.

    CTL(15 degC base) = CTL60(T) / CTL60(15 degC). Rounding of the metric
    procedure is applied to the outputs only; temperature and pressure are
    converted before rounding.
    """
    rho60 = density60_from_density15(density15_kgm3, commodity, alpha60)
    t_f = c_to_f(temperature_c)
    p_psig = kpa_to_psi(pressure_kpa)
    group, (k0, k1, k2) = resolve_commodity(commodity, rho60, alpha60)
    _check_ranges(group, rho60, t_f, p_psig, k2 if group is Commodity.SPECIAL else None)

    ctl_t, cpl, fp, alpha, _ = ctpl_raw(rho60, t_f, p_psig, k0, k1, k2)
    ctl_15, *_ = ctpl_raw(rho60, _T15C_F, 0.0, k0, k1, k2)
    ctl = ctl_t / ctl_15
    ctl_r = rounding.r("ctl", ctl)
    cpl_r = rounding.r("cpl", cpl)
    ctpl = rounding.r("ctpl", ctl_r * cpl_r if rounding.chain_rounding else ctl * cpl)
    return CTPLResult(
        commodity=group,
        density60_kgm3=rho60,
        temperature_f=t_f,
        pressure_psig=p_psig,
        alpha60=alpha,
        fp=rounding.r("fp", fp),
        ctl=ctl_r,
        cpl=cpl_r,
        ctpl=ctpl,
        profile=rounding.name,
    )


__all__ = [
    "Commodity",
    "CTPLResult",
    "ConvergenceError",
    "OutOfRangeError",
    "NO_ROUNDING",
    "compute_ctpl",
    "compute_ctpl_15c",
    "compute_ctpl_api",
    "ctpl_raw",
    "density60_from_density15",
    "density60_from_observed",
    "its90_to_ipts68_f",
    "resolve_commodity",
    "select_refined_group",
]
