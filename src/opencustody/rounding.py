"""Rounding and discrimination profiles.

Custody-transfer standards fix how many decimals each intermediate value
keeps, so that two independent implementations produce *identical* results.
Those rules change between editions, so opencustody never hard-codes them:
every calculation accepts a :class:`RoundingProfile`.

The bundled profiles are a starting point. **Before using results for
custody transfer, check every field against the edition of the standard
your contract cites and adjust.** ``NO_ROUNDING`` keeps full float
precision and is what the uncertainty module uses.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from decimal import ROUND_HALF_UP, Decimal
from typing import Optional


def round_half_up(value: float, decimals: Optional[int]) -> float:
    """Round half away from zero (not Python's banker's rounding).

    ``decimals=None`` returns the value unchanged.
    """
    if decimals is None:
        return float(value)
    quantum = Decimal(1).scaleb(-decimals)
    d = Decimal(repr(float(value))).quantize(quantum, rounding=ROUND_HALF_UP)
    return float(d)


@dataclass(frozen=True)
class RoundingProfile:
    """Number of decimals kept for each quantity (``None`` = no rounding)."""

    name: str
    # inputs
    temperature_f: Optional[int] = None
    pressure_psig: Optional[int] = None
    density_kgm3: Optional[int] = None
    # liquid correction factors
    ctl: Optional[int] = None
    cpl: Optional[int] = None
    ctpl: Optional[int] = None
    fp: Optional[int] = None
    # steel correction factors (provers)
    cts: Optional[int] = None
    cps: Optional[int] = None
    # combined factors and results
    ccf: Optional[int] = None
    meter_factor: Optional[int] = None
    volume: Optional[int] = None
    #: Prover and meter volumes inside a proving report (need more decimals
    #: than ticket volumes: 0.01 bbl on a 10 bbl prover is already 0.1 %).
    prover_volume: Optional[int] = None
    #: If True, CTPL/CCF are built from already-rounded factors (chain
    #: rounding). If False they are built from unrounded factors and only
    #: the product is rounded.
    chain_rounding: bool = False

    def r(self, field: str, value: float) -> float:
        return round_half_up(value, getattr(self, field))

    def with_(self, **changes) -> "RoundingProfile":
        return replace(self, **changes)


#: Full precision. Used for analysis and uncertainty propagation.
NO_ROUNDING = RoundingProfile(name="none")

#: Typical discrimination levels for the 2004 CTL/CPL procedure.
#: PROVISIONAL: verify against your copy of the standard.
CTPL_2004 = RoundingProfile(
    name="ctpl-2004-provisional",
    temperature_f=1,
    pressure_psig=0,
    density_kgm3=1,
    ctl=5,
    cpl=5,
    ctpl=5,
    fp=3,
)

#: Typical levels for dynamic measurement tickets and proving reports.
#: PROVISIONAL: verify against your copy of the standard.
PROVING_PROVISIONAL = RoundingProfile(
    name="proving-provisional",
    temperature_f=1,
    pressure_psig=0,
    density_kgm3=1,
    ctl=5,
    cpl=5,
    ctpl=5,
    fp=3,
    cts=5,
    cps=5,
    ccf=4,
    meter_factor=4,
    volume=2,
    prover_volume=5,
    chain_rounding=True,
)
