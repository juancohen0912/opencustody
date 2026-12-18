"""Dynamic-measurement ticket quantities.

Chain used (dynamic measurement with a meter factor)::

    IV  = closing - opening                (indicated volume)
    CCF = CTL * CPL * MF                   (combined correction factor)
    GSV = IV * CCF                         (gross standard volume)
    CSW = 1 - %S&W / 100                   (sediment & water correction)
    NSV = GSV * CSW                        (net standard volume)

Rounding follows the supplied :class:`~opencustody.rounding.RoundingProfile`.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Optional

from ..rounding import PROVING_PROVISIONAL, RoundingProfile
from .ctpl import compute_ctpl


def csw(sw_percent: float) -> float:
    """Correction for sediment and water."""
    if not 0.0 <= sw_percent < 100.0:
        raise ValueError("S&W must be in [0, 100) %")
    return 1.0 - sw_percent / 100.0


@dataclass(frozen=True)
class TicketResult:
    indicated_volume: float
    meter_factor: float
    ctl: float
    cpl: float
    ccf: float
    gross_standard_volume: float
    csw: float
    net_standard_volume: float
    sw_volume: float
    commodity: str
    profile: str

    def as_dict(self) -> dict:
        return asdict(self)


def dynamic_ticket(
    *,
    meter_factor: float,
    density60_kgm3: float,
    temperature_f: float,
    pressure_psig: float = 0.0,
    sw_percent: float = 0.0,
    opening: Optional[float] = None,
    closing: Optional[float] = None,
    indicated_volume: Optional[float] = None,
    commodity="crude",
    alpha60: Optional[float] = None,
    rounding: RoundingProfile = PROVING_PROVISIONAL,
) -> TicketResult:
    """Net standard volume for a metered batch.

    Supply either ``indicated_volume`` or ``opening`` and ``closing`` meter
    readings. Volumes keep the units of the meter (bbl or m3).
    """
    if indicated_volume is None:
        if opening is None or closing is None:
            raise ValueError("Give indicated_volume or both opening and closing readings")
        indicated_volume = closing - opening
    if indicated_volume < 0:
        raise ValueError("Indicated volume is negative (closing < opening?)")

    iv = rounding.r("volume", indicated_volume)
    f = compute_ctpl(
        density60_kgm3, temperature_f, pressure_psig, commodity, alpha60=alpha60, rounding=rounding
    )
    mf = rounding.r("meter_factor", meter_factor)
    ccf = rounding.r("ccf", f.ctl * f.cpl * mf)
    gsv = rounding.r("volume", iv * ccf)
    c = csw(sw_percent)
    nsv = rounding.r("volume", gsv * c)
    return TicketResult(
        indicated_volume=iv,
        meter_factor=mf,
        ctl=f.ctl,
        cpl=f.cpl,
        ccf=ccf,
        gross_standard_volume=gsv,
        csw=c,
        net_standard_volume=nsv,
        sw_volume=rounding.r("volume", gsv - nsv),
        commodity=f.commodity.value,
        profile=rounding.name,
    )
