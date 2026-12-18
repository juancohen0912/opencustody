"""Unit conversions used across opencustody.

All internal calculations of the liquid-correction core use US customary
units (degF, psig, kg/m3 at 60 degF), which is how the 2004 edition of the
temperature/pressure volume-correction algorithm is formulated. Helpers here
convert to and from the units most used in field practice.
"""

from __future__ import annotations

#: Density of water at 60 degF used to convert API gravity (kg/m3).
WATER_DENSITY_60F_KGM3 = 999.016

#: One US oil barrel in cubic metres (exact definition: 42 US gallons).
BBL_TO_M3 = 0.158987294928

#: One psi in kilopascals.
PSI_TO_KPA = 6.894757293168

#: One bar in psi.
BAR_TO_PSI = 100.0 / PSI_TO_KPA


def f_to_c(t_f):
    """Fahrenheit to Celsius."""
    return (t_f - 32.0) / 1.8


def c_to_f(t_c):
    """Celsius to Fahrenheit."""
    return t_c * 1.8 + 32.0


def api_to_density(api_gravity):
    """API gravity at 60 degF to density at 60 degF (kg/m3)."""
    return 141.5 / (api_gravity + 131.5) * WATER_DENSITY_60F_KGM3


def density_to_api(density_kgm3):
    """Density at 60 degF (kg/m3) to API gravity at 60 degF."""
    return 141.5 * WATER_DENSITY_60F_KGM3 / density_kgm3 - 131.5


def relative_density_to_density(rd60):
    """Relative density 60/60 degF to density at 60 degF (kg/m3)."""
    return rd60 * WATER_DENSITY_60F_KGM3


def kpa_to_psi(p_kpa):
    return p_kpa / PSI_TO_KPA


def psi_to_kpa(p_psi):
    return p_psi * PSI_TO_KPA


def bar_to_psi(p_bar):
    return p_bar * BAR_TO_PSI


def bbl_to_m3(v_bbl):
    return v_bbl * BBL_TO_M3


def m3_to_bbl(v_m3):
    return v_m3 / BBL_TO_M3
