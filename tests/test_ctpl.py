
import numpy as np
import pytest

from opencustody.liquids import (
    Commodity, OutOfRangeError, compute_ctpl, compute_ctpl_15c, compute_ctpl_api,
    ctpl_raw, density60_from_density15, density60_from_observed, select_refined_group,
)
from opencustody.liquids.ctpl import K_CONSTANTS, its90_to_ipts68_f
from opencustody.rounding import NO_ROUNDING
from opencustody.units import api_to_density, density_to_api


def test_its90_base_temperature_maps_to_ipts68_base():
    assert its90_to_ipts68_f(60.0) == pytest.approx(60.0068749, abs=5e-7)


@pytest.mark.parametrize("commodity,rho", [("crude", 850.0), ("refined", 750.0), ("refined", 820.0), ("lube", 900.0)])
def test_ctl_is_one_at_base_conditions(commodity, rho):
    r = compute_ctpl(rho, 60.0, 0.0, commodity)
    assert r.ctl == 1.0
    assert r.cpl == 1.0


def test_ctl_decreases_with_temperature_and_cpl_increases_with_pressure():
    temps = [0, 30, 60, 90, 150, 250]
    ctls = [compute_ctpl(860, t, 0, rounding=NO_ROUNDING).ctl for t in temps]
    assert all(a > b for a, b in zip(ctls, ctls[1:]))
    cpls = [compute_ctpl(860, 100, p, rounding=NO_ROUNDING).cpl for p in (0, 100, 500, 1500)]
    assert all(a < b for a, b in zip(cpls, cpls[1:]))


def test_regression_crude_30api_100f():
    # Regression value of THIS implementation (not an official standard
    # value). Consistent with the classic tables for 30 API at 100 degF.
    r = compute_ctpl_api(30.0, 100.0, 0.0, "crude")
    assert r.ctl == pytest.approx(0.98210, abs=1e-5)


def test_heavier_crude_expands_less():
    light = compute_ctpl(780, 120, 0, rounding=NO_ROUNDING).ctl
    heavy = compute_ctpl(950, 120, 0, rounding=NO_ROUNDING).ctl
    assert heavy > light


def test_refined_group_selection_boundaries():
    assert select_refined_group(700) is Commodity.GASOLINE
    assert select_refined_group(770.352) is Commodity.TRANSITION
    assert select_refined_group(787.5195) is Commodity.JET
    assert select_refined_group(838.3127) is Commodity.FUEL_OIL
    assert select_refined_group(1163.5) is Commodity.FUEL_OIL
    with pytest.raises(OutOfRangeError):
        select_refined_group(1200)


def test_out_of_range_inputs_raise():
    with pytest.raises(OutOfRangeError):
        compute_ctpl(500, 60)
    with pytest.raises(OutOfRangeError):
        compute_ctpl(850, 400)
    with pytest.raises(OutOfRangeError):
        compute_ctpl(850, 60, 2000)
    with pytest.raises(OutOfRangeError):
        compute_ctpl(850, 60, commodity="special", alpha60=1e-3)


def test_special_application_requires_alpha():
    with pytest.raises(ValueError):
        compute_ctpl(850, 80, commodity="special")
    r = compute_ctpl(850, 80, commodity="special", alpha60=5e-4, rounding=NO_ROUNDING)
    assert r.ctl < 1


@pytest.mark.parametrize("t,p", [(40.0, 0.0), (100.0, 150.0), (200.0, 800.0)])
def test_observed_density_round_trip(t, p):
    rho60 = density60_from_observed(845.0, t, p)
    back = rho60 * compute_ctpl(rho60, t, p, rounding=NO_ROUNDING).ctpl
    assert back == pytest.approx(845.0, abs=1e-8)


def test_metric_base_15c():
    rho60 = density60_from_density15(870.0)
    assert rho60 < 870.0  # 60 degF is warmer than 15 degC
    r = compute_ctpl_15c(870.0, 15.0, 0.0, rounding=NO_ROUNDING)
    assert r.ctl == pytest.approx(1.0, abs=1e-12)
    assert compute_ctpl_15c(870.0, 40.0, 0.0).ctl < 1.0


def test_raw_kernel_is_vectorised_and_matches_scalar():
    rho = np.array([800.0, 860.0, 950.0])
    t = np.array([70.0, 100.0, 140.0])
    k = K_CONSTANTS[Commodity.CRUDE]
    ctl, cpl, *_ = ctpl_raw(rho, t, 200.0, *k)
    for i in range(3):
        s, *_ = ctpl_raw(rho[i], t[i], 200.0, *k)
        assert ctl[i] == pytest.approx(s, rel=1e-15)


def test_api_density_conversions_are_inverse():
    for api in (10, 25.5, 40, 60):
        assert density_to_api(api_to_density(api)) == pytest.approx(api, abs=1e-10)
    assert api_to_density(10.0) == pytest.approx(999.016, abs=1e-9)


def test_rounding_is_half_up():
    from opencustody.rounding import round_half_up
    assert round_half_up(0.123455, 5) == 0.12346
    assert round_half_up(2.5, 0) == 3.0
    assert round_half_up(-2.5, 0) == -3.0
