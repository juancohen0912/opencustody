import random

import pytest

from opencustody.liquids import ctpl_raw, dynamic_ticket
from opencustody.liquids.ctpl import K_CONSTANTS, Commodity
from opencustody.proving import Prover, ProvingRun, cps, cts_pipe, cts_svp, prove_meter

K = K_CONSTANTS[Commodity.CRUDE]


def _synthetic_runs(prover, true_mf, kf, rho, n=5, noise=1e-4, seed=1):
    rnd = random.Random(seed)
    runs = []
    for _ in range(n):
        tp, pp, tm, pm = 85 + rnd.uniform(-0.1, 0.1), 120.0, 85.3, 125.0
        ctlp, cplp, *_ = ctpl_raw(rho, tp, pp, *K)
        ctlm, cplm, *_ = ctpl_raw(rho, tm, pm, *K)
        gsvp = prover.base_volume * prover.cts(tp) * prover.cps(pp) * ctlp * cplp
        pulses = gsvp / (true_mf * ctlm * cplm) * kf * (1 + rnd.uniform(-noise, noise))
        runs.append(ProvingRun(round(pulses), tp, pp, tm, pm))
    return runs


@pytest.fixture
def prover():
    return Prover(base_volume=10.0, inside_diameter=11.938, wall_thickness=0.406)


def test_steel_corrections():
    assert cts_pipe(60.0, 1.86e-5) == 1.0
    assert cts_pipe(100.0, 1.86e-5) == pytest.approx(1 + 40 * 1.86e-5)
    assert cts_svp(60.0, 60.0, 1.2e-5, 8e-7) == 1.0
    assert cps(0.0, 12, 0.4, 3e7) == 1.0
    assert cps(100.0, 12, 0.4, 3e7) == pytest.approx(1 + 100 * 12 / (3e7 * 0.4))
    with pytest.raises(ValueError):
        cps(100, 12, 0, 3e7)


@pytest.mark.parametrize("method", ["average_data", "average_mf"])
def test_recovers_known_meter_factor(prover, method):
    runs = _synthetic_runs(prover, 1.0025, 1000.0, 860.0)
    r = prove_meter(prover, runs, nominal_k_factor=1000.0, density60_kgm3=860.0, method=method)
    assert r.meter_factor == pytest.approx(1.0025, abs=1.5e-4)
    assert r.repeatability_ok is True
    assert r.composite_k_factor == pytest.approx(1000.0 / r.meter_factor)


def test_poor_repeatability_fails(prover):
    runs = _synthetic_runs(prover, 1.0, 1000.0, 860.0, noise=2e-3, seed=3)
    r = prove_meter(prover, runs, nominal_k_factor=1000.0, density60_kgm3=860.0)
    assert r.repeatability_ok is False


def test_needs_two_runs(prover):
    with pytest.raises(ValueError):
        prove_meter(prover, [ProvingRun(1000, 60, 0, 60, 0)], nominal_k_factor=100, density60_kgm3=850)


def test_svp_uses_detector_temperature():
    svp = Prover(base_volume=0.5, inside_diameter=10.0, wall_thickness=0.5, kind="svp", material="stainless_17_4ph")
    assert svp.cts(80.0, 60.0) != svp.cts(80.0, 80.0)


def test_ticket_chain():
    t = dynamic_ticket(meter_factor=1.0025, density60_kgm3=860, temperature_f=85.3, pressure_psig=125, sw_percent=0.35, opening=1000.0, closing=11250.75)
    assert t.indicated_volume == 10250.75
    assert t.gross_standard_volume == pytest.approx(t.indicated_volume * t.ccf, abs=0.01)
    assert t.net_standard_volume == pytest.approx(t.gross_standard_volume * (1 - 0.0035), abs=0.01)
    with pytest.raises(ValueError):
        dynamic_ticket(meter_factor=1, density60_kgm3=860, temperature_f=80, opening=10, closing=5)
