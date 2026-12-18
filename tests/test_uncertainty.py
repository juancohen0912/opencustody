import math

import numpy as np
import pytest

from opencustody.proving import Prover, ProvingRun
from opencustody.uncertainty import (
    Input, Model, coriolis_mass_input, coriolis_nsv, meter_nsv,
    proving_meter_factor_from_runs, tank_nsv, to_dict, to_html, to_markdown,
)


def test_input_constructors():
    assert Input.rectangular("a", 0, math.sqrt(3)).u == pytest.approx(1)
    assert Input.triangular("a", 0, math.sqrt(6)).u == pytest.approx(1)
    assert Input.u_shaped("a", 0, math.sqrt(2)).u == pytest.approx(1)
    assert Input.from_expanded("a", 5, 0.4, 2).u == pytest.approx(0.2)
    x = Input.from_readings("a", [1, 2, 3, 4, 5])
    assert x.value == 3 and x.dof == 4 and x.kind == "A"
    assert x.u == pytest.approx(np.std([1, 2, 3, 4, 5], ddof=1) / math.sqrt(5))
    with pytest.raises(ValueError):
        Input("bad name", 1, 1)
    with pytest.raises(ValueError):
        Input("a", 1, -1)


def test_sum_model_matches_analytic_and_welch_satterthwaite():
    m = Model("sum", lambda a, b: a + b, [Input("a", 1, 1, dof=4), Input("b", 2, 1)])
    g = m.gum()
    assert g.y == 3
    assert g.uc == pytest.approx(math.sqrt(2))
    assert g.veff == pytest.approx(16)
    assert g.k == pytest.approx(2.1199, abs=1e-3)  # t(0.975, 16)


def test_product_model_relative_uncertainty():
    m = Model("prod", lambda a, b: a * b, [Input.from_relative("a", 10, 0.01), Input.from_relative("b", 5, 0.02)])
    g = m.gum()
    assert g.uc / g.y == pytest.approx(math.hypot(0.01, 0.02), rel=1e-6)
    assert sum(r.percent for r in g.rows) == pytest.approx(100)


def test_correlation_changes_variance():
    inp = [Input("a", 1, 1), Input("b", 1, 1)]
    diff0 = Model("d", lambda a, b: a - b, inp).gum().uc
    diff1 = Model("d", lambda a, b: a - b, inp, correlations={("a", "b"): 0.8}).gum().uc
    assert diff0 == pytest.approx(math.sqrt(2))
    assert diff1 == pytest.approx(math.sqrt(2 - 1.6))
    with pytest.raises(ValueError):
        Model("d", lambda a, b: a - b, inp, correlations={("a", "z"): 0.5})


def test_monte_carlo_validates_linear_gaussian_model():
    m = Model("lin", lambda a, b: 2 * a + 3 * b, [Input("a", 1, 0.1), Input("b", 2, 0.05)])
    g = m.gum()
    mc = m.monte_carlo(seed=4)
    assert mc.u == pytest.approx(g.uc, rel=0.01)
    assert Model.validate(g, mc).passed


def test_monte_carlo_detects_non_gaussian_output():
    m = Model("rect", lambda a: a, [Input.rectangular("a", 0, 1)])
    g = m.gum()
    mc = m.monte_carlo(seed=5)
    assert not Model.validate(g, mc).passed  # 95 % of a rectangle is narrower than +/-1.96u
    assert mc.high == pytest.approx(0.95, abs=0.01)


def test_correlated_monte_carlo():
    m = Model("d", lambda a, b: a - b, [Input("a", 1, 1), Input("b", 1, 1)], correlations={("a", "b"): 0.8})
    mc = m.monte_carlo(400_000, seed=6)
    assert mc.u == pytest.approx(math.sqrt(0.4), rel=0.01)


def test_scalar_function_fallback_warns():
    m = Model("s", lambda a: float(a) * 2, [Input("a", 1, 0.1)])
    with pytest.warns(RuntimeWarning):
        mc = m.monte_carlo(2000, seed=1)
    assert mc.n == 2000


def _meter_model():
    return meter_nsv(
        Input.normal("IV", 10000, 0.05, unit="bbl"), Input.normal("MF", 1.0, 0.00015),
        Input.normal("rho60", 860, 0.5), Input.normal("T", 90, 0.25),
        Input.normal("P", 100, 2), Input.rectangular("SW", 0.3, 0.05),
    )


def test_meter_template_sensitivities_have_physical_signs():
    g = _meter_model().gum()
    c = {r.name: r.sensitivity for r in g.rows}
    assert c["IV"] > 0 and c["MF"] > 0 and c["P"] > 0
    assert c["T"] < 0 and c["SW"] < 0
    # temperature sensitivity ~ -IV * alpha60
    assert c["T"] == pytest.approx(-10000 * 341.0957 / 860**2, rel=0.05)


def test_template_rejects_wrong_input_names():
    with pytest.raises(ValueError, match="missing"):
        meter_nsv(Input("X", 1, 1), Input("MF", 1, 0), Input("rho60", 860, 0), Input("T", 60, 0), Input("P", 0, 0), Input("SW", 0, 0))


def test_proving_template_from_runs():
    prover = Prover(base_volume=10.0, inside_diameter=11.938, wall_thickness=0.406)
    runs = [ProvingRun(9975 + d, 85.0, 120, 85.3, 125) for d in (0, 1, -1, 1, 0)]
    m = proving_meter_factor_from_runs(
        prover, runs, nominal_k_factor=1000, bpv_expanded=0.0008, density60_kgm3=860, u_density=0.5,
        u_prover_temperature_f=0.1, u_meter_temperature_f=0.1, u_prover_pressure_psig=1, u_meter_pressure_psig=1,
        temperature_correlation=0.5,
    )
    g = m.gum()
    assert g.y == pytest.approx(1.0032, abs=2e-4)
    assert 0 < g.relative_U_percent < 0.05
    assert g.correlation_variance < 0  # opposite-sign sensitivities -> correlation helps


def test_coriolis_and_tank_templates():
    c = coriolis_nsv(coriolis_mass_input(1e6, 0.1, 30, 90000), Input("rho60", 860, 0.3), Input.rectangular("SW", 0.2, 0.05))
    g = c.gum()
    assert g.y == pytest.approx(1e6 / 860 * 0.998 / 0.158987294928)
    lv = np.linspace(0, 15, 31)
    t = tank_nsv(
        L=Input("L", 10, 0.0015, unit="m"), Kcal=Input.from_relative("Kcal", 1, 5e-4), TL=Input("TL", 95, 0.5),
        TA=Input("TA", 80, 2), rho60=Input("rho60", 860, 0.5), FW=Input.rectangular("FW", 2, 1),
        SW=Input.rectangular("SW", 0.3, 0.05), strapping_levels=lv, strapping_volumes=lv * 1200,
    )
    g = t.gum()
    assert 11500 < g.y < 12000
    with pytest.raises(ValueError):
        tank_nsv(L=Input("L", 20, 0.0015), Kcal=Input("Kcal", 1, 0), TL=Input("TL", 95, 0), TA=Input("TA", 80, 0),
                 rho60=Input("rho60", 860, 0), FW=Input("FW", 0, 0), SW=Input("SW", 0, 0),
                 strapping_levels=lv, strapping_volumes=lv * 1200)


def test_reports_escape_html_and_serialise():
    m = _meter_model()
    g = m.gum()
    mc = m.monte_carlo(20_000, seed=1)
    page = to_html(m, g, mc, title="<script>alert(1)</script>", notes="a & b")
    assert "<script>alert(1)</script>" not in page
    assert "&lt;script&gt;" in page and "a &amp; b" in page
    assert "http://" not in page and "https://" not in page  # no external resources
    assert "NSV" in to_markdown(g, mc)
    d = to_dict(g, mc, Model.validate(g, mc))
    assert d["validation"]["tolerance"] > 0
