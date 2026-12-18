<div align="center">

# opencustody

**Open-source custody-transfer calculations for liquid hydrocarbons**

Volume correction (CTL/CPL) · meter proving · batch tickets · GUM + Monte Carlo uncertainty budgets

[![CI](https://github.com/juancohen0912/opencustody/actions/workflows/ci.yml/badge.svg)](https://github.com/juancohen0912/opencustody/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-alpha-orange)

[Español](README.es.md) · [Methodology](docs/methodology.md) · [Validation](validation/README.md) · [Security](SECURITY.md) · [Privacy](PRIVACY.md)

</div>

---

Every barrel that changes hands is corrected for temperature and pressure, multiplied by a meter factor, and (increasingly) reported with an uncertainty. The software that does this is almost always closed, licensed per seat, or buried in a flow computer. **opencustody** puts the whole chain in one transparent, tested Python package:

| | What you get |
|---|---|
| **Liquids** | CTL, CPL, CTPL and Fp following the 2004 generation of the volume-correction procedure: crude, refined products (automatic group selection), lubricating oils and special applications; 60 °F and 15 °C bases; base density from observed density |
| **Proving** | Pipe and small-volume provers: CTS, CPS, CCF, meter factor by *average data* or *average meter factor*, repeatability check, composite K-factor |
| **Tickets** | IV → GSV → NSV with S&W, configurable discrimination/rounding profiles |
| **Uncertainty** | GUM law of propagation with numerical sensitivities, correlations, Welch–Satterthwaite; adaptive Monte Carlo (GUM-S1) with automatic GUM validation |
| **Templates** | Ready-made budgets for turbine/ultrasonic meters with MF, proving, Coriolis and atmospheric tanks, all using the *same* CTL/CPL equations as the tickets |
| **Reports** | Self-contained HTML (no external resources), Markdown and JSON |

<p align="center"><img src="docs/img/meter_budget.png" width="640" alt="Uncertainty budget of a LACT unit: share of variance per input"></p>

## Install

```bash
pip install "opencustody[report]"      # once published on PyPI
# or, from source
git clone https://github.com/juancohen0912/opencustody && cd opencustody
pip install -e ".[dev]"
```

## 60-second tour

```python
from opencustody import compute_ctpl_api, Prover, ProvingRun, prove_meter, dynamic_ticket

# 1. Volume correction: 30 API crude at 100 degF and 500 psig
f = compute_ctpl_api(30.0, 100.0, 500.0, "crude")
print(f.ctl, f.cpl, f.ctpl)                # 0.9821 1.00264 0.98469

# 2. Meter factor from five proving runs
prover = Prover(base_volume=10.0, inside_diameter=11.938, wall_thickness=0.406)
runs = [ProvingRun(9975, 85.02, 120, 85.3, 125), ProvingRun(9976, 85.05, 120, 85.3, 125),
        ProvingRun(9974, 84.98, 120, 85.3, 125), ProvingRun(9976, 85.01, 120, 85.3, 125),
        ProvingRun(9975, 85.00, 120, 85.3, 125)]
p = prove_meter(prover, runs, nominal_k_factor=1000, density60_kgm3=860)
print(p.meter_factor, f"{p.repeatability_pct:.3f} %", p.repeatability_ok)   # 1.0032 0.020 % True

# 3. Net standard volume of the batch
t = dynamic_ticket(meter_factor=p.meter_factor, density60_kgm3=860, temperature_f=85.3,
                   pressure_psig=125, sw_percent=0.35, indicated_volume=10250.75)
print(t.net_standard_volume)               # bbl
```

### Uncertainty budget in a few lines

```python
from opencustody.uncertainty import Input, meter_nsv, to_html

model = meter_nsv(
    IV=Input.rectangular("IV", 10250.75, 0.005, unit="bbl"),
    MF=Input.from_expanded("MF", 1.0025, 0.00027, k=2),
    rho60=Input.from_expanded("rho60", 860.0, 1.0, unit="kg/m3"),
    T=Input.from_expanded("T", 85.3, 0.5, unit="degF"),
    P=Input.from_expanded("P", 125.0, 4.0, unit="psig"),
    SW=Input.rectangular("SW", 0.35, 0.05, unit="%"),
)
gum = model.gum()                 # budget, u_c, v_eff, k, U
mc = model.monte_carlo(seed=1)    # adaptive Monte Carlo (GUM-S1)
open("budget.html", "w").write(to_html(model, gum, mc))
```

The report tells you which inputs dominate and whether the GUM interval is confirmed by Monte Carlo. When it is not (e.g. a rectangular S&W term dominates), report the Monte Carlo interval.

## Command line

```bash
opencustody ctpl --api 30 --temp-f 100 --psig 500
opencustody ticket --iv 10250.75 --mf 1.0025 --api 33 --temp-f 85.3 --psig 125 --sw 0.35
opencustody prove examples/proving.json
opencustody uncertainty examples/uncertainty_meter.json --html budget.html
```

All configuration files are plain JSON (see [`examples/`](examples)); nothing in them is executed.

## Validation status

Correctness is the whole point of this library, so its status is stated plainly:

| Check | Status |
|---|---|
| Base conditions give CTL = CPL = 1.00000 for every commodity group | ✅ automated test |
| ITS-90 → IPTS-68 base temperature (60.0068749 °F) | ✅ automated test |
| Observed ↔ base density round trip | ✅ automated test |
| Physical behaviour (monotonic CTL/CPL, heavier oils expand less) | ✅ automated tests |
| Proving recovers a known meter factor from synthetic runs | ✅ automated test |
| GUM vs analytic results, Welch–Satterthwaite, correlations, Monte Carlo | ✅ automated tests |
| **Worked examples published in the standards** | ⏳ **load them into [`validation/reference_cases.csv`](validation)**, then run `pytest` and `python scripts/validate.py` |

The standards' text, tables and examples are copyrighted and are **not** distributed here. If you hold a licensed copy, adding its example cases turns the last row green and makes the comparison part of CI. Contributions of independent comparisons (e.g. against your flow computer) are very welcome.

## Rounding profiles

Custody-transfer standards fix the decimals kept at each step so that independent implementations agree. Those rules vary between editions, so they are **data, not code**:

```python
from opencustody.rounding import PROVING_PROVISIONAL, NO_ROUNDING
my_profile = PROVING_PROVISIONAL.with_(name="contract-2026", ccf=5)
```

The bundled profiles are marked *provisional*: check every field against the edition your contract cites.

## Disclaimer

opencustody is provided "as is" (MIT licence). It is **not** certified by any standards body or regulator, and it is not a substitute for the standards themselves. Before using any result commercially, validate it against the official examples of the edition your contract or regulator requires, and against your own certified systems. Names of standards are used only to describe the calculations implemented.

## Roadmap

- [ ] NGL/LPG corrections and vapour-pressure helpers
- [ ] Master-meter proving and waterdraw base-prover-volume calculations
- [ ] Floating-roof and tank-bottom corrections; mass and weight-in-air
- [ ] Uncertainty templates for ultrasonic gas meters and orifice plates (building on [pvtlib](https://github.com/equinor/pvtlib) / [pyaga8](https://github.com/equinor/pyaga8))
- [ ] MCP server so AI assistants can run these calculations
- [ ] Web calculator

## Contributing and citing

See [CONTRIBUTING.md](CONTRIBUTING.md). If opencustody helps your work, please cite it using [CITATION.cff](CITATION.cff).
