"""Quick tour of opencustody (synthetic data)."""

from opencustody import Prover, ProvingRun, compute_ctpl_api, dynamic_ticket, prove_meter
from opencustody.uncertainty import Input, meter_nsv, to_markdown

# 1. Volume correction
f = compute_ctpl_api(30.0, 100.0, 500.0, "crude")
print("CTL", f.ctl, "CPL", f.cpl, "CTPL", f.ctpl)

# 2. Proving
prover = Prover(base_volume=10.0, inside_diameter=11.938, wall_thickness=0.406)
runs = [
    ProvingRun(9975, 85.02, 120, 85.3, 125),
    ProvingRun(9976, 85.05, 120, 85.3, 125),
    ProvingRun(9974, 84.98, 120, 85.3, 125),
    ProvingRun(9976, 85.01, 120, 85.3, 125),
    ProvingRun(9975, 85.00, 120, 85.3, 125),
]
p = prove_meter(prover, runs, nominal_k_factor=1000, density60_kgm3=860)
print("MF", p.meter_factor, f"repeatability {p.repeatability_pct:.3f} %", "OK" if p.repeatability_ok else "FAIL")

# 3. Ticket
t = dynamic_ticket(meter_factor=p.meter_factor, density60_kgm3=860, temperature_f=85.3,
                   pressure_psig=125, sw_percent=0.35, indicated_volume=10250.75)
print("NSV", t.net_standard_volume, "bbl")

# 4. Uncertainty
model = meter_nsv(
    IV=Input.rectangular("IV", 10250.75, 0.005, unit="bbl"),
    MF=Input.from_expanded("MF", p.meter_factor, 0.00027, k=2),
    rho60=Input.from_expanded("rho60", 860.0, 1.0, unit="kg/m3"),
    T=Input.from_expanded("T", 85.3, 0.5, unit="degF"),
    P=Input.from_expanded("P", 125.0, 4.0, unit="psig"),
    SW=Input.rectangular("SW", 0.35, 0.05, unit="%"),
)
g = model.gum()
mc = model.monte_carlo(seed=1)
print(to_markdown(g, mc))
