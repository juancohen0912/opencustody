<div align="center">

# opencustody

**Cálculos de transferencia de custodia de hidrocarburos líquidos, en código abierto**

Corrección de volumen (CTL/CPL) · calibración con probador · tiquetes · balances de incertidumbre GUM + Monte Carlo

[English](README.md) · [Metodología](docs/methodology.md) · [Validación](validation/README.md) · [Seguridad](SECURITY.md) · [Privacidad](PRIVACY.md)

</div>

---

Cada barril que cambia de dueño se corrige por temperatura y presión, se multiplica por un factor de medidor y, cada vez más, se reporta con su incertidumbre. El software que hace esto casi siempre es cerrado, se licencia por usuario o vive dentro de un computador de flujo. **opencustody** reúne toda la cadena en un paquete de Python transparente y probado:

| | Qué incluye |
|---|---|
| **Líquidos** | CTL, CPL, CTPL y Fp según la generación 2004 del procedimiento de corrección de volumen: crudos, refinados (selección automática de grupo), lubricantes y aplicaciones especiales; bases de 60 °F y 15 °C; densidad base desde densidad observada |
| **Calibración (proving)** | Probadores de tubería y de bajo volumen: CTS, CPS, CCF, factor de medidor por *promedio de datos* o *promedio de factores*, repetibilidad, K-factor compuesto |
| **Tiquetes** | IV → GSV → NSV con S&W y perfiles de redondeo configurables |
| **Incertidumbre** | Ley de propagación GUM con sensibilidades numéricas, correlaciones y Welch–Satterthwaite; Monte Carlo adaptativo (GUM-S1) con validación automática del resultado GUM |
| **Plantillas** | Balances listos para medidores de turbina/ultrasónicos con MF, calibración con probador, Coriolis y tanques atmosféricos, usando **las mismas** ecuaciones CTL/CPL de los tiquetes |
| **Reportes** | HTML autocontenido (sin recursos externos), Markdown y JSON |

<p align="center"><img src="docs/img/meter_budget.png" width="640" alt="Balance de incertidumbre de una unidad LACT: aporte de cada entrada a la varianza"></p>

## Instalación

```bash
pip install "opencustody[report]"      # cuando esté publicado en PyPI
# o desde el código fuente
git clone https://github.com/juancohen0912/opencustody && cd opencustody
pip install -e ".[dev]"
```

## Recorrido rápido

```python
from opencustody import compute_ctpl_api, Prover, ProvingRun, prove_meter, dynamic_ticket

# 1. Corrección de volumen: crudo de 30 API a 100 °F y 500 psig
f = compute_ctpl_api(30.0, 100.0, 500.0, "crude")
print(f.ctl, f.cpl, f.ctpl)                # 0.9821 1.00264 0.98469

# 2. Factor de medidor con cinco corridas de calibración
prover = Prover(base_volume=10.0, inside_diameter=11.938, wall_thickness=0.406)
runs = [ProvingRun(9975, 85.02, 120, 85.3, 125), ProvingRun(9976, 85.05, 120, 85.3, 125),
        ProvingRun(9974, 84.98, 120, 85.3, 125), ProvingRun(9976, 85.01, 120, 85.3, 125),
        ProvingRun(9975, 85.00, 120, 85.3, 125)]
p = prove_meter(prover, runs, nominal_k_factor=1000, density60_kgm3=860)
print(p.meter_factor, f"{p.repeatability_pct:.3f} %", p.repeatability_ok)   # 1.0032 0.020 % True

# 3. Volumen neto estándar del lote
t = dynamic_ticket(meter_factor=p.meter_factor, density60_kgm3=860, temperature_f=85.3,
                   pressure_psig=125, sw_percent=0.35, indicated_volume=10250.75)
print(t.net_standard_volume)               # bbl
```

### Balance de incertidumbre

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
gum = model.gum()                 # balance, u_c, v_eff, k, U
mc = model.monte_carlo(seed=1)    # Monte Carlo adaptativo (GUM-S1)
open("balance.html", "w").write(to_html(model, gum, mc))
```

El reporte muestra qué entradas dominan y si Monte Carlo confirma el intervalo GUM. Si no lo confirma (por ejemplo, cuando domina un término rectangular de S&W), reporta el intervalo de Monte Carlo.

## Línea de comandos

```bash
opencustody ctpl --api 30 --temp-f 100 --psig 500
opencustody ticket --iv 10250.75 --mf 1.0025 --api 33 --temp-f 85.3 --psig 125 --sw 0.35
opencustody prove examples/proving.json
opencustody uncertainty examples/uncertainty_meter.json --html balance.html
```

Los archivos de configuración son JSON plano (ver [`examples/`](examples)); nada de su contenido se ejecuta.

## Estado de validación

| Verificación | Estado |
|---|---|
| Condiciones base dan CTL = CPL = 1,00000 en todos los grupos | ✅ prueba automática |
| Temperatura base ITS-90 → IPTS-68 (60,0068749 °F) | ✅ prueba automática |
| Ida y vuelta densidad observada ↔ base | ✅ prueba automática |
| Comportamiento físico (CTL/CPL monótonos, crudos pesados se expanden menos) | ✅ pruebas automáticas |
| El proving recupera un factor de medidor conocido | ✅ prueba automática |
| GUM vs resultados analíticos, Welch–Satterthwaite, correlaciones, Monte Carlo | ✅ pruebas automáticas |
| **Ejemplos resueltos publicados en las normas** | ⏳ **cárgalos en [`validation/reference_cases.csv`](validation)** y corre `pytest` y `python scripts/validate.py` |

El texto, las tablas y los ejemplos de las normas tienen derechos de autor y **no** se distribuyen aquí. Si tienes una copia con licencia, cargar sus casos de ejemplo completa la última fila y deja la comparación dentro de la integración continua.

## Perfiles de redondeo

Las normas fijan los decimales de cada paso para que implementaciones independientes coincidan. Como cambian entre ediciones, aquí son **datos, no código**:

```python
from opencustody.rounding import PROVING_PROVISIONAL
mi_perfil = PROVING_PROVISIONAL.with_(name="contrato-2026", ccf=5)
```

Los perfiles incluidos están marcados como *provisionales*: verifica cada campo contra la edición que cite tu contrato.

## Aviso

opencustody se entrega "tal cual" (licencia MIT). **No** está certificado por ningún organismo de normalización ni regulador, y no reemplaza las normas. Antes de usar cualquier resultado comercialmente, valídalo contra los ejemplos oficiales de la edición exigida por tu contrato o regulador y contra tus sistemas certificados. Los nombres de normas se usan solo para describir los cálculos implementados.

## Contribuir y citar

Ver [CONTRIBUTING.md](CONTRIBUTING.md). Si opencustody te sirve, cítalo con [CITATION.cff](CITATION.cff).
