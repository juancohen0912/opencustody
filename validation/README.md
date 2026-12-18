# Validation against the standards' worked examples

The standards' worked examples are copyrighted, so they are not distributed with opencustody. If you hold a licensed copy you can still make them part of the automated tests on your machine (or in a private fork).

1. Open `reference_cases.csv` and add one row per example case:

   | column | meaning |
   |---|---|
   | `case_id` | short unique id, e.g. `crude-01` |
   | `source` | where the case comes from (standard, edition, table/example number) |
   | `commodity` | `crude`, `refined`, `gasoline`, `transition`, `jet`, `fuel_oil`, `lube` or `special` |
   | `density60_kgm3` | base density at 60 °F |
   | `temperature_f`, `pressure_psig` | conditions |
   | `alpha60` | only for `special` |
   | `expected_ctl`, `expected_cpl`, `expected_ctpl` | published results (leave empty to skip a field) |

2. Run `pytest tests/test_reference_cases.py -v`: every factor must match **exactly** after rounding with the `CTPL_2004` profile.
3. Run `python scripts/validate.py` to print a Markdown table you can paste into a report or issue.

If a case fails, check the rounding profile first (input discrimination, output decimals, chain rounding), then open an issue with the inputs (not the copyrighted text).

Independent comparisons that *can* be shared publicly are also very welcome: outputs of your flow computer or of commercial software for the same inputs, or values from openly licensed publications.
