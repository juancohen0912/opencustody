# Contributing

Thank you for helping make custody-transfer calculations open and verifiable.

## Ground rules

1. **Never commit copyrighted text, tables or worked examples from standards** (API, ASTM, ISO, IP, OIML, etc.). Implement from your licensed copy, cite the section number in a comment, and keep official example values in your local `validation/reference_cases.csv` unless the publisher's licence allows redistribution.
2. **Never commit real operational data** from an employer or client. Use synthetic data.
3. **Every calculation change needs a test**: a physical property (monotonicity, base conditions, round trips) or a comparison against an independent source you describe in the PR.
4. Rounding rules belong in a `RoundingProfile`, not in calculation code.

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check src tests
```

## Pull requests

- One topic per PR, with a short description of the engineering reasoning.
- State which edition of a standard the change follows.
- Update `CHANGELOG.md`.

## Good first contributions

- Adding independent comparison cases (flow-computer outputs, published papers) to `validation/`.
- Translations of the documentation.
- New uncertainty templates (gas ultrasonic meters, orifice plates, LACT units with automatic samplers).
