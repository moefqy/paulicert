# Contributing to paulicert

Thank you for your interest in contributing to `paulicert`! We welcome bug reports, documentation improvements, new stabilizer code presets, and quantum channel extensions.

## Philosophy and Scope

Every contribution must respect the core architecture and rules of `paulicert`:

1. **Correctness first**: every channel must be CPTP (`channel.is_cptp()`), every code must
   satisfy the symplectic commutation condition, and every numerical claim in the docs must be
   backed by a test or a reproducible script.
2. **Qiskit-only runtime**: the only runtime dependencies are `qiskit`, `qiskit-aer`, `numpy` and
   `matplotlib`. Use Qiskit 2.x APIs only.
3. **Acyclic module architecture**: `_gf2` -> `codes` -> `{certify, decode}` -> `circuits` ->
   `analysis`, with `noise` depending only on Qiskit and `plotting` depending on `codes` + `noise`
   (`codes` uses a single lazy method import of `circuits.encoding_circuit` for
   `to_encoder_clifford`).
4. **Small API**: the top-level `__all__` stays at 40 names or fewer (enforced by a test).

## Development Setup

```bash
git clone https://github.com/moefqy/paulicert.git
cd paulicert
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Quality Checks

Before opening a pull request, run the full verification suite:

```bash
ruff check .
ruff format --check .
mypy src
pytest --cov=paulicert
```

## Code of Conduct

All participants are expected to follow our [Code of Conduct](CODE_OF_CONDUCT.md).
