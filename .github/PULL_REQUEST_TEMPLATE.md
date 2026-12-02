## Summary

<!-- Briefly describe the changes in this pull request and the motivation behind them. -->

## Checklist

- [ ] Adheres to the acyclic module architecture (`_gf2` -> `codes` -> `{certify, decode}` -> `circuits` -> `analysis`; `noise` depends only on Qiskit, `plotting` depends on `codes` + `noise`).
- [ ] Qiskit-only runtime dependencies (`qiskit`, `qiskit-aer`, `numpy`, `matplotlib`) and Qiskit 2.x APIs only.
- [ ] Public API stays small (`len(paulicert.__all__) <= 40`).
- [ ] New channels are verified CPTP (`channel.is_cptp()`); new stabilizer codes commute and report the right `[[n, k, d]]`.
- [ ] `ruff check .`, `ruff format --check .`, `mypy src`, and `pytest --cov=paulicert` all pass.
