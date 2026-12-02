# paulicert

[![CI](https://github.com/moefqy/paulicert/actions/workflows/ci.yml/badge.svg)](https://github.com/moefqy/paulicert/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/paulicert.svg)](https://pypi.org/project/paulicert/)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Qiskit 2.x](https://img.shields.io/badge/Qiskit-2.x-6929C4.svg)](https://qiskit.org/)

## Introduction

**Can you trust a Pauli-noise simulation of your quantum error-correcting code?**

Large-scale QEC simulations model noise as random Pauli errors (`X`, `Y`, `Z` flips) so stabilizer
tableaux run in polynomial time. Physical qubits, however, also suffer **coherent** and non-unital
processes — such as gate over-rotations `R_X(θ) = exp(-iθX/2)` and `T1` relaxation — which
stabilizer simulators approximate via the **Pauli Twirl Approximation (PTA)**, replacing `R_X(θ)`
with a stochastic `X` flip of probability `p = sin²(θ/2)`. `paulicert` certifies when that Pauli
replacement is exact, quantifies the exact logical-channel discrepancy when it fails, and finds
the minimum subset of qubits to Pauli-twirl — alongside local Clifford deformations that rotate
stabilizer checks away from coherent noise. Built on Qiskit 2.x and Qiskit Aer.

## The problem in one table

Steane [[7, 1, 3]] code. Every qubit gets a small coherent X over-rotation, followed by one round
of perfect syndrome measurement and look-up-table correction:

| Physical error p | Pauli model | True coherent channel | Steane + twirl 3 qubits | Better than bare qubit? (Pauli / True / Twirl 3) |
| --- | --- | --- | --- | --- |
| 1.0% | 0.20% | 0.59% | 0.20% | yes / yes / yes |
| 1.5% | 0.44% | 1.28% | 0.44% | yes / yes / yes |
| **2.0%** | 0.76% | **2.19%** | **0.76%** | yes / **no** / **yes (2.6×)** |
| 3.0% | 1.64% | 4.60% | 1.64% | yes / **no** / **yes** |
| 5.0% | 4.15% | 11.06% | 4.15% | yes / **no** / **yes** |

The Pauli model puts the break-even point (logical = physical error) at **6.5%**; the true
value is **1.8%**. At p = 2.0%, untwirled Steane (2.19%) is worse than a bare qubit (2.00%) —
yet physically twirling just **3 of the 7 qubits** `(0, 1, 2)` breaks the interference and drops
the real error to **0.76%**. Reproduce with
[`examples/01_check_measure_fix.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/01_check_measure_fix.ipynb).

![Steane code break-even shift under coherent X over-rotation](https://raw.githubusercontent.com/moefqy/paulicert/main/benchmarks/figures/steane_break_even.png)

## Install

```bash
pip install paulicert
```

Or install from source:

```bash
git clone https://github.com/moefqy/paulicert.git
cd paulicert
pip install -e .
```

Runtime dependencies: `qiskit`, `qiskit-aer`, `numpy`, `matplotlib`.

## Quickstart

```python
import paulicert as pc

steane = pc.get_preset_code("7-1-3-steane")
noise = pc.CHANNEL_FAMILIES["coherent_x"](0.01)  # small coherent X over-rotation

# 1. Certificate: a "witness" is a stabilizer (or normalizer element when full_channel=True)
#    along which coherent error amplitudes can interfere. Zero witnesses => PTA is guaranteed exact.
cert = pc.pauli_exact(steane, noise)
print(f"exact={cert.exact} | witnesses={cert.num_witnesses} | min_weight={cert.min_witness_weight}")
# exact=False | witnesses=7 | min_weight=4

# 2. Exact decoded logical channel (Qiskit SuperOp) under true vs. twirled noise.
lc = pc.logical_channel(steane, noise)
print(
    f"true={lc.infidelity:.4e} | PTA={lc.twirled_infidelity:.4e} | gap={lc.gap:.4f} | D_Choi={lc.choi_distance:.2e}"
)
# true=5.8784e-03 | PTA=2.0041e-03 | gap=2.9332 | D_Choi=1.28e-02

# 3. Which qubits must be twirled to make the Pauli model exact? (minimal: 3 qubits)
ts = pc.minimal_twirl_set(steane, noise)
print(
    f"Qubits to twirl: {ts.qubits} ({len(ts.qubits)}/{steane.n} qubits, provably_minimal={ts.provably_minimal})"
)
# Qubits to twirl: (0, 1, 2) (3/7 qubits, provably_minimal=True)

# 4. Logical error rate sweeps: fast Pauli engine (warns here), exact channel, or Qiskit SamplerV2.
rates = pc.block_logical_error_rate(steane, "coherent_x", [1e-3, 1e-2])
exact = pc.block_logical_error_rate(steane, "coherent_x", [1e-3, 1e-2], method="exact_channel")
full = pc.block_logical_error_rate(steane, "coherent_x", [1e-2], method="aer_circuit", shots=8000)
```

See the four executed, task-driven Jupyter notebooks in `examples/`:
- [`examples/01_check_measure_fix.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/01_check_measure_fix.ipynb) — 5-minute quickstart: check with `pauli_exact` (diagonal & `full_channel=True`), measure exact `gap` & `choi_distance`, fix with `minimal_twirl_set` (3/7 qubits on Steane), and see `PauliTwirlApproximationWarning` + `aer_circuit` in action.
- [`examples/02_custom_codes_and_hardware_noise.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/02_custom_codes_and_hardware_noise.ipynb) — bring your own stabilizers (`[[9, 1, 3]]` rotated surface vs. XZZX), plug in per-qubit `T1/T2` `thermal_relaxation` and composite Qiskit `Kraus` noise, compare decoders (`min_weight`, `mpe`, `ml`), and export Qiskit circuits.
- [`examples/03_qldpc_and_clifford_deformation.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/03_qldpc_and_clifford_deformation.ipynb) — scale certification to large HGP and bivariate bicycle qLDPC codes (`[[37]]` to `[[360]]`), slash twirling overhead via XZZX deformation (`174/360 → 4/360`), and certify inhomogeneous noise on `[[144, 12, 12]]` (`3/144`).
- [`examples/04_why_interference_happens.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/04_why_interference_happens.ipynb) — under-the-hood statevector walkthrough: enumerates all 7 Steane Z-syndromes and colliding weight-2 X errors, verifies exact 8-configuration Pauli-twirl sign cancellation on qubits `(0, 1, 2)`, and contrasts with `[[5, 1, 3]]` (zero pure-X syndrome collisions).

## Why: amplitudes add, probabilities don't

The Steane stabilizers, written in textbook order (qubit 0 on the left):

```
g1 = XIIXIXX   g4 = ZIIZIZZ
g2 = IXIXXIX   g5 = IZIZZIZ
g3 = IIXIXXX   g6 = IIZIZZZ        logical X̄ = IIIXXXI
```

> **Qubit ordering:** Prose tables above place qubit `0` on the left (`XIIXIXX`). `pc.from_pauli_list` defaults to Qiskit's right-to-left label order; pass `qiskit_order=False` when supplying left-to-right textbook strings.

Take one syndrome, `000110`. The decoder reads it as "X on qubit 3" and applies `IIIXIII`.
Three different two-qubit errors also produce this syndrome:

| Actual error | After correction | Effect on the encoded qubit |
| --- | --- | --- |
| `IIIXIII` | `IIIIIII` | none ✅ |
| `XXIIIII` | `XXIXIII` = X̄ · g1g2 | logical X̄ ❌ |
| `IIXIIIX` | `IIXXIIX` = X̄ · g3 | logical X̄ ❌ |
| `IIIIXXI` | `IIIXXXI` = X̄ | logical X̄ ❌ |

The three failures differ only by stabilizers, so they act identically on the code: they all
apply X̄.

- **Pauli model.** They are three separate random events of probability p² each, so the
  probabilities add: 3p². Summed over the 7 syndromes this gives **21 p²**.
- **Coherent noise.** They are three branches of one superposition, each with amplitude −p, and
  they end in the same state. The amplitudes add *before* squaring: |3p|² = 9p². Summed over
  the 7 syndromes this gives **63 p²**.

At leading order in `p`, constructive interference across stabilizer-equivalent failure paths
triples the logical infidelity (`63p²` vs. `21p²`; verify all 7 Steane syndromes and the 8-run
selective-twirling sign cancellation live in [`examples/04_why_interference_happens.ipynb`](https://github.com/moefqy/paulicert/blob/main/examples/04_why_interference_happens.ipynb)).

**The [[5, 1, 3]] code is immune to this fidelity bias under the same noise.** Coherent X noise only
produces X-type errors. For two of their branches to merge inside a stabilizer coset, they would
have to differ by a stabilizer made only of X's. Steane has 7 such stabilizers; the 5-qubit code
(`XZZXI`, …) has none. So its Pauli model reproduces the exact entanglement fidelity (`gap = 1.0`).
To certify **full superoperator identity** (`Λ = Λ_PTA`, zero residual logical coherence,
`choi_distance = 0`) — essential across `M` repeated QEC cycles, where a residual `O(θ^d)` logical
rotation would otherwise accumulate coherently as `M²` instead of `M` — pass `full_channel=True`;
on `[[5, 1, 3]]`, that flags the weight-5 logical X̄ (`XXXXX`) and finds the single qubit whose
twirling eliminates it.

## What paulicert does

| Question | Function | Steane, coherent X |
| --- | --- | --- |
| Is the Pauli model guaranteed exact for fidelity (`S ∩ L`) or the full logical channel (`full_channel=True`, `N(S) ∩ L`)? | `pauli_exact` | no; 7 stabilizer witnesses |
| How wrong is it, exactly (`gap` and `choi_distance`)? | `logical_channel` (n ≤ 10) | true / Pauli = 2.93 at p = 1% |
| Which qubits must be twirled (e.g. by randomized compiling) to make it exact? | `minimal_twirl_set` | 3 of 7 qubits, provably minimal |
| What are the logical error rates over a sweep, Pauli or full channel? | `block_logical_error_rate` | Pauli engine warns; `method="exact_channel"` or `"aer_circuit"` (`SamplerV2`) evaluates the full channel |

The certificate uses bit-packed GF(2) linear algebra, so it scales directly to large and
non-CSS codes:
- On the `[[9, 1, 3]]` rotated surface code, XZZX Clifford deformation eliminates all 15 single-axis
  witnesses and collapses the coherent `Z` and `X` gap from **2.73×** to **1.00000** (0 twirled qubits).
- On Bravyi et al.'s non-preset `[[108, 8, 10]]`, `[[288, 12, 18]]`, and `[[360, 12, ≤24]]` bivariate bicycle qLDPC codes,
  non-CSS XZZX deformation collapses the minimal twirl set from **50/108 → 2/108**,
  **138/288 → 20/288**, and **174/360 → 4/360** (~0.1 s for `[[288, 12, 18]]`).

Full API documentation, benchmarks (980 exact sweep evaluations), and worked derivations are hosted
at **[paulicert.moefqy.com](https://paulicert.moefqy.com)**; repository-level notes and benchmark
scripts live in [benchmarks/](https://github.com/moefqy/paulicert/tree/main/benchmarks), [docs/architecture.md](https://github.com/moefqy/paulicert/blob/main/docs/architecture.md),
[docs/theory.md](https://github.com/moefqy/paulicert/blob/main/docs/theory.md), and [docs/related-work.md](https://github.com/moefqy/paulicert/blob/main/docs/related-work.md).

## What is in the box

| Module | Contents |
| --- | --- |
| `paulicert.codes` | `StabilizerCode` (GF(2)/GF(4) input, standard form, logicals, exact distance for n ≤ 18), presets (`[[3, 1, 1]]`, `[[5, 1, 3]]`, Steane, `[[8, 3, 3]]`, Shor, HGP `[[58, 16, 3]]`, bivariate bicycle `[[72, 12, 6]]`, `[[90, 8, 10]]`, `[[144, 12, 12]]`), hypergraph-product and bivariate-bicycle constructors, local-Clifford deformation, Qiskit `PauliList` / `StabilizerState` / `Clifford` interop |
| `paulicert.noise` | Single-qubit channels as Qiskit `Kraus`, built from `qiskit_aer.noise`: `pauli_channel`, `depolarizing`, `amplitude_damping`, `phase_damping`, `thermal_relaxation`, `coherent_rotation`; `pauli_twirl`; `ChannelFamily` and named families in `CHANNEL_FAMILIES` |
| `paulicert.decode` | `StabilizerLUTDecoder` with three rules: minimum weight, most probable error (`build_mpe_lut`), and exact coset maximum likelihood (`build_ml_decoder`, n ≤ 10); `compute_syndrome`, `pauli_string_to_symplectic` |
| `paulicert.certify` | `pauli_exact` (`PauliExactness`): certificate (with witnesses) for diagonal fidelity exactness (`S ∩ L`) or full superoperator identity (`full_channel=True`, `N(S) ∩ L`); `minimal_twirl_set` (`TwirlSet`): smallest qubit subset eliminating all algebraic witnesses (provably minimal for single-axis coherence and small witness spaces). Bit-packed GF(2) linear algebra, scales to Bravyi et al.'s `[[144, 12, 12]]` (~25 ms) and `[[288, 12, 18]]` (~0.1 s); per-qubit channels supported |
| `paulicert.analysis` | `logical_channel` (`LogicalChannel`: exact decoded logical channel as a Qiskit `SuperOp`, true vs. twirled, `gap` and `choi_distance`, n ≤ 10); `block_logical_error_rate`, `logical_error_rate_per_qubit` (uniform or per-qubit channel families; engines: `pauli_enumeration`, `pauli_sampling`, `exact_channel`, `aer_circuit` via Qiskit `SamplerV2`); `PauliTwirlApproximationWarning`; `bounded_distance_estimate`, `pseudo_threshold` |
| `paulicert.circuits` | `encoding_circuit`, `syndrome_circuit` (physical qubit order) |
| `paulicert.plotting` | `plot_logical_error_rates`, `plot_pauli_twirl`, `plot_stabilizer_tableau` |

## Scope and limitations (read before citing numbers)

- **Algorithmic tool, established physics.** Coherent-error interference in stabilizer decoding is
  well established (Gutiérrez et al., 2016; Beale et al., 2018; Iverson & Preskill, 2020).
  `paulicert` operationalizes that theory into a polynomial-time GF(2) witness solver,
  minimal partial-twirling selector, and exact Qiskit logical-channel evaluator.
- **Distance suppresses logical rotations, not low-weight check interference.** Off-diagonal
  logical coherence scales as `O(θ^d)` and decays exponentially with code distance `d` (Beale et al.,
  PRL 2018; Iverson & Preskill, NJP 2020). Diagonal infidelity bias (`gap != 1`), however, is
  governed by minimum witness weight: it is sharpest in small near-term codes (`[[5, 1, 3]]`,
  Steane, `d = 3` surface) and persists in large CSS/qLDPC families whenever constant-weight
  checks align with a coherent error axis.
- **Independent single-qubit code-capacity model only.** Noise acts independently once per data
  qubit (`⊗_q ℰ_q`); syndrome extraction is ideal; one round of correction. Correlated multi-qubit
  coherent noise (such as two-qubit `ZZ` crosstalk during entangling gates), circuit-level noise,
  and measurement errors are outside v0.1.
- **Small codes for logical error rates.** The built-in decoders are look-up tables, so
  simulations need r ≤ 16 stabilizer generators; `pauli_enumeration`, `exact_channel`, `logical_channel`, and the ML decoder need n ≤ 10;
  `aer_circuit` uses Qiskit `SamplerV2` with Pauli-frame post-processing and is limited to n + k ≤ 24 qubits. The certificate
  tools (`pauli_exact`, `minimal_twirl_set`) scale to the large qLDPC presets.
- **The certificate is sufficient, not necessary.** Witnesses permit a gap but do not force one
  (Steane under amplitude damping: 7 witnesses, gap 1.00002).
- **When certification is nontrivial.** For undeformed CSS codes under uniform single-axis coherence,
  the witness subspace reduces to the Z-type (or X-type) stabilizer row space; `paulicert` targets
  regimes that resist inspection: non-CSS codes, Clifford-deformed qLDPC codes (e.g., XZZX),
  multi-axis coherence, and inhomogeneous per-qubit calibration noise.
- **Block logical error rate** is 1 − F_e of the decoded logical channel (the probability of
  any logical error for Pauli noise). The Aer engine estimates the same quantity with a Bell-pair
  reference, so all engines are directly comparable.
- `bounded_distance_estimate` is P(more than t errors), an upper bound for decoders that correct
  all errors of weight ≤ t; it is not a prediction of the logical error rate.
- **Cross-validated against published benchmarks.** `tests/test_literature_benchmarks.py` checks
  `paulicert` to machine precision against exact analytical formulas and tables from Geller & Zhou
  (2013), Gutiérrez et al. (2016), Greenbaum & Dutton (2017), Beale et al. (2018), Iverson &
  Preskill (2020), Rahn–Doherty–Mabuchi (2002), Tillich & Zémor (2014), Bonilla Ataides et al.
  (2021), Iyer & Poulin (2015), and Bravyi et al. (2024), plus zero-shared-code density-matrix
  verification and randomized CPTP fuzzing.

## Related work

- [Stim](https://github.com/quantumlib/Stim): the standard fast stabilizer/Pauli-noise simulator.
  It is far faster for Pauli noise; `paulicert` is about the cases where Pauli noise is not the
  whole story, and stays inside the Qiskit stack.
- [qiskit-qec](https://github.com/qiskit-community/qiskit-qec): Qiskit's QEC framework, archived
  in 2025.
- [MQT QECC](https://github.com/munich-quantum-toolkit/qecc) and
  [Deltakit](https://github.com/Deltakit/deltakit): QEC code/decoder tooling.
- [chflow](https://github.com/paviudes/chflow): studies of logical channels under non-Pauli noise.
- Theory on coherent noise in QEC, randomized compiling, and Clifford-tailored codes includes
  Greenbaum & Dutton (2017), Beale et al. (PRL 2018), Tuckett, Bartlett & Flammia (PRL 2018),
  Debroy, Li, Newman & Brown (PRL 2018), Iverson & Preskill (NJP 2020), Ouyang (npj QI 2021),
  Hashim et al. (PRX 2021), Bonilla Ataides et al. (Nat. Commun. 2021), and Dua et al. (Nat. Commun. 2024). See
  [docs/related-work.md](https://github.com/moefqy/paulicert/blob/main/docs/related-work.md) and [docs/theory.md](https://github.com/moefqy/paulicert/blob/main/docs/theory.md) for a detailed
  comparison.

## Development

```bash
pip install -e ".[dev]"
pytest -q
ruff check . && ruff format --check . && mypy src
```

## Contact

For any inquiries or feedback, you can reach me at moefqy@rocketmail.com.
