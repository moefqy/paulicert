# Changelog

All notable changes to `paulicert` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.1] - 2026-12-02

### Fixed

- Pass simulator seeds directly via `qiskit_aer.primitives.SamplerV2(seed=...)` in
  `method="aer_circuit"` so `qiskit-aer` 0.17.x on Python 3.10 does not pass duplicate
  `seed_simulator` arguments to `AerBackend.run()`.
- Upgrade GitHub Actions workflow steps to Node 24-native `actions/checkout@v5` and
  `actions/setup-python@v6`.

## [0.1.0] - 2026-12-02

### Added

- **Certification (`paulicert.certify`)**:
  - `pauli_exact` (`PauliExactness`): bit-packed polynomial-time $\mathbb{F}_2$ witness-subspace
    certificate deciding when the Pauli twirl approximation (PTA) reproduces diagonal logical
    process-matrix entries and entanglement fidelity ($\mathcal{S} \cap L$, default) or the entire
    logical superoperator ($\mathcal{N}(\mathcal{S}) \cap L$, `full_channel=True`); supports
    per-qubit channels and scales to `[[144, 12, 12]]` in ~25 ms and `[[288, 12, 18]]` in ~0.1 s.
  - `minimal_twirl_set` (`TwirlSet`): single-RREF column-pivot selection of the fewest qubits to
    Pauli-twirl when each coherent set spans at most one Pauli axis, plus exact minimum hitting-set
    branch-and-bound over filtered witness supports for multi-axis and non-group spaces with
    $\dim W \le 20$.
- **Analysis (`paulicert.analysis`)**:
  - `logical_channel` (`LogicalChannel`): exact decoded logical channel as a Qiskit `SuperOp` under
    both true and Pauli-twirled noise ($n \le 10$), with Householder orthogonal-complement
    entanglement infidelity (avoiding catastrophic cancellation at small error rates) and
    normalized Choi trace distance (`LogicalChannel.choi_distance`).
  - `block_logical_error_rate` and `logical_error_rate_per_qubit` supporting uniform and per-qubit
    channel families across four engines (`"pauli_enumeration"`, `"pauli_sampling"`,
    `"exact_channel"`, and Qiskit V2 `SamplerV2`-backed `"aer_circuit"` with classical Pauli-frame
    recovery and batched custom-sampler execution), `PauliTwirlApproximationWarning`,
    `bounded_distance_estimate`, and `pseudo_threshold`.
- **Stabilizer & qLDPC codes (`paulicert.codes`, `paulicert.circuits`)**:
  - `StabilizerCode`, nine presets from `[[3, 1, 1]]` to `[[144, 12, 12]]`, hypergraph-product
    and bivariate-bicycle constructors, local Clifford deformations (`deform_stabilizer_code`),
    Qiskit `PauliList` / `StabilizerState` / `Clifford` interoperability (`from_pauli_list` with
    `qiskit_order` toggle), and physical-order `encoding_circuit` / `syndrome_circuit`.
- **Noise & decoding (`paulicert.noise`, `paulicert.decode`)**:
  - Single-qubit `Kraus` channels built on `qiskit_aer.noise` (`depolarizing`,
    `amplitude_damping`, `phase_damping`, `thermal_relaxation`, `coherent_rotation`) plus exact
    `pauli_channel`, `pauli_twirl`, `ChannelFamily`, and nine named `CHANNEL_FAMILIES`.
  - `StabilizerLUTDecoder` with minimum-weight, homogeneous or per-qubit `(n, 4)`
    most-probable-error (`build_mpe_lut`), and exact coset maximum-likelihood
    (`build_ml_decoder`, $n \le 10$) rules, plus `compute_syndrome` and
    `pauli_string_to_symplectic`.
- **Plotting, notebooks, and benchmarks (`paulicert.plotting`, `examples/`, `benchmarks/`)**:
  - `plot_logical_error_rates`, `plot_pauli_twirl`, `plot_stabilizer_tableau`.
  - Four task-driven executed Jupyter notebooks (`01_check_measure_fix.ipynb`,
    `02_custom_codes_and_hardware_noise.ipynb`, `03_qldpc_and_clifford_deformation.ipynb`,
    `04_why_interference_happens.ipynb`).
  - Gap-vs-$p$ sweep harness and full dataset in `benchmarks/`.
