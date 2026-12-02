"""Physical-order encoding and syndrome-extraction circuit tests."""

from __future__ import annotations

import numpy as np
import pytest
from qiskit import transpile
from qiskit.quantum_info import Clifford, Pauli, Statevector
from qiskit_aer import AerSimulator

from paulicert import encoding_circuit, get_preset_code, syndrome_circuit
from paulicert.circuits import _independent_generators

SMALL_PRESETS = [
    "3-1-1-bitflip",
    "5-1-3-perfect",
    "7-1-3-steane",
    "8-3-3-gottesman",
    "9-1-3-shor",
]


# Compute real Pauli expectation values of `code_state` for each label in `labels`.
def _expectations(code_state: Statevector, labels: list[str]) -> np.ndarray:
    return np.array([float(np.real(code_state.expectation_value(Pauli(lbl)))) for lbl in labels])


# The physical-order encoder must prepare |0_L>: +1 on every generator and logical Z.
@pytest.mark.parametrize("preset", SMALL_PRESETS)
def test_encoding_circuit_prepares_logical_zero(preset: str) -> None:
    code = get_preset_code(preset)
    sv = Statevector(encoding_circuit(code))
    assert np.allclose(_expectations(sv, code.to_pauli_list().to_labels()), 1.0, atol=1e-9)
    assert np.allclose(_expectations(sv, code.logical_z_paulis().to_labels()), 1.0, atol=1e-9)
    assert np.allclose(_expectations(sv, code.logical_x_paulis().to_labels()), 0.0, atol=1e-9)
    assert isinstance(code.to_encoder_clifford(), Clifford)


# Encoding X|0> on an input qubit must give the logical X-bar eigen-flip of Z-bar.
def test_encoder_maps_input_x_to_logical_x() -> None:
    code = get_preset_code("9-1-3-shor")
    enc = encoding_circuit(code)
    qc = enc.copy_empty_like()
    qc.x(enc.metadata["logical_inputs"][0])
    qc.compose(enc, inplace=True)
    sv = Statevector(qc)
    assert np.allclose(_expectations(sv, code.logical_z_paulis().to_labels()), -1.0, atol=1e-9)


# Every single-qubit Pauli error must produce the syndrome predicted by the check matrices.
@pytest.mark.parametrize("preset", ["5-1-3-perfect", "7-1-3-steane", "8-3-3-gottesman"])
def test_syndrome_circuit_matches_check_matrices(preset: str) -> None:
    code = get_preset_code(preset)
    gens = _independent_generators(code)
    n, r = code.n, gens.shape[0]
    sim = AerSimulator(method="stabilizer")
    circuits, expected = [], []
    for q in range(n):
        for p in "XYZ":
            qc = syndrome_circuit(code).copy_empty_like()
            qc.compose(encoding_circuit(code), qubits=range(n), inplace=True)
            getattr(qc, p.lower())(q)
            qc.compose(syndrome_circuit(code), inplace=True)
            circuits.append(qc)
            ex, ez = int(p in "XY"), int(p in "YZ")
            expected.append(
                "".join(str((gens[i, n + q] * ex + gens[i, q] * ez) % 2) for i in range(r))
            )
    result = sim.run(transpile(circuits, sim), shots=1, seed_simulator=1).result()
    for i, exp in enumerate(expected):
        (key,) = result.get_counts(i).keys()
        assert key[::-1] == exp


# Trivial r=0 stabilizer code (all-identity generator) builds a 0-ancilla syndrome circuit cleanly.
def test_syndrome_circuit_handles_trivial_zero_rank_code() -> None:
    from paulicert import from_pauli_list

    c_r0 = from_pauli_list(["II"])
    syn = syndrome_circuit(c_r0)
    assert syn.num_qubits == 2 and syn.num_clbits == 0
