"""Noise channels (Qiskit Aer wrappers) and the Pauli twirl."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit.quantum_info import Chi, Operator, average_gate_fidelity

from paulicert import (
    CHANNEL_FAMILIES,
    amplitude_damping,
    coherent_rotation,
    depolarizing,
    pauli_channel,
    pauli_twirl,
    phase_damping,
    thermal_relaxation,
)


# Every built-in channel family must produce a valid single-qubit CPTP channel across [0, 1].
@pytest.mark.parametrize("name", sorted(CHANNEL_FAMILIES))
@pytest.mark.parametrize("p", [0.0, 0.1, 0.5, 1.0])
def test_families_are_cptp(name: str, p: float) -> None:
    ch = CHANNEL_FAMILIES[name](p)
    assert ch.is_cptp(atol=1e-9)
    assert ch.num_qubits == 1


# Verify closed-form Pauli-twirl diagonals across depolarizing, damping, and coherent channels.
@pytest.mark.parametrize(
    ("ch", "expected"),
    [
        (depolarizing(0.03), (0.97, 0.01, 0.01, 0.01)),
        (pauli_channel(0.01, 0.02, 0.03), (0.94, 0.01, 0.02, 0.03)),
        (amplitude_damping(0.2), (0.25 * (1 + math.sqrt(0.8)) ** 2, 0.05, 0.05, None)),
        (phase_damping(0.36), (0.9, 0.0, 0.0, 0.1)),  # p_Z = (1 - sqrt(1 - lam)) / 2
        (coherent_rotation("X", 2 * math.asin(math.sqrt(0.01))), (0.99, 0.01, 0.0, 0.0)),
    ],
)
def test_pauli_twirl_values(ch: object, expected: tuple[float | None, ...]) -> None:
    got = pauli_twirl(ch)  # type: ignore[arg-type]
    assert math.isclose(sum(got), 1.0, abs_tol=1e-12)
    for g, e in zip(got, expected, strict=True):
        if e is not None:
            assert math.isclose(g, e, abs_tol=1e-12)


# Phase damping has a diagonal chi matrix, whereas amplitude damping and rotations do not.
def test_phase_damping_is_a_pauli_channel_but_amplitude_damping_is_not() -> None:
    # Return the largest off-diagonal chi-matrix magnitude of `ch`.
    def off_diag(ch: object) -> float:
        chi = np.asarray(Chi(ch).data)  # type: ignore[arg-type]
        return float(np.abs(chi - np.diag(np.diag(chi))).max())

    assert off_diag(phase_damping(0.3)) < 1e-12
    assert off_diag(amplitude_damping(0.3)) > 1e-3
    assert off_diag(coherent_rotation("Z", 0.2)) > 1e-3


# Average gate fidelity of the total-error-p depolarizing channel equals 1 - 2p/3.
def test_depolarizing_matches_textbook_fidelity() -> None:
    assert math.isclose(average_gate_fidelity(depolarizing(0.3)), 1 - 0.2, abs_tol=1e-12)


# Coherent Pauli-axis rotations must have a single unitary Kraus operator.
def test_coherent_rotation_is_unitary() -> None:
    ch = coherent_rotation("Y", 0.7)
    assert len(ch.data) == 1
    assert Operator(ch.data[0]).is_unitary()


# Validate T1/T2 thermal relaxation twirl values, parameter bounds, and CPTP enforcement.
def test_thermal_relaxation_and_validation() -> None:
    _pi, px, py, pz = pauli_twirl(thermal_relaxation(100.0, 80.0, 1.0))
    assert math.isclose(px, py, abs_tol=1e-12) and pz > px > 0
    with pytest.raises(ValueError, match="2 \\* t1"):
        thermal_relaxation(10.0, 30.0, 1.0)
    for bad in (-0.1, 1.1, float("nan")):
        with pytest.raises(ValueError):
            amplitude_damping(bad)
    with pytest.raises(ValueError, match="<= 1"):
        pauli_channel(0.5, 0.4, 0.3)
    with pytest.raises(ValueError, match="axis"):
        coherent_rotation("W", 0.1)
    for bad_theta in (float("nan"), float("inf"), float("-inf"), True, np.bool_(True)):
        with pytest.raises(ValueError, match="finite"):
            coherent_rotation("X", bad_theta)  # type: ignore[arg-type]
    for bad_val in (float("nan"), float("inf"), float("-inf"), True, np.bool_(False)):
        with pytest.raises(ValueError, match="finite"):
            thermal_relaxation(bad_val, 50.0, 1.0)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="finite"):
            thermal_relaxation(50.0, bad_val, 1.0)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="finite"):
            thermal_relaxation(50.0, 40.0, bad_val)  # type: ignore[arg-type]
    for bad_p in (True, np.bool_(True), np.bool_(False)):
        with pytest.raises(ValueError):
            depolarizing(bad_p)  # type: ignore[arg-type]
    # Non-CPTP / trace-decreasing channels must raise ValueError instead of silently renormalizing
    from qiskit.quantum_info import Kraus

    with pytest.raises(ValueError, match="CPTP"):
        pauli_twirl(Kraus([0.5 * np.eye(2, dtype=complex)]))
    with pytest.raises(ValueError, match="CPTP"):
        pauli_twirl(Kraus([np.zeros((2, 2), dtype=complex)]))
