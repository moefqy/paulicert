"""Single-qubit physical noise channels as Qiskit ``Kraus`` objects, plus exact Pauli twirling.

Constructors interoperate directly with :mod:`qiskit_aer.noise` and :mod:`qiskit.quantum_info`.
Sweeps over a parameter ``p`` use *channel families*: either a name from :data:`CHANNEL_FAMILIES`
or any callable ``param -> QuantumChannel`` (or per-qubit sequence of channels).
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from types import MappingProxyType

import numpy as np
from qiskit.quantum_info import Chi, Kraus
from qiskit.quantum_info.operators.channel.quantum_channel import QuantumChannel
from qiskit_aer.noise import (
    amplitude_damping_error,
    coherent_unitary_error,
    depolarizing_error,
    phase_damping_error,
    thermal_relaxation_error,
)

ChannelFamily = Callable[[float], QuantumChannel | Sequence[QuantumChannel]]

_I2 = np.eye(2, dtype=complex)
_PAULI_MATS = {
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


# Validate that a scalar parameter is a finite real number (rejecting Python and NumPy booleans).
def _check_finite_scalar(value: object, name: str) -> float:
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, float, np.integer, np.floating))
        or not math.isfinite(val := float(value))
    ):
        raise ValueError(f"{name} must be a finite float, got {value!r}.")
    return val


# Validate that a scalar channel parameter is finite and lies in [0, upper].
def _check_prob(value: float, name: str, upper: float = 1.0) -> float:
    val = _check_finite_scalar(value, name)
    if not (0.0 <= val <= upper):
        hi = 1 if upper == 1.0 else upper
        raise ValueError(f"{name} must lie in [0, {hi}], got {value!r}.")
    return val


# Convert a qiskit_aer QuantumError instance into a Qiskit Kraus channel.
def _to_kraus(error: object) -> Kraus:
    return Kraus(error.to_quantumchannel())  # type: ignore[attr-defined]


# Single-qubit Pauli channel rho -> (1 - px - py - pz) rho + px X rho X + py Y rho Y + pz Z rho Z.
def pauli_channel(px: float = 0.0, py: float = 0.0, pz: float = 0.0) -> Kraus:
    """Return the single-qubit Pauli channel with error probabilities ``(px, py, pz)``."""
    px, py, pz = (_check_prob(v, name) for v, name in ((px, "px"), (py, "py"), (pz, "pz")))
    pi = 1.0 - px - py - pz
    if pi < -1e-12:
        raise ValueError(f"px + py + pz must be <= 1, got {px + py + pz!r}.")
    ops = [
        math.sqrt(p) * mat
        for p, mat in (
            (max(pi, 0.0), _I2),
            (px, _PAULI_MATS["X"]),
            (py, _PAULI_MATS["Y"]),
            (pz, _PAULI_MATS["Z"]),
        )
        if p > 0.0
    ]
    return Kraus(ops)


# Symmetric depolarizing channel parameterized by its total Pauli error probability p.
def depolarizing(p: float) -> Kraus:
    """Return ``(1 - p) rho + (p / 3)(X rho X + Y rho Y + Z rho Z)``.

    ``p`` is the total error probability (coding-theory convention), i.e. Aer's
    :func:`~qiskit_aer.noise.depolarizing_error` with parameter $4p/3$.
    """
    p = _check_prob(p, "p")
    return _to_kraus(depolarizing_error(4.0 * p / 3.0, 1))


# Amplitude damping (T1 decay) with damping parameter gamma.
def amplitude_damping(gamma: float) -> Kraus:
    """Return the amplitude damping channel with $\\gamma \\in [0, 1]$ (not a Pauli channel)."""
    return _to_kraus(amplitude_damping_error(_check_prob(gamma, "gamma")))


# Phase damping (pure dephasing) with parameter lam.
def phase_damping(lam: float) -> Kraus:
    """Return the phase damping channel with $\\lambda \\in [0, 1]$.

    Its $\\chi$ matrix is diagonal, so it equals a phase-flip channel with
    $p_Z = (1 - \\sqrt{1 - \\lambda}) / 2$.
    """
    return _to_kraus(phase_damping_error(_check_prob(lam, "lam")))


# Thermal relaxation of duration `time` for a qubit with relaxation times T1 and T2 <= 2 T1.
def thermal_relaxation(t1: float, t2: float, time: float) -> Kraus:
    """Return Aer's thermal relaxation channel (ground-state equilibrium)."""
    t1_f = _check_finite_scalar(t1, "t1")
    t2_f = _check_finite_scalar(t2, "t2")
    time_f = _check_finite_scalar(time, "time")
    if t1_f <= 0.0 or t2_f <= 0.0 or time_f < 0.0:
        raise ValueError("t1, t2 must be positive and time non-negative.")
    if t2_f > 2.0 * t1_f + 1e-12:
        raise ValueError(f"t2 ({t2}) cannot exceed 2 * t1 ({2 * t1}).")
    return _to_kraus(thermal_relaxation_error(t1_f, t2_f, time_f))


# Coherent over-rotation exp(-i theta sigma / 2) about a Pauli axis.
def coherent_rotation(axis: str, theta: float) -> Kraus:
    """Return the unitary channel $e^{-i\\theta\\sigma/2}$ for $\\sigma \\in \\{X, Y, Z\\}$.

    Its Pauli twirl is a Pauli channel with $p_\\sigma = \\sin^2(\\theta/2)$.
    """
    ax = axis.upper().strip()
    if ax not in _PAULI_MATS:
        raise ValueError(f"axis must be 'X', 'Y' or 'Z', got {axis!r}.")
    th = _check_finite_scalar(theta, "theta")
    u = math.cos(th / 2.0) * np.eye(2) - 1j * math.sin(th / 2.0) * _PAULI_MATS[ax]
    return _to_kraus(coherent_unitary_error(u))


# Diagonal of the normalized chi matrix: the Pauli twirl (p_I, p_X, p_Y, p_Z) of a 1-qubit channel.
def pauli_twirl(channel: QuantumChannel) -> tuple[float, float, float, float]:
    """Return the Pauli-twirl probabilities $(p_I, p_X, p_Y, p_Z)$ of a CPTP single-qubit channel.

    These are the diagonal entries of the unit-trace process matrix $\\chi$ (note Qiskit's
    :class:`~qiskit.quantum_info.Chi` scales by $2^n$, so $\\operatorname{Tr}(\\mathrm{Chi}) = 2$),
    $p_\\sigma = \\sum_m |\\operatorname{Tr}(K_m \\sigma)/2|^2$.
    """
    chi_op = Chi(channel)
    chi = np.asarray(chi_op.data)
    if chi.shape != (4, 4):
        raise ValueError("pauli_twirl expects a single-qubit channel.")
    if not chi_op.is_cptp(atol=1e-7):
        raise ValueError("pauli_twirl expects a valid CPTP single-qubit channel.")
    diag = np.clip(np.real(np.diag(chi)) / 2.0, 0.0, None)
    diag = diag / diag.sum()
    return (float(diag[0]), float(diag[1]), float(diag[2]), float(diag[3]))


# Build a coherent Pauli-axis rotation family parameterized by p = sin^2(theta / 2).
def _coherent_family(axis: str) -> ChannelFamily:
    return lambda p: coherent_rotation(axis, 2.0 * math.asin(math.sqrt(_check_prob(p, "p"))))


#: Named one-parameter channel families ``p -> Kraus`` accepted wherever a ``channel`` is swept.
#: For the coherent families, ``p`` is the twirled error probability $\sin^2(\theta/2)$.
CHANNEL_FAMILIES: Mapping[str, ChannelFamily] = MappingProxyType(
    {
        "depolarizing": depolarizing,
        "bit_flip": lambda p: pauli_channel(px=p),
        "phase_flip": lambda p: pauli_channel(pz=p),
        "bit_phase_flip": lambda p: pauli_channel(py=p),
        "amplitude_damping": amplitude_damping,
        "phase_damping": phase_damping,
        "coherent_x": _coherent_family("X"),
        "coherent_y": _coherent_family("Y"),
        "coherent_z": _coherent_family("Z"),
    }
)


# Resolve a channel family name or callable into a callable p -> QuantumChannel.
def _as_family(channel: str | ChannelFamily) -> ChannelFamily:
    if callable(channel):
        return channel
    key = channel.lower().strip()
    if key not in CHANNEL_FAMILIES:
        raise ValueError(
            f"Unknown channel {channel!r}. Use a callable p -> channel or one of "
            f"{sorted(CHANNEL_FAMILIES)}."
        )
    return CHANNEL_FAMILIES[key]


# Human-readable label for a channel family.
def _family_label(channel: str | ChannelFamily) -> str:
    return channel if isinstance(channel, str) else getattr(channel, "__name__", "channel")


__all__ = [
    "CHANNEL_FAMILIES",
    "ChannelFamily",
    "amplitude_damping",
    "coherent_rotation",
    "depolarizing",
    "pauli_channel",
    "pauli_twirl",
    "phase_damping",
    "thermal_relaxation",
]
