"""Qiskit circuits for stabilizer codes: encoder, syndrome extraction, and a logical memory test.

All circuits use **physical qubit order**: data qubit ``j`` is column ``j`` of ``code.h_x`` and
``code.h_z``. Internally the encoder is synthesized in Gottesman standard form and relabeled.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray
from qiskit.circuit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Choi, Clifford, Kraus, Operator, PauliList, SuperOp
from qiskit.quantum_info.operators.channel.quantum_channel import QuantumChannel

from paulicert._gf2 import rref_gf2
from paulicert.codes import StabilizerCode
from paulicert.decode import compute_syndrome


# Standard-form qubit j of the Gottesman encoder sits on physical qubit col_perm[j].
def _physical_map(code: StabilizerCode) -> list[int]:
    return list(code.col_perm)


# Qubits (physical indices) that carry the k unencoded input states of the encoder.
def _logical_input_qubits(code: StabilizerCode) -> list[int]:
    phys = _physical_map(code)
    return [phys[code.n - code.k + i] for i in range(code.k)]


# Gottesman standard-form encoder on n qubits, in physical qubit order.
def encoding_circuit(code: StabilizerCode) -> QuantumCircuit:
    """Return the $n$-qubit Clifford encoder $U$ of ``code``.

    With the input qubits ``circuit.metadata["logical_inputs"]`` holding $|\\psi\\rangle$ and all
    other qubits in $|0\\rangle$, $U$ prepares the encoded state $|\\overline{\\psi}\\rangle$,
    stabilized by every row of ``(code.h_x | code.h_z)`` and with logical operators ``code.x_bar``,
    ``code.z_bar``.
    """
    n, k = code.n, code.k
    sf = code.standard_form
    r = sf.r
    xb = code.x_bar_st if code.is_permuted else code.x_bar
    hx, hz = sf.hx_st, sf.hz_st
    phases = (
        np.asarray(sf.phases, dtype=np.uint8).ravel()
        if sf.phases is not None
        else np.zeros(n - k, dtype=np.uint8)
    )

    st = QuantumCircuit(n)
    for j in range(r, n - k):
        if j < phases.size and phases[j]:
            st.x(j)
    for i in range(k):
        for j in range(r, n - k):
            if xb[i, j]:
                st.cx(n - k + i, j)
    for i in range(r):
        st.h(i)
        if i < phases.size and phases[i]:
            st.z(i)
        if hz[i, i]:
            st.s(i)
        for j in range(n):
            if i == j:
                continue
            if hx[i, j] and hz[i, j]:
                st.cy(i, j)
            elif hx[i, j]:
                st.cx(i, j)
            elif hz[i, j]:
                st.cz(i, j)

    qc = QuantumCircuit(n, name=f"enc({code.name})")
    qc.metadata = {"logical_inputs": _logical_input_qubits(code)}
    qc.compose(st, qubits=_physical_map(code), inplace=True)
    return qc


# Rows of (h_x | h_z) forming a basis of the stabilizer group.
def _independent_generators(code: StabilizerCode) -> NDArray[np.uint8]:
    h = np.hstack([code.h_x, code.h_z]).astype(np.uint8)
    _, rows = rref_gf2(h.T)
    return np.asarray(h[rows], dtype=np.uint8)


# Ancilla-based measurement of an independent set of stabilizer generators.
def syndrome_circuit(code: StabilizerCode) -> QuantumCircuit:
    """Return a circuit measuring a basis of the stabilizer group with one ancilla per generator.

    Qubits ``0..n-1`` are data qubits, the next ``r`` are ancillas; classical bit ``i`` is the
    outcome of independent generator ``i`` (a row of ``(code.h_x | code.h_z)``, redundant rows
    removed).
    """
    gens = _independent_generators(code)
    n, r = code.n, gens.shape[0]
    data = QuantumRegister(n, "data")
    anc = QuantumRegister(r, "anc")
    syn = ClassicalRegister(r, "syn")
    qc = QuantumCircuit(data, anc, syn, name=f"syndrome({code.name})")
    if r == 0:
        return qc
    qc.h(anc)
    for i in range(r):
        for j in range(n):
            x, z = gens[i, j], gens[i, n + j]
            if x and z:
                qc.cy(anc[i], data[j])
            elif x:
                qc.cx(anc[i], data[j])
            elif z:
                qc.cz(anc[i], data[j])
    qc.h(anc)
    qc.measure(anc, syn)
    return qc


# Precompute Clifford Pauli-frame maps for terminal-measurement entanglement-fidelity circuits.
def _memory_pauli_frame_maps(
    code: StabilizerCode,
) -> tuple[
    QuantumCircuit,
    QuantumCircuit,
    list[int],
    list[int],
    NDArray[np.uint8],
    NDArray[np.uint8],
]:
    """Return encoder, unencoder+Bell circuit, wire maps, syndrome basis, and bit-flip matrix.

    Measuring the $n - k$ non-input wires after ``enc.inverse()`` projectively measures a complete
    $+1$ basis of the stabilizer group $\\mathcal{S}$ with zero ancilla qubits; pushing the LUT
    Pauli recovery through the Clifford unencoder + Bell measurement into classical bit-flip
    post-processing eliminates all $2^r - 1$ dynamic ``if_test`` branches while remaining exact
    under arbitrary coherent or non-unital channels.
    """
    n, k = code.n, code.k
    inputs = _logical_input_qubits(code)
    in_set = set(inputs)
    non_inputs = [q for q in range(n) if q not in in_set]
    enc = encoding_circuit(code)

    u_after = QuantumCircuit(n + k)
    u_after.compose(enc.inverse(), qubits=range(n), inplace=True)
    for i in range(k):
        u_after.cx(n + i, inputs[i])
        u_after.h(n + i)

    cliff_enc = Clifford(enc)
    r = len(non_inputs)
    x_basis = np.zeros((r, n), dtype=bool)
    for j, q in enumerate(non_inputs):
        x_basis[j, q] = True
    ev_enc = PauliList.from_symplectic(np.zeros((r, n), dtype=bool), x_basis).evolve(
        cliff_enc, frame="s"
    )
    s_basis = compute_syndrome(
        code.h_x,
        code.h_z,
        np.asarray(ev_enc.x, dtype=np.uint8),
        np.asarray(ev_enc.z, dtype=np.uint8),
    )

    cliff_after = Clifford(u_after)
    eye2n = np.eye(2 * n, dtype=bool)
    x_pad = np.zeros((2 * n, n + k), dtype=bool)
    z_pad = np.zeros((2 * n, n + k), dtype=bool)
    x_pad[:, :n] = eye2n[:, :n]
    z_pad[:, :n] = eye2n[:, n:]
    ev_after = PauliList.from_symplectic(z_pad, x_pad).evolve(cliff_after, frame="s")
    flip_mat = np.asarray(ev_after.x, dtype=np.uint8)
    return enc, u_after, inputs, non_inputs, s_basis, flip_mat


# Extract a clean 2x2 unitary matrix when `channel` is unitary, or return None otherwise.
def _extract_single_qubit_unitary(channel: QuantumChannel) -> NDArray[np.complex128] | None:
    raw_u: NDArray[np.complex128]
    if (
        isinstance(channel, Kraus)
        and not isinstance(channel.data, tuple)
        and len(channel.data) == 1
        and Operator(channel.data[0]).is_unitary()
    ):
        raw_u = np.asarray(channel.data[0], dtype=np.complex128)
    # Qiskit's Kraus.is_unitary() only checks len(data) == 1; SuperOp(channel).is_unitary()
    # checks S^dagger S == I_4 and handles split or numerically perturbed Kraus operators.
    elif SuperOp(channel).is_unitary():
        _, vecs = np.linalg.eigh(np.asarray(Choi(channel).data, dtype=np.complex128))
        raw_u = np.asarray(
            vecs[:, -1].reshape(2, 2, order="F") * math.sqrt(2.0), dtype=np.complex128
        )
    else:
        return None
    u_left, _, vh = np.linalg.svd(raw_u)
    return np.asarray(u_left @ vh, dtype=np.complex128)


# Logical memory experiment on n + k qubits: Bell pairs, encode, noise, unencode, terminal measure.
def _logical_memory_circuit(
    code: StabilizerCode,
    channel: QuantumChannel | Sequence[QuantumChannel],
    *,
    enc: QuantumCircuit | None = None,
    u_after: QuantumCircuit | None = None,
    inputs: list[int] | None = None,
) -> QuantumCircuit:
    """Build a SamplerV2-ready $(n + k)$-qubit Bell-reference memory circuit with terminal readout.

    After classical Pauli-frame correction from the decoder LUT, the ``out`` register of length
    $n + k$ reads all zeros iff the state returned to the $+1$ code space with no logical error.
    """
    n, k = code.n, code.k
    channels = [channel] * n if isinstance(channel, QuantumChannel) else list(channel)
    if len(channels) != n:
        raise ValueError(f"Expected one channel or {n} per-qubit channels, got {len(channels)}.")
    if enc is None or u_after is None or inputs is None:
        enc, u_after, inputs, _, _, _ = _memory_pauli_frame_maps(code)

    data = QuantumRegister(n, "data")
    ref = QuantumRegister(k, "ref")
    out = ClassicalRegister(n + k, "out")
    qc = QuantumCircuit(data, ref, out)

    for i in range(k):
        qc.h(ref[i])
        qc.cx(ref[i], data[inputs[i]])
    qc.compose(enc, qubits=data, inplace=True)
    for j in range(n):
        u_mat = _extract_single_qubit_unitary(channels[j])
        if u_mat is not None:
            qc.append(UnitaryGate(u_mat), [data[j]])
        else:
            qc.append(Kraus(channels[j]), [data[j]])
    qc.compose(u_after, qubits=[*data, *ref], inplace=True)
    qc.measure(data, out[:n])
    qc.measure(ref, out[n:])
    return qc


__all__ = ["encoding_circuit", "syndrome_circuit"]
