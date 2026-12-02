"""Certify when the Pauli twirl approximation (PTA) of a code under single-qubit noise is exact.

Setting: independent single-qubit channels $\\mathcal{E}_q$ on the data qubits, ideal syndrome
measurement, and any Pauli recovery. Write $\\chi^{(q)}$ for the process matrix of
$\\mathcal{E}_q$ in the Pauli basis and

$$A_q = \\{I\\} \\cup \\{\\sigma_a\\sigma_b : \\chi^{(q)}_{ab} \\neq 0,\\ a \\neq b\\}$$

(products taken up to phase). A *witness* is a non-identity element $g$ with $g_q \\in A_q$ on
every qubit, taken from the stabilizer group $\\mathcal{S}$ by default (``full_channel=False``)
or from the full normalizer $\\mathcal{N}(\\mathcal{S})$ when ``full_channel=True``:

- **No stabilizer witness** ($\\mathcal{S} \\cap \\prod_q A_q = \\{I\\}$): every diagonal entry of
  the decoded logical process matrix — including the entanglement fidelity $F_e(\\Lambda)$ and
  average gate infidelity $r(\\Lambda)$ — equals that of the Pauli-twirled model, for every
  Pauli decoder.
- **No normalizer witness** ($\\mathcal{N}(\\mathcal{S}) \\cap \\prod_q A_q = \\{I\\}$,
  ``full_channel=True``): the entire decoded logical superoperator matches the Pauli-twirled
  model identically ($\\Lambda = \\Lambda_{\\mathrm{PTA}}$, zero residual logical coherence and
  zero diamond distance), for every Pauli decoder.

Both conditions are sufficient, not necessary: witnesses allow, but do not force, a discrepancy.

Algorithm: the Paulis allowed by the closures $\\langle A_q \\rangle$ form a GF(2) subspace $L$,
so $W = \\mathcal{S} \\cap L$ (or $\\mathcal{N}(\\mathcal{S}) \\cap L$) is computed by linear
algebra in polynomial time. If every $A_q$ is itself a group (true for amplitude damping,
dephasing, $T_1/T_2$ noise and single-axis coherent rotations), the witnesses are exactly
$W \\setminus \\{0\\}$; otherwise $W$ is enumerated and filtered (feasible while $\\dim W \\le 20$).
"""

from __future__ import annotations

import math
import operator
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from qiskit.quantum_info import Chi
from qiskit.quantum_info.operators.channel.quantum_channel import QuantumChannel

from paulicert._gf2 import kernel_gf2, rref_gf2
from paulicert.codes import StabilizerCode

_LABELS = "IXYZ"
# Pauli index (I=0, X=1, Y=2, Z=3) of a symplectic pair (x, z).
_XZ_TO_IDX = np.array([[0, 3], [1, 2]], dtype=np.int64)
_MAX_ENUM_DIM = 20


@dataclass(frozen=True)
class PauliExactness:
    """Result of :func:`pauli_exact`.

    Attributes:
        exact: True if no witness exists, so the PTA reproduces the logical entanglement fidelity
            (or the entire logical superoperator when ``full_channel=True``).
        coherent_sets: Per qubit, the set $A_q$ as a string of Pauli labels (e.g. ``"IZ"``).
        witness_space_dim: $\\dim(\\mathcal{S} \\cap L)$ (or
            $\\dim(\\mathcal{N}(\\mathcal{S}) \\cap L)$ when ``full_channel=True``), with $L$
            spanned by the closures of the $A_q$. Equals $\\log_2(\\text{num\\_witnesses} + 1)$
            when every $A_q$ is a group.
        num_witnesses: Number of witnesses, or None if it was not computable (non-group $A_q$
            with ``witness_space_dim > 20``; then ``exact`` is conservatively False).
        min_witness_weight: Smallest witness weight; None if there is no witness or if the
            witness space is too large to enumerate (``> 14`` for group $A_q$, ``> 20`` for
            non-group $A_q$), since finding the exact minimum weight of a high-dimensional linear
            code is NP-hard (``exact``, ``num_witnesses``, and a witness basis still run in
            polynomial time).
        witnesses: Up to ``max_witnesses`` witnesses as symplectic rows ``(x | z)``, lowest
            weight first (for large spaces: a basis, not necessarily of minimum weight).
    """

    exact: bool
    coherent_sets: tuple[str, ...]
    witness_space_dim: int
    num_witnesses: int | None
    min_witness_weight: int | None
    witnesses: NDArray[np.uint8]


@dataclass(frozen=True)
class TwirlSet:
    """Result of :func:`minimal_twirl_set`.

    Attributes:
        qubits: Qubits whose channel must be replaced by its Pauli twirl so that
            :func:`pauli_exact` returns ``exact=True``.
        provably_minimal: True if no smaller qubit subset can eliminate all algebraic witnesses
            (i.e. satisfy the sufficient certificate ``pauli_exact(..., full_channel=...).exact``).
            Guaranteed when every coherent set spans at most one non-identity Pauli (e.g.
            amplitude damping or coherent rotations about one axis) and whenever the exact
            hitting-set solver completes ($\\dim W \\le 20$). Note that accidental coset sign
            cancellations (such as ``[[4, 2, 2]]`` under coherent $Z$ noise) can still give
            ``gap == 1`` with fewer twirled qubits.
        witness_space_dim: Dimension of the witness space that the set has to cover.
    """

    qubits: tuple[int, ...]
    provably_minimal: bool
    witness_space_dim: int


# Validate that the relative off-diagonal chi threshold `tol` lies strictly inside [0, 0.5).
def _validate_tol(tol: object) -> float:
    if (
        isinstance(tol, (bool, np.bool_))
        or not isinstance(tol, (int, float, np.floating, np.integer))
        or not math.isfinite(val := float(tol))
        or not (0.0 <= val < 0.5)
    ):
        raise ValueError(
            f"tol must be a finite float in [0, 0.5) (by CPTP Cauchy-Schwarz, "
            f"|chi_ab| / Tr(chi) <= 0.5), got {tol!r}."
        )
    return val


# Per-qubit set A_q as a boolean mask over (I, X, Y, Z) read from the chi matrix.
def _coherent_mask(channel: QuantumChannel, tol: float) -> NDArray[np.bool_]:
    tol_f = _validate_tol(tol)
    chi_op = Chi(channel)
    chi = np.asarray(chi_op.data)
    if chi.shape != (4, 4):
        raise ValueError("pauli_exact expects single-qubit channels.")
    if not chi_op.is_cptp(atol=1e-7):
        raise ValueError("Channel must be completely positive and trace-preserving (CPTP).")
    scale = max(float(np.real(np.trace(chi))), 1e-300)
    mask = np.zeros(4, dtype=bool)
    mask[0] = True
    for a in range(4):
        for b in range(4):
            # With the index order I, X, Y, Z, a ^ b indexes sigma_a sigma_b up to phase.
            if a != b and abs(chi[a, b]) / scale > tol_f:
                mask[a ^ b] = True
    return mask


# Assemble the (n, 4) boolean coherent-support masks across all data qubits.
def _channel_masks(
    code: StabilizerCode, channel: QuantumChannel | Sequence[QuantumChannel], tol: float
) -> NDArray[np.bool_]:
    tol_f = _validate_tol(tol)
    if isinstance(channel, QuantumChannel):
        return np.tile(_coherent_mask(channel, tol_f), (code.n, 1))
    channels = list(channel)
    if len(channels) != code.n:
        raise ValueError(
            f"Expected one channel or {code.n} per-qubit channels, got {len(channels)}"
        )
    return np.stack([_coherent_mask(ch, tol_f) for ch in channels])


# Close a mask under products (XOR of indices): the smallest group containing A_q.
def _closure(mask: NDArray[np.bool_]) -> NDArray[np.bool_]:
    out = mask.copy()
    if out[1:].sum() >= 2:
        out[:] = True
    return out


# Basis (symplectic rows) of W = G ∩ L where G = S (or N(S) if full_channel) and L = prod span(A_q).
def _witness_space(
    code: StabilizerCode,
    closed: NDArray[np.bool_],
    *,
    full_channel: bool = False,
) -> NDArray[np.uint8]:
    n = code.n
    h_stab = np.hstack([code.h_x, code.h_z]).astype(np.uint8)
    gens_full = (
        np.vstack([h_stab, code.x_bar.astype(np.uint8), code.z_bar.astype(np.uint8)])
        if full_channel and code.k > 0
        else h_stab
    )
    _, rows = rref_gf2(gens_full.T)
    gens = gens_full[rows].astype(np.uint8)
    # Linear constraints C g = 0 describing L, one or two per qubit.
    cons: list[NDArray[np.uint8]] = []
    for q in range(n):
        allowed = [i for i in (1, 2, 3) if closed[q, i]]
        if len(allowed) == 3:
            continue
        ex, ez = np.zeros(2 * n, np.uint8), np.zeros(2 * n, np.uint8)
        ex[q], ez[n + q] = 1, 1
        if not allowed:
            cons += [ex, ez]
        elif allowed == [1]:  # only X: z_q = 0
            cons.append(ez)
        elif allowed == [3]:  # only Z: x_q = 0
            cons.append(ex)
        else:  # only Y: x_q + z_q = 0
            cons.append(ex ^ ez)
    if not cons:
        return gens
    m = (gens.astype(np.int64) @ np.array(cons, dtype=np.int64).T) % 2  # (r, #cons)
    coeffs = kernel_gf2(m.T.astype(np.uint8))
    if coeffs.size == 0:
        return np.zeros((0, 2 * n), dtype=np.uint8)
    basis = (coeffs.astype(np.int64) @ gens.astype(np.int64)) % 2
    reduced, piv = rref_gf2(basis.astype(np.uint8))
    return np.asarray(reduced[: len(piv)], dtype=np.uint8)


# Symplectic Hamming weight (number of non-identity qubits) of each row in `vecs`.
def _weights(vecs: NDArray[np.uint8], n: int) -> NDArray[np.int64]:
    return np.count_nonzero(vecs[:, :n] | vecs[:, n:], axis=1).astype(np.int64)


# All nonzero elements of span(basis), in chunks; yields arrays of symplectic rows.
def _span_elements(basis: NDArray[np.uint8], chunk: int = 1 << 14):  # type: ignore[no-untyped-def]
    d = basis.shape[0]
    b = basis.astype(np.int64)
    for start in range(1, 1 << d, chunk):
        idx = np.arange(start, min(start + chunk, 1 << d), dtype=np.int64)
        yield (((idx[:, None] >> np.arange(d)) & 1) @ b) % 2


# Certificate that the Pauli-twirled model reproduces the logical fidelity (or full superoperator).
def pauli_exact(
    code: StabilizerCode,
    channel: QuantumChannel | Sequence[QuantumChannel],
    *,
    max_witnesses: int = 100,
    tol: float = 1e-10,
    full_channel: bool = False,
) -> PauliExactness:
    """Decide whether the PTA is certified exact for ``code`` under ``channel``.

    Args:
        code: The stabilizer code (any size; the work is polynomial in $n$ in the common case).
        channel: One single-qubit channel applied to every data qubit, or a sequence of ``n``
            per-qubit channels.
        max_witnesses: Number of witnesses to return.
        tol: Relative threshold below which a $\\chi$ entry counts as zero.
        full_channel: If False (default), checks $\\mathcal{S} \\cap L$ to certify that all
            diagonal entries of the logical process matrix — including entanglement fidelity
            $F_e(\\Lambda)$ and average gate infidelity $r(\\Lambda)$ — equal those of
            $\\Lambda_{\\mathrm{PTA}}$. If True, checks the full normalizer
            $\\mathcal{N}(\\mathcal{S}) \\cap L$ to certify exact superoperator equality
            $\\Lambda = \\Lambda_{\\mathrm{PTA}}$ (zero residual logical coherence and zero
            diamond distance).

    Returns:
        :class:`PauliExactness`. ``exact=True`` is a proof of equality (see module docstring);
        ``exact=False`` only means equality is not guaranteed.
    """
    if (
        isinstance(max_witnesses, bool)
        or not isinstance(max_witnesses, (int, np.integer))
        or max_witnesses < 0
    ):
        raise ValueError(f"max_witnesses must be a non-negative integer, got {max_witnesses!r}.")
    max_w = operator.index(max_witnesses)
    n = code.n
    masks = _channel_masks(code, channel, tol)
    sets = tuple("".join(_LABELS[i] for i in range(4) if m[i]) for m in masks)
    closed = np.stack([_closure(m) for m in masks])
    basis = (
        _witness_space(code, closed, full_channel=full_channel)
        if masks[:, 1:].any()
        else np.zeros((0, 2 * n), np.uint8)
    )
    d = basis.shape[0]
    empty = np.zeros((0, 2 * n), dtype=np.uint8)
    if d == 0:
        return PauliExactness(True, sets, 0, 0, None, empty)
    is_group = np.array_equal(closed, masks)
    enum_limit = 14 if is_group else _MAX_ENUM_DIM
    if d > enum_limit:
        order = np.argsort(_weights(basis, n), kind="stable")[:max_w]
        if is_group:
            return PauliExactness(False, sets, d, 2**d - 1, None, basis[order])
        return PauliExactness(False, sets, d, None, None, empty)

    count, min_w = 0, None
    kept: list[NDArray[np.uint8]] = []
    for elems in _span_elements(basis):
        if not is_group:
            pauli = _XZ_TO_IDX[elems[:, :n], elems[:, n:]]
            elems = elems[np.all(masks[np.arange(n)[None, :], pauli], axis=1)]
        if elems.shape[0] == 0:
            continue
        w = _weights(elems.astype(np.uint8), n)
        count += elems.shape[0]
        min_w = int(w.min()) if min_w is None else min(min_w, int(w.min()))
        if max_w > 0:
            kept.extend(elems[np.argsort(w, kind="stable")[:max_w]].astype(np.uint8))
    kept.sort(key=lambda v: np.count_nonzero(v[:n] | v[n:]))
    wit = np.array(kept[:max_w], dtype=np.uint8).reshape(-1, 2 * n)
    return PauliExactness(count == 0, sets, d, count, min_w, wit)


# Exact minimum hitting set over witness qubit supports via branch-and-bound.
def _exact_min_hitting_set(
    supps: NDArray[np.bool_],
    upper_set: tuple[int, ...],
    max_nodes: int = 100_000,
) -> tuple[tuple[int, ...], bool]:
    """Exact minimum hitting set on witness support rows via superset pruning + branch-and-bound."""
    # Deduplicate and keep only inclusion-minimal supports (hitting r ⊆ s hits s)
    order = np.argsort(supps.sum(axis=1), kind="stable")
    minimal: list[NDArray[np.bool_]] = []
    for row in supps[order]:
        if not row.any():
            continue
        if any(not bool((kept & ~row).any()) for kept in minimal):
            continue
        minimal.append(row)
    if not minimal:
        return (), True

    # Greedy hitting set over minimal supports (restricted to active qubits)
    uncovered = list(range(len(minimal)))
    greedy: list[int] = []
    mat = np.stack(minimal)
    while uncovered:
        sub = mat[uncovered]
        q_best = int(np.argmax(sub.sum(axis=0)))
        greedy.append(q_best)
        uncovered = [i for i in uncovered if not mat[i, q_best]]
    best: list[int] = sorted(greedy) if len(greedy) <= len(upper_set) else list(upper_set)

    q_lists = [np.nonzero(r)[0].tolist() for r in minimal]
    nodes = 0
    exhausted = False

    # Depth-first branch-and-bound search over uncovered minimal supports.
    def _search(rem: list[int], chosen: list[int]) -> None:
        nonlocal best, nodes, exhausted
        if exhausted:
            return
        if not rem:
            best = sorted(chosen)
            return
        if len(chosen) + 1 >= len(best):
            return
        nodes += 1
        if nodes > max_nodes:
            exhausted = True
            return
        # Disjoint-support lower bound (packing bound) for fast pruning
        used = np.zeros(mat.shape[1], dtype=bool)
        lb = 0
        for idx in rem:
            row = mat[idx]
            if not (row & used).any():
                used |= row
                lb += 1
                if len(chosen) + lb >= len(best):
                    return
        piv = min(rem, key=lambda idx: len(q_lists[idx]))
        # Try qubits in descending frequency across remaining uncovered supports
        rem_mat = mat[rem]
        freqs = rem_mat.sum(axis=0)
        cands = sorted(q_lists[piv], key=lambda q: (-int(freqs[q]), q))
        for q in cands:
            if len(chosen) + 1 >= len(best):
                break
            nxt = [idx for idx in rem if not mat[idx, q]]
            chosen.append(q)
            _search(nxt, chosen)
            chosen.pop()

    _search(list(range(len(minimal))), [])
    return tuple(best), not exhausted


# Smallest set of qubits whose twirling makes the Pauli model certified exact.
def minimal_twirl_set(
    code: StabilizerCode,
    channel: QuantumChannel | Sequence[QuantumChannel],
    *,
    tol: float = 1e-10,
    full_channel: bool = False,
) -> TwirlSet:
    """Return a qubit subset whose physical Pauli twirling makes the resulting channel certified
    exact under :func:`pauli_exact`.

    Twirling qubit $q$ replaces $\\mathcal{E}_q$ by its Pauli twirl, which sets $A_q = \\{I\\}$.
    When each $\\langle A_q \\rangle$ has at most one non-identity Pauli, every qubit adds at most
    one to $\\operatorname{rank}(B_W[:, T])$, so a single bit-packed RREF pass finds a provably
    minimal pivot set of size $\\dim W$. For multi-axis or non-group channels with
    $\\dim W \\le 20$, witnesses are filtered against $\\prod_q A_q$ and an exact minimum
    hitting-set branch-and-bound solver finds the smallest twirl subset (setting
    ``provably_minimal=True`` whenever search completes). Note that accidental coset sign
    cancellations on some codes (e.g. ``[[4, 2, 2]]``) can still yield ``gap == 1`` without
    twirling.

    Args:
        code: The stabilizer code.
        channel: Single-qubit channel (broadcast) or sequence of ``n`` per-qubit channels.
        tol: Relative threshold below which a $\\chi$ entry counts as zero.
        full_channel: If True, certifies full superoperator equality
            $\\Lambda = \\Lambda_{\\mathrm{PTA}}$ via $\\mathcal{N}(\\mathcal{S}) \\cap L$.
    """
    n = code.n
    masks = _channel_masks(code, channel, tol)
    closed = np.stack([_closure(m) for m in masks])
    basis = (
        _witness_space(code, closed, full_channel=full_channel)
        if masks[:, 1:].any()
        else np.zeros((0, 2 * n), np.uint8)
    )
    d = basis.shape[0]
    if d == 0:
        return TwirlSet((), True, 0)

    col_order = np.empty(2 * n, dtype=np.intp)
    col_order[0::2] = np.arange(n)
    col_order[1::2] = np.arange(n, 2 * n)
    _, pivot_cols = rref_gf2(basis[:, col_order])
    chosen = tuple(dict.fromkeys(c // 2 for c in pivot_cols))
    one_dim = bool(np.all(closed[:, 1:].sum(axis=1) <= 1))
    if one_dim:
        return TwirlSet(chosen, True, d)

    is_group = np.array_equal(closed, masks)
    if d <= _MAX_ENUM_DIM:
        supps_list: list[NDArray[np.bool_]] = []
        for elems in _span_elements(basis):
            if not is_group:
                pauli = _XZ_TO_IDX[elems[:, :n], elems[:, n:]]
                elems = elems[np.all(masks[np.arange(n)[None, :], pauli], axis=1)]
            if elems.shape[0] == 0:
                continue
            supps_list.append(np.asarray((elems[:, :n] | elems[:, n:]) != 0, dtype=bool))
        if not supps_list:
            return TwirlSet((), True, d)
        all_supps = np.unique(np.vstack(supps_list), axis=0)
        exact_set, is_opt = _exact_min_hitting_set(all_supps, chosen)
        return TwirlSet(exact_set, is_opt, d)

    return TwirlSet(chosen, False, d)


__all__ = ["PauliExactness", "TwirlSet", "minimal_twirl_set", "pauli_exact"]
