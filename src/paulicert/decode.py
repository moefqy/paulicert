"""Syndrome look-up-table decoders for small stabilizer codes.

- :class:`StabilizerLUTDecoder` with three recovery rules: minimum weight, most probable error
  (MPE), and exact coset maximum likelihood (ML).
- :func:`build_mpe_lut`, :func:`build_ml_decoder`: convenience constructors.
- :func:`compute_syndrome`: binary symplectic syndrome of Pauli errors.
"""

from __future__ import annotations

import math
import operator
import warnings
from itertools import combinations, product

import numpy as np
from numpy.typing import ArrayLike, NDArray

from paulicert._gf2 import rref_gf2, validate_gf2
from paulicert.codes import StabilizerCode


# Compute the symplectic syndrome s = (H_X @ e_z + H_Z @ e_x) mod 2 for single or batched errors.
def compute_syndrome(
    h_x: ArrayLike,
    h_z: ArrayLike,
    ex: ArrayLike,
    ez: ArrayLike,
) -> NDArray[np.uint8]:
    """Evaluate the binary syndrome s = (H_X e_z^T + H_Z e_x^T) mod 2."""
    hx = validate_gf2(h_x, "h_x").astype(np.int64)
    hz = validate_gf2(h_z, "h_z").astype(np.int64)
    if hx.shape != hz.shape:
        raise ValueError(f"h_x and h_z must have identical shape, got {hx.shape} vs {hz.shape}.")
    ex_raw = np.asarray(ex)
    ez_raw = np.asarray(ez)
    if ex_raw.shape != ez_raw.shape:
        raise ValueError(
            f"ex and ez must have identical shape, got {ex_raw.shape} vs {ez_raw.shape}."
        )
    if ex_raw.ndim not in (1, 2) or ex_raw.shape[-1] != hx.shape[1]:
        raise ValueError(
            f"ex and ez must be 1D or 2D with last dimension n={hx.shape[1]}, got {ex_raw.shape}."
        )
    if (
        ex_raw.dtype.kind not in ("i", "u", "b", "f")
        or ez_raw.dtype.kind not in ("i", "u", "b", "f")
        or not (np.all(np.isfinite(ex_raw)) and np.all(np.isfinite(ez_raw)))
        or not (np.all((ex_raw == 0) | (ex_raw == 1)) and np.all((ez_raw == 0) | (ez_raw == 1)))
    ):
        raise ValueError("ex and ez must contain only binary entries in {0, 1}.")
    ex_arr = ex_raw.astype(np.int64)
    ez_arr = ez_raw.astype(np.int64)
    if ex_arr.ndim == 1:
        synd = (hx @ ez_arr + hz @ ex_arr) % 2
        return synd.astype(np.uint8)
    synd_batch = (ez_arr @ hx.T + ex_arr @ hz.T) % 2
    return synd_batch.astype(np.uint8)


# Pack 2D syndrome rows into unique integer group keys without int64 overflow.
def _syndrome_group_ids(synd: NDArray[np.uint8]) -> NDArray[np.int64]:
    """Map each row of a 2D uint8 syndrome array to an integer key without int64 overflow."""
    if synd.shape[1] == 0:
        return np.zeros(synd.shape[0], dtype=np.int64)
    if synd.shape[1] <= 60:
        return np.asarray(
            synd.astype(np.int64) @ (1 << np.arange(synd.shape[1], dtype=np.int64)), dtype=np.int64
        )
    raw = np.ascontiguousarray(synd).view(f"V{synd.shape[1]}").ravel()
    _, inv = np.unique(raw, return_inverse=True)
    return inv.astype(np.int64)


# Convert an n-qubit Pauli string ("XIZY...") into binary symplectic vectors (ex, ez).
def pauli_string_to_symplectic(
    pauli_str: str,
    *,
    qiskit_order: bool = False,
) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
    """Convert a Pauli string of length ``n`` into binary ``(ex, ez)`` arrays.

    By default (``qiskit_order=False``), the **leftmost** character acts on qubit 0 (matching
    column 0 of ``code.h_x`` and textbook left-to-right notation; note that
    :func:`~paulicert.codes.from_pauli_list` defaults to ``qiskit_order=True`` to match
    ``PauliList``). Pass ``qiskit_order=True`` for Qiskit labels where the **rightmost**
    character acts on qubit 0.
    """
    if not isinstance(pauli_str, str):
        raise ValueError(f"pauli_str must be a str, got {pauli_str!r}.")
    s = pauli_str.strip().upper()
    if qiskit_order:
        s = s[::-1]
    n = len(s)
    if n == 0:
        raise ValueError("pauli_str must be non-empty.")
    ex = np.zeros(n, dtype=np.uint8)
    ez = np.zeros(n, dtype=np.uint8)
    for i, ch in enumerate(s):
        if ch == "I":
            continue
        elif ch == "X":
            ex[i] = 1
        elif ch == "Z":
            ez[i] = 1
        elif ch == "Y":
            ex[i] = 1
            ez[i] = 1
        else:
            raise ValueError(f"Invalid Pauli character {ch!r} in {pauli_str!r}.")
    return ex, ez


# Evaluate whether residual errors (res_ex, res_ez) cause a logical word error on `code`.
def _evaluate_code_word_errors(
    code: StabilizerCode,
    res_ex: NDArray[np.uint8],
    res_ez: NDArray[np.uint8],
) -> NDArray[np.bool_]:
    """Return a boolean array of length `shots` (True = logical word error occurred)."""
    res_synd = compute_syndrome(code.h_x, code.h_z, res_ex, res_ez)
    synd_nonzero = np.any(res_synd != 0, axis=1)

    n = code.n
    rx = res_ex.astype(np.int64)
    rz = res_ez.astype(np.int64)

    xb_x = code.x_bar[:, :n].astype(np.int64)
    xb_z = code.x_bar[:, n:].astype(np.int64)
    zb_x = code.z_bar[:, :n].astype(np.int64)
    zb_z = code.z_bar[:, n:].astype(np.int64)

    sip_x = (rx @ xb_z.T + rz @ xb_x.T) % 2
    sip_z = (rx @ zb_z.T + rz @ zb_x.T) % 2
    logical_flip = np.any(sip_x != 0, axis=1) | np.any(sip_z != 0, axis=1)
    return np.asarray(synd_nonzero | logical_flip, dtype=np.bool_)


# Evaluate per-logical-qubit error indicators of shape (shots, k) for residual errors on `code`.
def _evaluate_code_logical_errors_per_qubit(
    code: StabilizerCode,
    res_ex: NDArray[np.uint8],
    res_ez: NDArray[np.uint8],
) -> NDArray[np.bool_]:
    """Return a (shots, k) boolean array where entry (i, l) is True iff logical qubit l erred."""
    res_synd = compute_syndrome(code.h_x, code.h_z, res_ex, res_ez)
    synd_nonzero = np.any(res_synd != 0, axis=1)[:, None]

    n = code.n
    rx = res_ex.astype(np.int64)
    rz = res_ez.astype(np.int64)

    xb_x = code.x_bar[:, :n].astype(np.int64)
    xb_z = code.x_bar[:, n:].astype(np.int64)
    zb_x = code.z_bar[:, :n].astype(np.int64)
    zb_z = code.z_bar[:, n:].astype(np.int64)

    sip_x = (rx @ xb_z.T + rz @ xb_x.T) % 2
    sip_z = (rx @ zb_z.T + rz @ zb_x.T) % 2
    per_qubit_flip = (sip_x != 0) | (sip_z != 0) | synd_nonzero
    return np.asarray(per_qubit_flip, dtype=np.bool_)


# Validate and broadcast `pauli_probs` of shape (4,) or (n, 4) into a float64 (n, 4) array.
def _coerce_pauli_probs(
    pauli_probs: tuple[float, float, float, float] | ArrayLike,
    n: int,
) -> NDArray[np.float64]:
    raw = np.asarray(pauli_probs)
    if raw.dtype == np.bool_:
        raise ValueError("pauli_probs must contain numeric probabilities, not booleans.")
    probs = np.asarray(raw, dtype=np.float64)
    if probs.ndim == 1:
        if probs.size != 4:
            raise ValueError("pauli_probs must be a 4-tuple (p_I, p_X, p_Y, p_Z).")
        probs = np.tile(probs, (n, 1))
    if probs.shape != (n, 4):
        raise ValueError(f"pauli_probs must have shape (4,) or ({n}, 4), got {probs.shape}.")
    if np.any(~np.isfinite(probs)) or np.any(probs < 0.0):
        raise ValueError("pauli_probs entries must be non-negative.")
    if np.any(np.sum(probs, axis=1) <= 0.0):
        raise ValueError("pauli_probs must have positive total probability on every qubit.")
    return probs


class StabilizerLUTDecoder:
    """Syndrome look-up table decoder for small $[[n, k, d]]$ stabilizer codes.

    Maps every reachable syndrome to a Pauli recovery operator using one of three rules:

    - **Minimum weight** (default, ``pauli_probs=None``): the lowest-weight error with that
      syndrome.
    - **Most probable error (MPE)** (``pauli_probs`` given, ``ml=False``): the single error
      $E$ maximizing $\\Pr(E)$ under the i.i.d. or per-qubit Pauli channel.
    - **Coset maximum likelihood (ML)** (``pauli_probs`` given, ``ml=True``): the recovery
      whose logical coset $E\\mathcal{S}$ has maximal total probability
      $\\sum_{g \\in \\mathcal{S}} \\Pr(E g)$. This is the optimal decoder for the given Pauli
      channel; it differs from MPE for degenerate codes (e.g. Shor's $[[9, 1, 3]]$).
      Requires $n \\le 10$ (exhaustive $4^n$ enumeration).

    Note:
        Intended for small codes: the table has $2^r$ entries. Large-code decoding is out of
        scope for paulicert.
    """

    # Initialize and populate the syndrome-to-recovery lookup table according to the chosen rule.
    def __init__(
        self,
        code: StabilizerCode,
        *,
        max_weight: int | None = None,
        pauli_probs: tuple[float, float, float, float] | ArrayLike | None = None,
        ml: bool = False,
    ) -> None:
        self.code = code
        self.n = code.n
        self.num_checks = code.h_x.shape[0]
        self.ml = ml
        if max_weight is not None and (
            isinstance(max_weight, bool)
            or not isinstance(max_weight, (int, np.integer))
            or max_weight < 0
        ):
            raise ValueError(f"max_weight must be a non-negative integer, got {max_weight!r}.")
        if self.ml and pauli_probs is None:
            raise ValueError("Coset ML decoding (ml=True) requires pauli_probs.")
        if self.ml and code.n > 10:
            raise ValueError(
                f"Coset ML decoding enumerates 4^n errors and requires n <= 10 (got n={code.n})."
            )
        if code.r > 18 and (max_weight is None or max_weight > 1):
            raise ValueError(
                f"StabilizerLUTDecoder requires O(2^r) memory (got r={code.r} for {code.name}). "
                "Pass max_weight=1 or use an external decoder for large codes."
            )
        self.pauli_probs = pauli_probs
        if max_weight is None:
            if code.n <= 10:
                default_w = code.n
            else:
                default_w = max(1, code.t)
                shell_total = 0
                for w_cand in range(1, code.n + 1):
                    shell_total += math.comb(code.n, w_cand) * (3**w_cand)
                    if shell_total <= 80_000:
                        default_w = max(default_w, w_cand)
                    else:
                        break
            self.max_weight = default_w
        else:
            self.max_weight = operator.index(max_weight)

        self._table: dict[bytes, tuple[NDArray[np.uint8], NDArray[np.uint8]]] = {}
        self._bit_weights: NDArray[np.int64] = (
            (1 << np.arange(self.num_checks, dtype=np.int64))
            if self.num_checks <= 16
            else np.zeros(0, dtype=np.int64)
        )
        lut_size = (1 << self.num_checks) if self.num_checks <= 16 else 0
        self._lut_ex: NDArray[np.uint8] = np.zeros((lut_size, self.n), dtype=np.uint8)
        self._lut_ez: NDArray[np.uint8] = np.zeros((lut_size, self.n), dtype=np.uint8)
        coerced_probs: NDArray[np.float64] | None = None
        if pauli_probs is None:
            self._build_table()
        elif self.ml:
            self._build_coset_ml_table(pauli_probs)
        else:
            coerced_probs = self._build_mpe_table(pauli_probs)
        if max_weight is None and not self.ml:
            self._warn_if_incomplete(coerced_probs)

    # Record a recovery `(ex, ez)` for `synd` in both the hash map and fast dense index array.
    def _store_recovery(
        self,
        synd: NDArray[np.uint8],
        ex: NDArray[np.uint8],
        ez: NDArray[np.uint8],
    ) -> None:
        self._table[synd.tobytes()] = (ex, ez)
        if self.num_checks <= 16:
            idx = (synd.astype(np.int64) @ self._bit_weights).item()
            self._lut_ex[idx] = ex
            self._lut_ez[idx] = ez

    # Return the row indices of `code.r` linearly independent checks in `[h_x | h_z]`.
    def _independent_check_rows(self) -> list[int]:
        _, rows = rref_gf2(self.code.h_sym.T)
        return rows

    # Emit a warning if default `max_weight=None` did not cover all reachable syndromes.
    def _warn_if_incomplete(self, probs: NDArray[np.float64] | None) -> None:
        if probs is None:
            target = 1 << self.code.r
        elif self.code.r == 0:
            target = 1
        else:
            indep = self._independent_check_rows()
            bw = 1 << np.arange(len(indep), dtype=np.int64)
            sx_list: list[int] = (self.code.h_z[indep].astype(np.int64).T @ bw).tolist()
            sz_list: list[int] = (self.code.h_x[indep].astype(np.int64).T @ bw).tolist()
            reach = np.zeros(1 << len(indep), dtype=bool)
            reach[0] = True
            for q in range(self.n):
                step = reach.copy()
                active = np.flatnonzero(reach)
                sx_q, sz_q = sx_list[q], sz_list[q]
                for p_col, s_bit in ((1, sx_q), (2, sx_q ^ sz_q), (3, sz_q)):
                    if probs[q, p_col] > 0.0 and s_bit != 0:
                        step[active ^ s_bit] = True
                reach = step
            target = reach.sum().item()
        if len(self._table) < target:
            warnings.warn(
                f"StabilizerLUTDecoder covered {len(self._table)} of {target} reachable "
                f"syndromes for {self.code.name!r} at default max_weight={self.max_weight}; "
                "pass a larger max_weight to cover higher-weight syndromes.",
                UserWarning,
                stacklevel=3,
            )

    # Populate the syndrome-to-recovery lookup table ordered by increasing Pauli weight.
    def _build_table(self) -> None:
        n = self.n
        hx_i = self.code.h_x.astype(np.int64)
        hz_i = self.code.h_z.astype(np.int64)
        target_syndromes = 1 << self.code.r
        zero_vec = np.zeros(n, dtype=np.uint8)
        zero_synd = np.zeros(self.num_checks, dtype=np.uint8)
        self._store_recovery(zero_synd, zero_vec, zero_vec)
        if self.code.r == 0:
            return

        max_w = min(n, self.max_weight)
        if n > 10 and self.code.r <= 60:
            indep = self._independent_check_rows()
            full_rows = len(indep) == self.num_checks
            bw = 1 << np.arange(len(indep), dtype=np.int64)
            sx = hz_i[indep].T @ bw
            sz = hx_i[indep].T @ bw
            s_q = np.stack([sx, sx ^ sz, sz], axis=1)
            pauli_xz = ((1, 0), (1, 1), (0, 1))
            seen_ids: set[int] = {0}
            shifts = np.arange(len(indep), dtype=np.int64)
            for weight in range(1, max_w + 1):
                if len(self._table) >= target_syndromes:
                    break
                q_comb = np.array(list(combinations(range(n), weight)), dtype=np.intp)
                p_prod = np.array(list(product((0, 1, 2), repeat=weight)), dtype=np.intp)
                synd_mat = np.zeros((q_comb.shape[0], p_prod.shape[0]), dtype=np.int64)
                for col_k in range(weight):
                    synd_mat ^= s_q[q_comb[:, col_k][:, None], p_prod[:, col_k][None, :]]
                flat_s = synd_mat.ravel()
                uniq_s, first_pos = np.unique(flat_s, return_index=True)
                for order_idx in np.argsort(first_pos):
                    s_val = uniq_s[order_idx].item()
                    if s_val in seen_ids:
                        continue
                    seen_ids.add(s_val)
                    c_idx, p_idx = divmod(first_pos[order_idx].item(), p_prod.shape[0])
                    ex = np.zeros(n, dtype=np.uint8)
                    ez = np.zeros(n, dtype=np.uint8)
                    for q, p_code in zip(
                        q_comb[c_idx].tolist(), p_prod[p_idx].tolist(), strict=True
                    ):
                        xb, zb = pauli_xz[p_code]
                        ex[q] = xb
                        ez[q] = zb
                    synd = (
                        ((s_val >> shifts) & 1).astype(np.uint8)
                        if full_rows
                        else ((hx_i @ ez.astype(np.int64) + hz_i @ ex.astype(np.int64)) % 2).astype(
                            np.uint8
                        )
                    )
                    self._store_recovery(synd, ex, ez)
                    if len(self._table) >= target_syndromes:
                        break
            return

        comb_limit = min(max_w, 3) if n <= 10 else max_w
        for weight in range(1, comb_limit + 1):
            if len(self._table) >= target_syndromes:
                break
            for qubits in combinations(range(n), weight):
                if len(self._table) >= target_syndromes:
                    break
                for paulis in product(((1, 0), (1, 1), (0, 1)), repeat=weight):
                    ex = np.zeros(n, dtype=np.uint8)
                    ez = np.zeros(n, dtype=np.uint8)
                    for q, (xb, zb) in zip(qubits, paulis, strict=True):
                        ex[q] = xb
                        ez[q] = zb
                    synd = ((hx_i @ ez.astype(np.int64) + hz_i @ ex.astype(np.int64)) % 2).astype(
                        np.uint8
                    )
                    if synd.tobytes() not in self._table:
                        self._store_recovery(synd, ex, ez)

        if n <= 10 and max_w > 3 and len(self._table) < target_syndromes:
            idx_all = np.arange(1 << (2 * n), dtype=np.int64)[:, None]
            ex_all = ((idx_all >> np.arange(n, dtype=np.int64)[None, :]) & 1).astype(np.uint8)
            ez_all = ((idx_all >> np.arange(n, 2 * n, dtype=np.int64)[None, :]) & 1).astype(
                np.uint8
            )
            wt_all = np.sum(ex_all | ez_all, axis=1)
            mask_w = (wt_all >= 4) & (wt_all <= max_w)
            ex_rem, ez_rem, wt_rem = ex_all[mask_w], ez_all[mask_w], wt_all[mask_w]
            synd_rem = (
                (ez_rem.astype(np.int64) @ hx_i.T + ex_rem.astype(np.int64) @ hz_i.T) % 2
            ).astype(np.uint8)
            s_ids = _syndrome_group_ids(synd_rem)
            order = np.lexsort((np.arange(wt_rem.size), wt_rem, s_ids))
            first = np.ones(order.size, dtype=bool)
            first[1:] = s_ids[order][1:] != s_ids[order][:-1]
            for pos in order[first]:
                if synd_rem[pos].tobytes() not in self._table:
                    self._store_recovery(synd_rem[pos], ex_rem[pos].copy(), ez_rem[pos].copy())
                    if len(self._table) >= target_syndromes:
                        break

    # Populate the lookup table with the exact coset maximum-likelihood recovery per syndrome.
    def _build_coset_ml_table(
        self,
        pauli_probs: tuple[float, float, float, float] | ArrayLike,
    ) -> None:
        """Enumerate all 4^n Pauli errors and pick, per syndrome, the most probable coset.

        Two errors with the same syndrome lie in the same coset $E\\mathcal{S}$ iff they have the
        same commutation pattern with every logical operator, so the key
        (syndrome, logical signature) identifies the coset exactly.
        """
        n = self.n
        probs = _coerce_pauli_probs(pauli_probs, n)

        total = 1 << (2 * n)
        idx = np.arange(total, dtype=np.int64)[:, None]
        ex = ((idx >> np.arange(n, dtype=np.int64)[None, :]) & 1).astype(np.uint8)
        ez = ((idx >> np.arange(n, 2 * n, dtype=np.int64)[None, :]) & 1).astype(np.uint8)

        # Probability of each error: (x, z) -> column of (p_I, p_X, p_Y, p_Z).
        col = np.array([[0, 3], [1, 2]], dtype=np.int64)[ex, ez]  # shape (total, n)
        err_prob = np.prod(probs[np.arange(n)[None, :], col], axis=1)

        synd_u8 = compute_syndrome(self.code.h_x, self.code.h_z, ex, ez)
        indep = self._independent_check_rows()
        synd_key = _syndrome_group_ids(synd_u8[:, indep])

        rx, rz = ex.astype(np.int64), ez.astype(np.int64)
        xb, zb = self.code.x_bar.astype(np.int64), self.code.z_bar.astype(np.int64)
        sig = np.hstack(
            [
                (rx @ xb[:, n:].T + rz @ xb[:, :n].T) % 2,
                (rx @ zb[:, n:].T + rz @ zb[:, :n].T) % 2,
            ]
        )
        sig_key = sig @ (1 << np.arange(sig.shape[1], dtype=np.int64))
        coset_key = synd_key * (1 << sig.shape[1]) + sig_key

        groups, inv = np.unique(coset_key, return_inverse=True)
        coset_prob = np.bincount(inv, weights=err_prob, minlength=groups.size)
        # Most probable member of each coset serves as its representative recovery.
        order = np.lexsort((-err_prob, inv))
        first = np.ones(order.size, dtype=bool)
        first[1:] = inv[order][1:] != inv[order][:-1]
        rep = order[first]  # aligned with `groups`
        group_synd = groups >> sig.shape[1]
        order2 = np.lexsort((-coset_prob, group_synd))
        best = np.ones(order2.size, dtype=bool)
        best[1:] = group_synd[order2][1:] != group_synd[order2][:-1]

        for g in order2[best]:
            e = rep[g]
            self._store_recovery(synd_u8[e], ex[e].copy(), ez[e].copy())

    # Populate the lookup table with the most probable single error E per syndrome (MPE).
    def _build_mpe_table(
        self,
        pauli_probs: tuple[float, float, float, float] | ArrayLike,
    ) -> NDArray[np.float64]:
        n = self.n
        probs = _coerce_pauli_probs(pauli_probs, n)
        if np.any(probs[:, 0] <= 0.0):
            raise ValueError("pauli_probs requires p_I > 0.")
        cost_mat = np.zeros((n, 4), dtype=np.float64)
        with np.errstate(divide="ignore"):
            ratio = probs[:, 1:] / probs[:, :1]
            cost_mat[:, 1:] = np.where(probs[:, 1:] == 0.0, np.inf, -np.log(ratio))

        max_w = min(n, self.max_weight)
        if n <= 10 and max_w >= n:
            total = 1 << (2 * n)
            idx_all = np.arange(total, dtype=np.int64)[:, None]
            ex = ((idx_all >> np.arange(n, dtype=np.int64)[None, :]) & 1).astype(np.uint8)
            ez = ((idx_all >> np.arange(n, 2 * n, dtype=np.int64)[None, :]) & 1).astype(np.uint8)
            col = np.array([[0, 3], [1, 2]], dtype=np.int64)[ex, ez]
            raw_cost = cost_mat[np.arange(n)[None, :], col].sum(axis=1)
            err_cost_arr = np.where(np.isfinite(raw_cost), np.round(raw_cost, 12), np.inf)
            wt_all = np.sum(ex | ez, axis=1)
            synd_u8 = compute_syndrome(self.code.h_x, self.code.h_z, ex, ez)
            s_ids = _syndrome_group_ids(synd_u8)
            order = np.lexsort((np.arange(total), wt_all, err_cost_arr, s_ids))
            first = np.ones(order.size, dtype=bool)
            first[1:] = s_ids[order][1:] != s_ids[order][:-1]
            for pos in order[first]:
                self._store_recovery(synd_u8[pos], ex[pos].copy(), ez[pos].copy())
            return probs

        if np.any(probs[:, 1:] > probs[:, :1] + 1e-12):
            raise ValueError(
                "Bounded-weight MPE decoding (n > 10 or max_weight < n) requires "
                "p_I >= max(p_X, p_Y, p_Z)."
            )
        hx_i = self.code.h_x.astype(np.int64)
        hz_i = self.code.h_z.astype(np.int64)
        c_q = cost_mat[:, 1:4]
        zero_vec = np.zeros(n, dtype=np.uint8)
        zero_synd = np.zeros(self.num_checks, dtype=np.uint8)
        self._store_recovery(zero_synd, zero_vec, zero_vec)
        if self.code.r == 0:
            return probs
        pauli_xz = ((1, 0), (1, 1), (0, 1))

        if self.code.r <= 60:
            indep = self._independent_check_rows()
            full_rows = len(indep) == self.num_checks
            bw = 1 << np.arange(len(indep), dtype=np.int64)
            sx = hz_i[indep].T @ bw
            sz = hx_i[indep].T @ bw
            s_q = np.stack([sx, sx ^ sz, sz], axis=1)
            shifts = np.arange(len(indep), dtype=np.int64)
            best_cost_id: dict[int, float] = {0: 0.0}
            for weight in range(1, max_w + 1):
                q_comb = np.array(list(combinations(range(n), weight)), dtype=np.intp)
                p_prod = np.array(list(product((0, 1, 2), repeat=weight)), dtype=np.intp)
                synd_mat = np.zeros((q_comb.shape[0], p_prod.shape[0]), dtype=np.int64)
                cost_shell = np.zeros((q_comb.shape[0], p_prod.shape[0]), dtype=np.float64)
                for col_k in range(weight):
                    synd_mat ^= s_q[q_comb[:, col_k][:, None], p_prod[:, col_k][None, :]]
                    cost_shell += c_q[q_comb[:, col_k][:, None], p_prod[:, col_k][None, :]]
                flat_s = synd_mat.ravel()
                flat_c = cost_shell.ravel()
                fin = np.flatnonzero(np.isfinite(flat_c))
                if fin.size == 0:
                    continue
                fin_s = flat_s[fin]
                fin_c = np.round(flat_c[fin], 12)
                ord_w = np.lexsort((fin, fin_c, fin_s))
                first_w = np.ones(ord_w.size, dtype=bool)
                first_w[1:] = fin_s[ord_w][1:] != fin_s[ord_w][:-1]
                for k_pos in ord_w[first_w]:
                    s_val = fin_s[k_pos].item()
                    pos_flat = fin[k_pos].item()
                    err_cost = flat_c[pos_flat].item()
                    prev = best_cost_id.get(s_val)
                    if prev is None or err_cost < prev - 1e-12:
                        best_cost_id[s_val] = err_cost
                        c_idx, p_idx = divmod(pos_flat, p_prod.shape[0])
                        ex = np.zeros(n, dtype=np.uint8)
                        ez = np.zeros(n, dtype=np.uint8)
                        for q, p_code in zip(
                            q_comb[c_idx].tolist(), p_prod[p_idx].tolist(), strict=True
                        ):
                            xb, zb = pauli_xz[p_code]
                            ex[q] = xb
                            ez[q] = zb
                        synd = (
                            ((s_val >> shifts) & 1).astype(np.uint8)
                            if full_rows
                            else (
                                (hx_i @ ez.astype(np.int64) + hz_i @ ex.astype(np.int64)) % 2
                            ).astype(np.uint8)
                        )
                        self._store_recovery(synd, ex, ez)
            return probs

        best_cost: dict[bytes, float] = {zero_synd.tobytes(): 0.0}
        for weight in range(1, max_w + 1):
            for qubits in combinations(range(n), weight):
                for paulis in product((0, 1, 2), repeat=weight):
                    err_cost = sum(
                        float(c_q[q, p_code]) for q, p_code in zip(qubits, paulis, strict=True)
                    )
                    if not math.isfinite(err_cost):
                        continue
                    ex = np.zeros(n, dtype=np.uint8)
                    ez = np.zeros(n, dtype=np.uint8)
                    for q, p_code in zip(qubits, paulis, strict=True):
                        xb, zb = pauli_xz[p_code]
                        ex[q] = xb
                        ez[q] = zb
                    synd = ((hx_i @ ez.astype(np.int64) + hz_i @ ex.astype(np.int64)) % 2).astype(
                        np.uint8
                    )
                    key = synd.tobytes()
                    prev = best_cost.get(key)
                    if prev is None or err_cost < prev - 1e-12:
                        best_cost[key] = err_cost
                        self._store_recovery(synd, ex, ez)
        return probs

    # Decode a batch of syndromes of shape (shots, m) into recovery arrays (pred_ex, pred_ez).
    def decode_batch(
        self,
        syndromes: NDArray[np.uint8],
    ) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
        """Return (pred_ex, pred_ez) each of shape (shots, n) for the given syndromes."""
        synd_arr = validate_gf2(syndromes, "syndromes")
        if synd_arr.shape[1] != self.num_checks:
            raise ValueError(
                f"syndromes must have {self.num_checks} columns matching code checks, "
                f"got shape {synd_arr.shape}."
            )
        if self.num_checks <= 16:
            idx = synd_arr.astype(np.int64) @ self._bit_weights
            return self._lut_ex[idx].copy(), self._lut_ez[idx].copy()
        shots = synd_arr.shape[0]
        pred_ex = np.zeros((shots, self.n), dtype=np.uint8)
        pred_ez = np.zeros((shots, self.n), dtype=np.uint8)
        for i in range(shots):
            rec = self._table.get(synd_arr[i].tobytes())
            if rec is not None:
                pred_ex[i] = rec[0]
                pred_ez[i] = rec[1]
        return pred_ex, pred_ez

    # Evaluate whether residual errors (res_ex, res_ez) cause a logical word error.
    def evaluate_word_errors(
        self,
        res_ex: NDArray[np.uint8],
        res_ez: NDArray[np.uint8],
    ) -> NDArray[np.bool_]:
        """Return a boolean array of length `shots` (True = logical word error occurred)."""
        return _evaluate_code_word_errors(self.code, res_ex, res_ez)

    # Evaluate per-logical-qubit error indicators of shape (shots, k) for residual errors.
    def evaluate_logical_errors_per_qubit(
        self,
        res_ex: NDArray[np.uint8],
        res_ez: NDArray[np.uint8],
    ) -> NDArray[np.bool_]:
        """Return a (shots, k) boolean array of per-logical-qubit error indicators."""
        return _evaluate_code_logical_errors_per_qubit(self.code, res_ex, res_ez)

    # Evaluate the per-shot Logical QBER fraction in [0, 1] across the k logical qubits.
    def evaluate_qber(
        self,
        res_ex: NDArray[np.uint8],
        res_ez: NDArray[np.uint8],
    ) -> NDArray[np.float64]:
        """Return a 1D float64 array of length `shots` with the fraction of erred logical qubits."""
        per_qubit = self.evaluate_logical_errors_per_qubit(res_ex, res_ez)
        if per_qubit.shape[1] == 0:
            return np.zeros(per_qubit.shape[0], dtype=np.float64)
        return np.asarray(np.mean(per_qubit, axis=1, dtype=np.float64), dtype=np.float64)


# Construct a most-probable-error (MPE) syndrome LUT decoder for homogeneous or per-qubit probs.
def build_mpe_lut(
    code: StabilizerCode,
    pauli_probs: tuple[float, float, float, float] | ArrayLike,
    *,
    max_weight: int | None = None,
) -> StabilizerLUTDecoder:
    """Build a :class:`StabilizerLUTDecoder` choosing the most probable error per syndrome.

    Accepts either an i.i.d. 4-tuple ``(p_I, p_X, p_Y, p_Z)`` or a per-qubit array of shape
    ``(n, 4)``. MPE maximizes $\\Pr(E)$ over single errors $E$. It is *not* maximum-likelihood
    decoding: for degenerate codes the optimal (ML) decoder maximizes the total probability of
    the logical coset instead; see :func:`build_ml_decoder`.
    """
    return StabilizerLUTDecoder(
        code,
        max_weight=max_weight,
        pauli_probs=pauli_probs,
    )


# Construct the exact coset maximum-likelihood (ML) decoder for a Pauli channel (n <= 10).
def build_ml_decoder(
    code: StabilizerCode,
    pauli_probs: tuple[float, float, float, float] | ArrayLike,
) -> StabilizerLUTDecoder:
    """Build the optimal coset maximum-likelihood decoder for an i.i.d. or per-qubit Pauli channel.

    Args:
        code: Analyzed stabilizer code with $n \\le 10$.
        pauli_probs: ``(p_I, p_X, p_Y, p_Z)`` or a per-qubit array of shape ``(n, 4)``.
    """
    return StabilizerLUTDecoder(code, pauli_probs=pauli_probs, ml=True)


__all__ = [
    "StabilizerLUTDecoder",
    "build_ml_decoder",
    "build_mpe_lut",
    "compute_syndrome",
    "pauli_string_to_symplectic",
]
