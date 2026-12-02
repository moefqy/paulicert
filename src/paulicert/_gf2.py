"""Symplectic binary/quaternary matrix algebra, Gottesman standard form, and distance bounds.

Implements the binary symplectic stabilizer formalism (Gottesman, 1997):
- Symplectic map: $I \\mapsto (0,0)$, $X \\mapsto (1,0)$, $Z \\mapsto (0,1)$, $Y \\mapsto (1,1)$.
- Symplectic inner product (commutativity): $(H_X H_Z^T + H_Z H_X^T) \\bmod 2 = 0$.
- Gottesman standard form via two-phase $\\mathbb{F}_2$ Gaussian elimination and column swaps.
- Canonical logical operators $(\\bar{X}, \\bar{Z})$, exact minimum distance $d$ ($n \\le 18$),
  and randomized information-set distance upper bounds ($n > 18$).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

# Mapping from GF(4) integer {0, 1, 2, 3} to binary symplectic pair (x_bit, z_bit).
_GF4_MAP: tuple[tuple[int, int], ...] = (
    (0, 0),  # 0 -> I
    (1, 0),  # 1 -> X
    (0, 1),  # 2 (w) -> Z
    (1, 1),  # 3 (w^2) -> Y
)


# Validate and convert an input array into a 2D binary GF(2) matrix with entries in {0, 1}.
def validate_gf2(matrix: ArrayLike, name: str = "matrix") -> NDArray[np.uint8]:
    """Coerce and validate a 2D binary matrix over GF(2)."""
    raw = np.asarray(matrix)
    if raw.ndim != 2:
        raise ValueError(f"{name} must be a 2D array, got shape {raw.shape}.")
    if (
        raw.dtype.kind not in ("i", "u", "b", "f")
        or not np.all(np.isfinite(raw))
        or not np.all((raw == 0) | (raw == 1))
    ):
        raise ValueError(f"{name} must contain only binary entries in {{0, 1}}.")
    return raw.astype(np.uint8)


# Validate and convert an input array into a 2D GF(4) matrix with entries in {0, 1, 2, 3}.
def validate_gf4(matrix: ArrayLike, name: str = "matrix") -> NDArray[np.uint8]:
    """Coerce and validate a 2D matrix over GF(4) encoded as integers {0, 1, 2, 3}."""
    raw = np.asarray(matrix)
    if raw.ndim != 2:
        raise ValueError(f"{name} must be a 2D array, got shape {raw.shape}.")
    if (
        raw.dtype.kind not in ("i", "u", "b", "f")
        or not np.all(np.isfinite(raw))
        or not np.all((raw == 0) | (raw == 1) | (raw == 2) | (raw == 3))
    ):
        raise ValueError(f"{name} must contain only GF(4) entries in {{0, 1, 2, 3}}.")
    return raw.astype(np.uint8)


# Parse a whitespace/comma/semicolon-delimited matrix string into a 2D array.
def parse_matrix(text: str, base: int = 4) -> NDArray[np.uint8]:
    """Parse a multiline or semicolon-separated text representation of a GF(2) or GF(4) matrix."""
    raw_lines = text.replace(";", "\n").strip().splitlines()
    lines = [line.strip() for line in raw_lines if line.strip()]
    if not lines:
        raise ValueError("Matrix text is empty.")
    rows: list[list[int]] = []
    for line in lines:
        tokens = [tok for tok in line.replace(",", " ").split() if tok]
        row: list[int] = []
        for tok in tokens:
            lv = tok.lower()
            if lv in ("0", "i"):
                row.append(0)
            elif lv in ("1", "x"):
                row.append(1)
            elif base == 4 and lv in ("2", "w", "ω", "z"):
                row.append(2)
            elif base == 4 and lv in ("3", "w2", "w^2", "ω2", "ω²", "y"):
                row.append(3)
            else:
                raise ValueError(f"Unrecognized matrix token {tok!r} for base={base}.")
        rows.append(row)
    col_len = len(rows[0])
    if any(len(r) != col_len for r in rows):
        raise ValueError("Matrix has ragged rows with inconsistent column counts.")
    return np.asarray(rows, dtype=np.uint8)


# Pack a 2D binary uint8 matrix into endian-safe 64-bit integer words along columns.
def _pack_gf2(mat: NDArray[np.uint8]) -> NDArray[np.uint64]:
    """Pack a 2D binary uint8 array (rows, cols) into native-endian uint64 bit-words."""
    cols = mat.shape[1]
    pad = (-cols) % 64
    padded = np.pad(mat, ((0, 0), (0, pad))) if pad else mat
    le_words = np.ascontiguousarray(np.packbits(padded, axis=1, bitorder="little")).view("<u8")
    return np.asarray(le_words, dtype=np.uint64)


# Unpack 64-bit integer words back into a 2D binary uint8 matrix of width `cols`.
def _unpack_gf2(packed: NDArray[np.uint64], cols: int) -> NDArray[np.uint8]:
    """Unpack native-endian uint64 bit-words back into a (rows, cols) uint8 binary array."""
    le_bytes = np.asarray(packed, dtype="<u8").view(np.uint8)
    out = np.unpackbits(le_bytes, axis=1, bitorder="little")[:, :cols]
    return np.ascontiguousarray(out, dtype=np.uint8)


# Compute the Reduced Row Echelon Form (RREF) and pivot column indices over GF(2).
def rref_gf2(matrix: ArrayLike) -> tuple[NDArray[np.uint8], list[int]]:
    """Perform Gauss-Jordan elimination over GF(2), returning (full_rref, pivot_cols)."""
    mat = validate_gf2(matrix, "matrix")
    rows, cols = mat.shape
    if rows == 0 or cols == 0:
        return mat.copy(), []

    packed = _pack_gf2(mat)
    pivot_cols: list[int] = []
    pivot_row = 0

    for col in range(cols):
        if pivot_row >= rows:
            break
        word = col >> 6
        bit = np.uint64(1 << (col & 63))
        col_mask = (packed[:, word] & bit) != 0
        candidates = np.nonzero(col_mask[pivot_row:])[0]
        if candidates.size == 0:
            continue
        found = pivot_row + int(candidates[0])
        if found != pivot_row:
            packed[[pivot_row, found]] = packed[[found, pivot_row]]
            col_mask[pivot_row], col_mask[found] = col_mask[found], col_mask[pivot_row]
        pivot_cols.append(col)
        col_mask[pivot_row] = False
        if np.any(col_mask):
            packed[col_mask] ^= packed[pivot_row]
        pivot_row += 1

    return _unpack_gf2(packed, cols), pivot_cols


# Compute the rank of a binary matrix over GF(2).
def rank_gf2(matrix: ArrayLike) -> int:
    """Return the GF(2) rank via forward-only bit-packed elimination."""
    mat = validate_gf2(matrix, "matrix")
    rows, cols = mat.shape
    if rows == 0 or cols == 0:
        return 0

    packed = _pack_gf2(mat)
    pivot_row = 0
    for col in range(cols):
        if pivot_row >= rows:
            break
        word = col >> 6
        bit = np.uint64(1 << (col & 63))
        sub = (packed[pivot_row:, word] & bit) != 0
        candidates = np.nonzero(sub)[0]
        if candidates.size == 0:
            continue
        rel = int(candidates[0])
        if rel != 0:
            found = pivot_row + rel
            packed[[pivot_row, found]] = packed[[found, pivot_row]]
            sub[0], sub[rel] = sub[rel], sub[0]
        sub[0] = False
        if np.any(sub):
            packed[pivot_row:][sub] ^= packed[pivot_row]
        pivot_row += 1
    return pivot_row


# Compute a basis for the right null space (kernel) of a binary matrix over GF(2).
def kernel_gf2(matrix: ArrayLike) -> NDArray[np.uint8]:
    """Return basis vectors v (as rows) satisfying M @ v == 0 (mod 2)."""
    mat = validate_gf2(matrix, "matrix")
    _, cols = mat.shape
    if mat.shape[0] == 0:
        return np.eye(cols, dtype=np.uint8)
    rref, pivot_cols = rref_gf2(mat)
    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(cols) if c not in pivot_set]
    basis: list[NDArray[np.uint8]] = []
    for fc in free_cols:
        v = np.zeros(cols, dtype=np.uint8)
        v[fc] = 1
        for idx, pc in enumerate(pivot_cols):
            v[pc] = rref[idx, fc]
        basis.append(v)
    if not basis:
        return np.zeros((0, cols), dtype=np.uint8)
    return np.vstack(basis).astype(np.uint8)


# Horizontally concatenate H_X and H_Z into a single (m x 2n) binary symplectic matrix [H_X | H_Z].
def build_symplectic(h_x: ArrayLike, h_z: ArrayLike) -> NDArray[np.uint8]:
    """Build the full symplectic parity-check matrix H = [H_X | H_Z]."""
    hx = validate_gf2(h_x, "h_x")
    hz = validate_gf2(h_z, "h_z")
    if hx.shape != hz.shape:
        raise ValueError(f"h_x and h_z must have identical shape, got {hx.shape} vs {hz.shape}.")
    return np.hstack([hx, hz]).astype(np.uint8)


# Assemble CSS parity-check matrices into block-diagonal form H_X = [Hx; 0], H_Z = [0; Hz].
def build_block_diag(
    h_x: ArrayLike,
    h_z: ArrayLike,
) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
    """Build full symplectic blocks (H_X_full, H_Z_full) for a CSS code."""
    hx = validate_gf2(h_x, "h_x")
    hz = validate_gf2(h_z, "h_z")
    if hx.shape[1] != hz.shape[1]:
        raise ValueError(
            f"h_x and h_z must have equal column counts, got {hx.shape[1]} and {hz.shape[1]}."
        )
    mx, n = hx.shape
    mz = hz.shape[0]
    hx_full = np.vstack([hx, np.zeros((mz, n), dtype=np.uint8)])
    hz_full = np.vstack([np.zeros((mx, n), dtype=np.uint8), hz])
    return hx_full, hz_full


# Convert a GF(4) generator matrix (0->I, 1->X, 2/w->Z, 3/w2->Y) to binary symplectic (H_X, H_Z).
def gf4_to_symplectic(
    g_matrix: ArrayLike | str,
) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
    """Convert an (m x n) GF(4) matrix into binary (H_X, H_Z) matrices of shape (m, n)."""
    g = parse_matrix(g_matrix) if isinstance(g_matrix, str) else validate_gf4(g_matrix, "g_matrix")
    m, n = g.shape
    hx = np.zeros((m, n), dtype=np.uint8)
    hz = np.zeros((m, n), dtype=np.uint8)
    for i in range(m):
        for j in range(n):
            x_bit, z_bit = _GF4_MAP[int(g[i, j])]
            hx[i, j] = x_bit
            hz[i, j] = z_bit
    return hx, hz


# Check that all stabilizer generators in H = [H_X | H_Z] mutually commute (SIP == 0 mod 2).
def check_sip(h_x: ArrayLike, h_z: ArrayLike) -> bool:
    """Verify the symplectic inner product condition (H_X @ H_Z.T + H_Z @ H_X.T) mod 2 == 0."""
    hx = validate_gf2(h_x, "h_x").astype(np.int64)
    hz = validate_gf2(h_z, "h_z").astype(np.int64)
    if hx.shape != hz.shape:
        raise ValueError(f"h_x and h_z must have identical shape, got {hx.shape} vs {hz.shape}.")
    sip = (hx @ hz.T + hz @ hx.T) % 2
    return bool(np.all(sip == 0))


# Compute code parameters (n, k, r) from assembled (m x n) binary matrices H_X and H_Z.
def compute_nkr(h_x: ArrayLike, h_z: ArrayLike) -> tuple[int, int, int]:
    """Return (n, k, r) where n is physical qubits, r = rank([H_X | H_Z]), and k = n - r."""
    h_sym = build_symplectic(h_x, h_z)
    n: int = h_sym.shape[1] // 2
    r = rank_gf2(h_sym)
    k = n - r
    return n, k, r


@dataclass(frozen=True)
class StandardFormResult:
    """Gottesman standard-form decomposition of a stabilizer generator matrix (Gottesman, 1997).

    Attributes:
        r: Rank of the $H_X$ pivot block.
        s: Rank of the residual $H_Z$ pivot block ($n - k - r$).
        k: Number of encoded logical qubits ($n - r - s$).
        n: Number of physical qubits.
        col_perm: Qubit column permutation of length $n$.
        hx_st: Standard-form $H_X$ matrix of shape $(m, n)$.
        hz_st: Standard-form $H_Z$ matrix of shape $(m, n)$.
        blocks: Extracted block submatrices ``{A1, A2, B, C1, C2, D1, E2}``.
        phases: Sign bits ($0 \\mapsto +1,\\; 1 \\mapsto -1$) of the standard-form rows in the
            group generated by the original unsigned Pauli rows (Aaronson & Gottesman, 2004).
    """

    r: int
    s: int
    k: int
    n: int
    col_perm: list[int]
    hx_st: NDArray[np.uint8]
    hz_st: NDArray[np.uint8]
    blocks: dict[str, NDArray[np.uint8]]
    phases: NDArray[np.uint8] | None = None


# Compute the sign bit (0 -> +1, 1 -> -1) of P(x1, z1) * P(x2, z2) = (-1)^s P(x1^x2, z1^z2).
def _pauli_row_mult_sign(
    x1: NDArray[np.uint8],
    z1: NDArray[np.uint8],
    x2: NDArray[np.uint8],
    z2: NDArray[np.uint8],
) -> int:
    """Return 1 if P(x1,z1) * P(x2,z2) == -P(x1^x2, z1^z2), else 0 (Aaronson & Gottesman, 2004)."""
    x1i = x1.astype(np.int64)
    z1i = z1.astype(np.int64)
    x2i = x2.astype(np.int64)
    z2i = z2.astype(np.int64)
    x3i = x1i ^ x2i
    z3i = z1i ^ z2i
    exp_i = int(np.sum(x1i * z1i + x2i * z2i + 2 * z1i * x2i - x3i * z3i)) % 4
    return 1 if exp_i == 2 else 0


# Reduce (H_X, H_Z) to Gottesman standard form via two-phase symplectic Gaussian elimination.
def to_standard_form(h_x: ArrayLike, h_z: ArrayLike) -> StandardFormResult:
    """Transform (H_X, H_Z) into Gottesman standard form with column permutation tracking."""
    hx = validate_gf2(h_x, "h_x").copy()
    hz = validate_gf2(h_z, "h_z").copy()
    if hx.shape != hz.shape:
        raise ValueError(f"h_x and h_z must have identical shape, got {hx.shape} vs {hz.shape}.")
    m, n = hx.shape
    col_perm = list(range(n))
    phases = np.zeros(m, dtype=np.uint8)

    # Apply column permutation to hx, hz, and track the cumulative physical qubit order.
    def _apply_col_perm(order: list[int]) -> None:
        nonlocal hx, hz, col_perm
        hx = hx[:, order]
        hz = hz[:, order]
        col_perm = [col_perm[c] for c in order]

    # Phase 1: RREF on H_X block
    pivot_row = 0
    x_pivot_cols: list[int] = []
    for col in range(n):
        if pivot_row >= m:
            break
        candidates = np.nonzero(hx[pivot_row:, col])[0]
        if candidates.size == 0:
            continue
        found = pivot_row + int(candidates[0])
        if found != pivot_row:
            hx[[pivot_row, found]] = hx[[found, pivot_row]]
            hz[[pivot_row, found]] = hz[[found, pivot_row]]
            phases[[pivot_row, found]] = phases[[found, pivot_row]]
        x_pivot_cols.append(col)
        for row in range(m):
            if row != pivot_row and hx[row, col] == 1:
                phases[row] ^= phases[pivot_row] ^ _pauli_row_mult_sign(
                    hx[row], hz[row], hx[pivot_row], hz[pivot_row]
                )
                hx[row] ^= hx[pivot_row]
                hz[row] ^= hz[pivot_row]
        pivot_row += 1

    r = len(x_pivot_cols)
    x_free_cols = [c for c in range(n) if c not in x_pivot_cols]
    _apply_col_perm(x_pivot_cols + x_free_cols)

    # Phase 2: RREF on H_Z for zero-H_X rows (rows r..m-1, columns r..n-1)
    pivot_row2 = r
    z_pivot_cols: list[int] = []
    for col in range(r, n):
        if pivot_row2 >= m:
            break
        candidates = np.nonzero(hz[pivot_row2:, col])[0]
        if candidates.size == 0:
            continue
        found = pivot_row2 + int(candidates[0])
        if found != pivot_row2:
            hx[[pivot_row2, found]] = hx[[found, pivot_row2]]
            hz[[pivot_row2, found]] = hz[[found, pivot_row2]]
            phases[[pivot_row2, found]] = phases[[found, pivot_row2]]
        z_pivot_cols.append(col)
        for row in range(m):
            if row != pivot_row2 and hz[row, col] == 1:
                phases[row] ^= phases[pivot_row2] ^ _pauli_row_mult_sign(
                    hx[row], hz[row], hx[pivot_row2], hz[pivot_row2]
                )
                hx[row] ^= hx[pivot_row2]
                hz[row] ^= hz[pivot_row2]
        pivot_row2 += 1

    s = len(z_pivot_cols)
    k = n - r - s
    z_free_cols = [c for c in range(r, n) if c not in z_pivot_cols]
    _apply_col_perm(list(range(r)) + z_pivot_cols + z_free_cols)

    top_hx = hx[:r, :]
    top_hz = hz[:r, :]
    bot_hz = hz[r : r + s, :]

    blocks: dict[str, NDArray[np.uint8]] = {
        "A1": top_hx[:, r : r + s].copy(),
        "A2": top_hx[:, r + s : n].copy(),
        "B": top_hz[:, :r].copy(),
        "C1": top_hz[:, r : r + s].copy(),
        "C2": top_hz[:, r + s : n].copy(),
        "D1": bot_hz[:, :r].copy(),
        "E2": bot_hz[:, r + s : n].copy(),
    }
    return StandardFormResult(
        r=r,
        s=s,
        k=k,
        n=n,
        col_perm=col_perm,
        hx_st=hx,
        hz_st=hz,
        blocks=blocks,
        phases=phases,
    )


# Derive the k logical X_bar and Z_bar operators from the Gottesman standard form.
def derive_logicals(sf: StandardFormResult) -> dict[str, NDArray[np.uint8]]:
    """Compute logical operators (X_bar, Z_bar) in both physical and standard-form qubit order."""
    r, s, k, n = sf.r, sf.s, sf.k, sf.n
    a2 = sf.blocks["A2"]
    c1 = sf.blocks["C1"]
    c2 = sf.blocks["C2"]
    e2 = sf.blocks["E2"]

    a2_t = a2.T.copy()  # (k, r)
    c2_t = c2.T.copy()  # (k, r)
    e2_t = e2.T.copy() if s > 0 else np.zeros((k, 0), dtype=np.uint8)  # (k, s)
    c1_t = c1.T.copy() if s > 0 else np.zeros((0, r), dtype=np.uint8)  # (s, r)

    z_kr = np.zeros((k, r), dtype=np.uint8)
    z_ks = np.zeros((k, s), dtype=np.uint8)
    z_kk = np.zeros((k, k), dtype=np.uint8)
    i_k = np.eye(k, dtype=np.uint8)

    if s > 0:
        prod = e2_t.astype(np.int64) @ c1_t.astype(np.int64) + c2_t.astype(np.int64)
        z_corr_x = (prod % 2).astype(np.uint8)
    else:
        z_corr_x = c2_t.copy()

    x_bar_st = np.hstack([z_kr, e2_t, i_k, z_corr_x, z_ks, z_kk]).astype(np.uint8)
    z_bar_st = np.hstack([z_kr, z_ks, z_kk, a2_t, z_ks, i_k]).astype(np.uint8)

    # Map standard-form logical symplectic operators back to original physical qubit order.
    def _unpermute(mat: NDArray[np.uint8]) -> NDArray[np.uint8]:
        out = np.zeros((k, 2 * n), dtype=np.uint8)
        for i, orig_q in enumerate(sf.col_perm):
            out[:, orig_q] = mat[:, i]
            out[:, orig_q + n] = mat[:, i + n]
        return out

    return {
        "X_bar": _unpermute(x_bar_st),
        "Z_bar": _unpermute(z_bar_st),
        "X_bar_st": x_bar_st,
        "Z_bar_st": z_bar_st,
    }


# Generate all 2^m linear combinations of the rows of a binary matrix over GF(2).
def _generate_combinations(matrix: NDArray[np.uint8]) -> NDArray[np.uint8]:
    """Return an array of shape (2^m, cols) containing all GF(2) row combinations."""
    non_zero_rows = [row for row in matrix if np.any(row)]
    m = len(non_zero_rows)
    cols = matrix.shape[1]
    if m == 0:
        return np.zeros((1, cols), dtype=np.uint8)
    basis = np.vstack(non_zero_rows).astype(np.uint8)
    num_combs = 1 << m
    indices = np.arange(num_combs, dtype=np.int64)[:, None]
    bits = ((indices >> np.arange(m, dtype=np.int64)) & 1).astype(np.int64)
    return ((bits @ basis.astype(np.int64)) % 2).astype(np.uint8)


# Compute the exact code distance d = min { wt(E) : E in N(S) \ S } over all logical cosets.
def compute_distance(
    h_basis: ArrayLike,
    x_bar: ArrayLike,
    z_bar: ArrayLike,
) -> int:
    """Compute the true minimum weight d of any non-trivial logical operator in N(S) \\ S.

    Note:
        Enumerates $2^{r + 2k} = 2^{n+k}$ coset elements; intended for small codes ($n \\le 18$).
        For larger codes ($n > 18$), use :func:`estimate_distance_upper_bound`.
    """
    h_mat = validate_gf2(h_basis, "h_basis")
    xb = validate_gf2(x_bar, "x_bar")
    zb = validate_gf2(z_bar, "z_bar")
    n = h_mat.shape[1] // 2 if h_mat.shape[0] > 0 else xb.shape[1] // 2
    k = xb.shape[0]
    if k == 0:
        return 0

    rref_h, pivots = rref_gf2(h_mat)
    stabilizers = _generate_combinations(rref_h[: len(pivots)])
    logical_gens = np.vstack([xb, zb]).astype(np.uint8)
    num_cosets = 1 << logical_gens.shape[0]
    min_distance = n

    for coset_idx in range(1, num_cosets):
        rep = np.zeros(2 * n, dtype=np.uint8)
        for j in range(logical_gens.shape[0]):
            if (coset_idx >> j) & 1:
                rep ^= logical_gens[j]
        coset_elements = stabilizers ^ rep
        x_part = coset_elements[:, :n]
        z_part = coset_elements[:, n:]
        weights = np.sum((x_part | z_part), axis=1)
        min_w = int(np.min(weights))
        if min_w < min_distance:
            min_distance = min_w

    return min_distance


# Estimate a polynomial-time upper bound on code distance d via randomized information-set RREF.
def estimate_distance_upper_bound(
    h_basis: ArrayLike,
    x_bar: ArrayLike,
    z_bar: ArrayLike,
    *,
    num_trials: int = 32,
    seed: int = 42,
) -> int:
    """Compute a rigorous upper bound $d_{\\mathrm{ub}} \\ge d$ in $O(\\text{trials} \\cdot n^3)$.

    Uses randomized column-permuted $\\mathbb{F}_2$ Gaussian elimination (information-set
    reduction of logical coset representatives in $N(\\mathcal{S}) \\setminus \\mathcal{S}$).
    Every candidate vector produced lies strictly in a non-trivial logical coset, guaranteeing
    that its symplectic weight is a valid upper bound on the minimum distance $d$.
    """
    h_mat = validate_gf2(h_basis, "h_basis")
    xb = validate_gf2(x_bar, "x_bar")
    zb = validate_gf2(z_bar, "z_bar")
    n = h_mat.shape[1] // 2 if h_mat.shape[0] > 0 else xb.shape[1] // 2
    k = xb.shape[0]
    if k == 0:
        return 0

    rref_h, pivots = rref_gf2(h_mat)
    indep_h = rref_h[: len(pivots)]
    logical_gens = np.vstack([xb, zb]).astype(np.uint8)

    # Initial upper bound from the canonical logical generators themselves
    x_part = logical_gens[:, :n]
    z_part = logical_gens[:, n:]
    best_d = int(np.min(np.sum((x_part | z_part) != 0, axis=1)))
    if indep_h.shape[0] == 0:
        return best_d

    rng = np.random.default_rng(seed)
    for _ in range(max(1, num_trials)):
        q_perm = rng.permutation(n)
        sym_perm = np.concatenate([q_perm, q_perm + n])
        h_perm = indep_h[:, sym_perm]
        h_rref, piv_cols = rref_gf2(h_perm)
        log_perm = logical_gens[:, sym_perm].copy()

        for row_idx, pcol in enumerate(piv_cols):
            mask = log_perm[:, pcol] == 1
            if np.any(mask):
                log_perm[mask] ^= h_rref[row_idx]

        log_rref, _ = rref_gf2(log_perm)
        for cand_mat in (log_perm, log_rref):
            lx = cand_mat[:, :n]
            lz = cand_mat[:, n:]
            weights = np.sum((lx | lz) != 0, axis=1)
            nonzero_weights = weights[weights > 0]
            if nonzero_weights.size > 0:
                trial_min = int(np.min(nonzero_weights))
                if trial_min < best_d:
                    best_d = trial_min

    return best_d
