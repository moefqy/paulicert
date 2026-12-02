"""Stabilizer and qLDPC codes unified under Qiskit's stabilizer formalism.

Provides:
- :class:`StabilizerCode`: Complete $[[n, k, d]]$ specification with native Qiskit
  :class:`~qiskit.quantum_info.PauliList`, :class:`~qiskit.quantum_info.StabilizerState`, and
  :class:`~qiskit.quantum_info.Clifford` tableau methods (zero $2^n$ statevector allocation).
- :func:`build_stabilizer_code` and :func:`from_pauli_list` for general CSS and non-CSS codes.
- :func:`deform_stabilizer_code`: Local Clifford Pauli deformations (e.g. XZZX / Hadamard
  bias tailoring; Tuckett et al., *PRL* 2018; Bonilla Ataides et al., *Nature Commun.* 2021;
  Dua et al., *Nature Commun.* 2024).
- :func:`build_hypergraph_product_code`: Tillich–Zémor hypergraph product (HGP) qLDPC codes
  (Tillich & Zémor, *IEEE Trans. Inf. Theory* 2014).
- :func:`build_bivariate_bicycle_code`: Bravyi et al. (*Nature* 2024) Bivariate Bicycle (BB)
  qLDPC codes ($[[72, 12, 6]]$, $[[90, 8, 10]]$, $[[144, 12, 12]]$).
"""

from __future__ import annotations

import operator
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray
from qiskit.quantum_info import Clifford, PauliList, StabilizerState

from paulicert._gf2 import (
    StandardFormResult,
    build_block_diag,
    build_symplectic,
    check_sip,
    compute_distance,
    compute_nkr,
    derive_logicals,
    estimate_distance_upper_bound,
    gf4_to_symplectic,
    parse_matrix,
    rref_gf2,
    to_standard_form,
    validate_gf2,
)

__all__ = [
    "PRESETS",
    "StabilizerCode",
    "build_bivariate_bicycle_code",
    "build_hypergraph_product_code",
    "build_stabilizer_code",
    "deform_stabilizer_code",
    "from_pauli_list",
    "get_preset_code",
]

# Built-in presets spanning textbook stabilizer codes (Gottesman, 1997) and modern qLDPC codes
# (Tillich & Zémor, 2014; Bravyi et al., Nature 2024).
PRESETS: dict[str, dict[str, Any]] = {
    "3-1-1-bitflip": {
        "id": "3-1-1-bitflip",
        "name": "[[3,1,1]] Bit-flip Code",
        "code_type": "nondual-css",
        "hx": "0 0 0\n0 0 0",
        "hz": "1 1 0\n0 1 1",
        "d": 1,
    },
    "5-1-3-perfect": {
        "id": "5-1-3-perfect",
        "name": "[[5,1,3]] Perfect Code",
        "code_type": "custom",
        "h": "1 w w 1 0\n0 1 w w 1\n1 0 1 w w\nw 1 0 1 w",
        "d": 3,
    },
    "7-1-3-steane": {
        "id": "7-1-3-steane",
        "name": "[[7,1,3]] Steane Code",
        "code_type": "dual-css",
        "hx": "1 0 0 1 0 1 1\n0 1 0 1 1 0 1\n0 0 1 0 1 1 1",
        "d": 3,
    },
    "8-3-3-gottesman": {
        "id": "8-3-3-gottesman",
        "name": "[[8,3,3]] Gottesman Code",
        "code_type": "custom",
        "h": (
            "1 1 1 1 1 1 1 1\n"
            "w w w w w w w w\n"
            "0 1 0 1 w2 w w2 w\n"
            "0 1 w w2 0 1 w w2\n"
            "0 w2 1 w 1 w 0 w2"
        ),
        "d": 3,
    },
    "9-1-3-shor": {
        "id": "9-1-3-shor",
        "name": "[[9,1,3]] Shor Code",
        "code_type": "nondual-css",
        "hx": "1 1 1 1 1 1 0 0 0\n0 0 0 1 1 1 1 1 1",
        "hz": (
            "1 1 0 0 0 0 0 0 0\n"
            "0 1 1 0 0 0 0 0 0\n"
            "0 0 0 1 1 0 0 0 0\n"
            "0 0 0 0 1 1 0 0 0\n"
            "0 0 0 0 0 0 1 1 0\n"
            "0 0 0 0 0 0 0 1 1"
        ),
        "d": 3,
    },
    "58-16-3-hgp": {
        "id": "58-16-3-hgp",
        "name": "[[58,16,3]] Hamming Hypergraph Product Code",
        "code_type": "hgp",
        "h1": "1 0 0 1 0 1 1\n0 1 0 1 1 0 1\n0 0 1 0 1 1 1",
        "d": 3,
    },
    "72-12-6-bb": {
        "id": "72-12-6-bb",
        "name": "[[72,12,6]] Bivariate Bicycle Code",
        "code_type": "bb",
        "ell": 6,
        "m": 6,
        "a_terms": ((3, 0), (0, 1), (0, 2)),
        "b_terms": ((0, 3), (1, 0), (2, 0)),
        "d": 6,
    },
    "90-8-10-bb": {
        "id": "90-8-10-bb",
        "name": "[[90,8,10]] Bivariate Bicycle Code",
        "code_type": "bb",
        "ell": 15,
        "m": 3,
        "a_terms": ((9, 0), (0, 1), (0, 2)),
        "b_terms": ((0, 0), (2, 0), (7, 0)),
        "d": 10,
    },
    "144-12-12-bb": {
        "id": "144-12-12-bb",
        "name": "[[144,12,12]] Gross Bivariate Bicycle Code",
        "code_type": "bb",
        "ell": 12,
        "m": 6,
        "a_terms": ((3, 0), (0, 1), (0, 2)),
        "b_terms": ((0, 3), (1, 0), (2, 0)),
        "d": 12,
    },
}


# Convert binary (hx, hz) blocks (column j = qubit j) into a Qiskit PauliList.
def _symplectic_blocks_to_pauli_list(
    hx: NDArray[np.uint8],
    hz: NDArray[np.uint8],
) -> PauliList:
    """Return the PauliList whose element i has X part ``hx[i]`` and Z part ``hz[i]``.

    Uses Qiskit's qubit order: column ``j`` acts on qubit ``j`` (the ``j``-th character from the
    right of the Qiskit label).
    """
    return PauliList.from_symplectic(np.asarray(hz, dtype=bool), np.asarray(hx, dtype=bool))


@dataclass(frozen=True)
class StabilizerCode:
    """Complete mathematical specification of an $[[n, k, d]]$ stabilizer code.

    All quantum operator and state conversions (:meth:`to_pauli_list`,
    :meth:`logical_x_paulis`, :meth:`logical_z_paulis`, :meth:`to_stabilizer_state`,
    and :meth:`to_encoder_clifford`) use Qiskit's $O(n^2)$ stabilizer tableau primitives
    in :mod:`qiskit.quantum_info` without allocating $2^n$ statevectors.

    Attributes:
        name: Human-readable name of the code (e.g. ``"[[5,1,3]] Perfect Code"``).
        code_type: One of ``"dual-css"``, ``"nondual-css"``, ``"non-css"``, or ``"custom"``.
        h_x: Assembled binary $X$-stabilizer block of shape $(m, n)$.
        h_z: Assembled binary $Z$-stabilizer block of shape $(m, n)$.
        h_sym: Full symplectic matrix $[H_X \\mid H_Z]$ of shape $(m, 2n)$.
        n: Number of physical qubits $n$.
        k: Number of encoded logical qubits $k$.
        r: Number of independent stabilizer generators $r = n - k$.
        d: Code distance $d$ (exact when ``is_exact_distance=True``, upper bound otherwise).
        t: Number of correctable errors $t = \\lfloor (d - 1) / 2 \\rfloor$.
        standard_form: Gottesman standard-form decomposition result.
        x_bar: Logical $\\bar{X}$ operators of shape $(k, 2n)$ in physical qubit order.
        z_bar: Logical $\\bar{Z}$ operators of shape $(k, 2n)$ in physical qubit order.
        x_bar_st: Logical $\\bar{X}$ operators of shape $(k, 2n)$ in standard-form order.
        z_bar_st: Logical $\\bar{Z}$ operators of shape $(k, 2n)$ in standard-form order.
        col_perm: Column permutation applied during standard-form reduction.
        is_permuted: True if ``col_perm`` is not the identity permutation.
        perm_hx: Column-permuted $H_X$ matrix.
        perm_hz: Column-permuted $H_Z$ matrix.
        is_exact_distance: ``True`` if ``d`` is an exact minimum distance (either proven in
            literature or exhaustively verified for $n \\le 18$), ``False`` if estimated via
            :func:`estimate_distance_upper_bound`.
    """

    name: str
    code_type: str
    h_x: NDArray[np.uint8]
    h_z: NDArray[np.uint8]
    h_sym: NDArray[np.uint8]
    n: int
    k: int
    r: int
    d: int
    t: int
    standard_form: StandardFormResult
    x_bar: NDArray[np.uint8]
    z_bar: NDArray[np.uint8]
    x_bar_st: NDArray[np.uint8]
    z_bar_st: NDArray[np.uint8]
    col_perm: list[int]
    is_permuted: bool
    perm_hx: NDArray[np.uint8]
    perm_hz: NDArray[np.uint8]
    is_exact_distance: bool = True

    # Construct a StabilizerCode from a Qiskit PauliList or sequence of Pauli strings.
    @classmethod
    def from_pauli_list(
        cls,
        stabilizers: PauliList | Sequence[str],
        *,
        d: int | None = None,
        name: str | None = None,
        qiskit_order: bool = True,
    ) -> StabilizerCode:
        """Build a :class:`StabilizerCode` from a Qiskit :class:`~qiskit.quantum_info.PauliList`."""
        return from_pauli_list(stabilizers, d=d, name=name, qiskit_order=qiskit_order)

    # Export the stabilizer generators of this code as a Qiskit PauliList.
    def to_pauli_list(self) -> PauliList:
        """Return the $m$ stabilizer generators as a Qiskit ``PauliList``.

        Labels follow Qiskit's qubit order (rightmost character = qubit 0, matching column 0 of
        ``h_x`` and ``h_z``).
        """
        return _symplectic_blocks_to_pauli_list(self.h_x, self.h_z)

    # Export the k logical X_bar operators as a Qiskit PauliList.
    def logical_x_paulis(self) -> PauliList:
        """Return the $k$ logical $\\bar{X}$ operators as a Qiskit ``PauliList``."""
        return _symplectic_blocks_to_pauli_list(
            self.x_bar[:, : self.n],
            self.x_bar[:, self.n :],
        )

    # Export the k logical Z_bar operators as a Qiskit PauliList.
    def logical_z_paulis(self) -> PauliList:
        """Return the $k$ logical $\\bar{Z}$ operators as a Qiskit ``PauliList``."""
        return _symplectic_blocks_to_pauli_list(
            self.z_bar[:, : self.n],
            self.z_bar[:, self.n :],
        )

    # Export the encoded logical zero state |0...0>_L as a Qiskit StabilizerState in O(n^2).
    def to_stabilizer_state(self) -> StabilizerState:
        """Return the logical zero state $|\\overline{0}\\rangle^{\\otimes k}$ as a Qiskit state."""
        _, indep_rows = rref_gf2(self.h_sym.T)
        indep_h = self.h_sym[indep_rows]
        full_sym = np.vstack([indep_h, self.z_bar]).astype(np.uint8)
        pauli_list = _symplectic_blocks_to_pauli_list(
            full_sym[:, : self.n],
            full_sym[:, self.n :],
        )
        return StabilizerState.from_stabilizer_list(pauli_list.to_labels())

    # Export the encoding unitary (physical qubit order) as an n-qubit Qiskit Clifford operator.
    def to_encoder_clifford(self) -> Clifford:
        """Return :func:`paulicert.circuits.encoding_circuit` of this code as a ``Clifford``."""
        from paulicert.circuits import encoding_circuit

        return Clifford(encoding_circuit(self))


# Classify an assembled (hx, hz) stabilizer generator pair as dual-css, nondual-css, or non-css.
def _classify_code_type(hx: NDArray[np.uint8], hz: NDArray[np.uint8]) -> str:
    """Return ``'dual-css'``, ``'nondual-css'``, or ``'non-css'`` from assembled check blocks."""
    is_css = not bool(np.any(np.any(hx, axis=1) & np.any(hz, axis=1)))
    if not is_css:
        return "non-css"
    x_rows = hx[np.any(hx, axis=1)]
    z_rows = hz[np.any(hz, axis=1)]
    if x_rows.shape[0] > 0 and z_rows.shape[0] > 0:
        rx, px = rref_gf2(x_rows)
        rz, pz = rref_gf2(z_rows)
        if len(px) == len(pz) and np.array_equal(rx[: len(px)], rz[: len(pz)]):
            return "dual-css"
    return "nondual-css"


# Construct a StabilizerCode from a Qiskit PauliList or sequence of stabilizer Pauli strings.
def from_pauli_list(
    stabilizers: PauliList | Sequence[str],
    *,
    d: int | None = None,
    name: str | None = None,
    qiskit_order: bool = True,
) -> StabilizerCode:
    """Build an analyzed :class:`StabilizerCode` from a Qiskit ``PauliList`` or Pauli labels.

    By default (``qiskit_order=True``), labels follow Qiskit's convention where the **rightmost**
    character acts on qubit 0, so ``"IIIXZ"`` is $Z_0 X_1$. Pass ``qiskit_order=False`` when
    supplying textbook left-to-right Pauli strings where the **leftmost** character acts on
    qubit 0 (column 0 of ``code.h_x`` and ``code.h_z``). Signed generators (e.g. ``"-XX"``)
    are rejected.
    """
    if isinstance(stabilizers, (str, bytes, bytearray)):
        raise ValueError(
            "stabilizers must be a PauliList or sequence of Pauli strings, not a bare str."
        )
    if isinstance(stabilizers, PauliList):
        if not qiskit_order:
            raise ValueError(
                "qiskit_order=False applies to string sequences; a Qiskit PauliList already uses "
                "Qiskit qubit order."
            )
        pl = stabilizers
    else:
        pl = PauliList(list(stabilizers))
    if len(pl) == 0:
        raise ValueError("stabilizers must be non-empty.")
    if np.any(pl.phase != 0):
        raise ValueError("Only +1-signed stabilizer generators are supported.")
    hx = np.asarray(pl.x, dtype=np.uint8)
    hz = np.asarray(pl.z, dtype=np.uint8)
    if not qiskit_order:
        hx = hx[:, ::-1].copy()
        hz = hz[:, ::-1].copy()
    code = build_stabilizer_code(h_x=hx, h_z=hz, code_type="non-css", d=d, name=name)
    return replace(code, code_type=_classify_code_type(code.h_x, code.h_z))


# Build and validate a StabilizerCode from GF(2) or GF(4) inputs and compute [[n, k, d]].
def build_stabilizer_code(
    h_x: ArrayLike | str | None = None,
    h_z: ArrayLike | str | None = None,
    *,
    h_gf4: ArrayLike | str | None = None,
    code_type: str = "non-css",
    d: int | None = None,
    name: str | None = None,
) -> StabilizerCode:
    """Assemble, validate, and analyze a stabilizer code of any of the 4 supported code types.

    Args:
        h_x: Binary $H_X$ matrix or string (for ``"dual-css"``, ``"nondual-css"``, ``"non-css"``).
        h_z: Binary $H_Z$ matrix or string (for ``"nondual-css"`` and ``"non-css"``).
        h_gf4: Quaternary $\\mathbb{F}_4$ generator matrix or string (for ``"custom"``).
        code_type: One of ``"dual-css"``, ``"nondual-css"``, ``"non-css"``, or ``"custom"``.
        d: Optional known minimum distance $d \\ge 1$. When ``None``, computes exact distance via
            :func:`compute_distance` if $n \\le 18$, or a randomized polynomial-time upper bound via
            :func:`estimate_distance_upper_bound` if $n > 18$ (setting ``is_exact_distance=False``).
        name: Optional human-readable name for the code.
    """
    ctype = code_type.lower().strip()
    if ctype == "custom" or h_gf4 is not None:
        if h_gf4 is None:
            raise ValueError("h_gf4 must be provided when code_type='custom'.")
        hx_assembled, hz_assembled = gf4_to_symplectic(h_gf4)
        ctype = "custom"
    else:
        if h_x is None:
            raise ValueError("h_x must be provided for GF(2) code types.")
        hx_raw = parse_matrix(h_x, base=2) if isinstance(h_x, str) else validate_gf2(h_x, "h_x")
        if ctype == "dual-css":
            if np.any((hx_raw.astype(np.int64) @ hx_raw.astype(np.int64).T) % 2 != 0):
                raise ValueError("Dual-containing CSS code requires H_X @ H_X.T == 0 (mod 2).")
            hx_assembled, hz_assembled = build_block_diag(hx_raw, hx_raw)
        elif ctype == "nondual-css":
            if h_z is None:
                raise ValueError("h_z must be provided when code_type='nondual-css'.")
            hz_raw = parse_matrix(h_z, base=2) if isinstance(h_z, str) else validate_gf2(h_z, "h_z")
            if hx_raw.shape[1] != hz_raw.shape[1]:
                raise ValueError("H_X and H_Z must have the same number of columns.")
            if np.any((hx_raw.astype(np.int64) @ hz_raw.astype(np.int64).T) % 2 != 0):
                raise ValueError("CSS code requires H_X @ H_Z.T == 0 (mod 2).")
            hx_assembled, hz_assembled = build_block_diag(hx_raw, hz_raw)
        elif ctype == "non-css":
            if h_z is None:
                raise ValueError("h_z must be provided when code_type='non-css'.")
            hz_raw = parse_matrix(h_z, base=2) if isinstance(h_z, str) else validate_gf2(h_z, "h_z")
            if hx_raw.shape != hz_raw.shape:
                raise ValueError("Non-CSS code requires H_X and H_Z to have the same shape.")
            hx_assembled, hz_assembled = hx_raw, hz_raw
        else:
            raise ValueError(
                f"Unknown code_type {code_type!r}. "
                "Expected 'dual-css', 'nondual-css', 'non-css', or 'custom'."
            )

    if hx_assembled.shape[1] == 0:
        raise ValueError("Stabilizer code must have at least 1 physical qubit (n >= 1).")
    if not check_sip(hx_assembled, hz_assembled):
        raise ValueError("Stabilizers do not commute: symplectic inner product SIP != 0 (mod 2).")

    n, k, r = compute_nkr(hx_assembled, hz_assembled)
    h_sym = build_symplectic(hx_assembled, hz_assembled)
    rref_h, _ = rref_gf2(h_sym)
    sf = to_standard_form(hx_assembled, hz_assembled)
    if sf.phases is not None and bool(np.any(sf.phases[sf.r + sf.s :] == 1)):
        raise ValueError(
            "Stabilizer generators are inconsistent: -I lies in the stabilizer group "
            "(empty +1 code space)."
        )
    logicals = derive_logicals(sf)

    if d is not None:
        if isinstance(d, bool) or not isinstance(d, (int, np.integer)) or d < 1:
            raise ValueError(f"Distance d must be an integer >= 1, got {d!r}.")
        code_d = operator.index(d)
        exact_d = True
    elif n <= 18 and (r + 2 * k) <= 20:
        code_d = compute_distance(rref_h, logicals["X_bar"], logicals["Z_bar"])
        exact_d = True
    else:
        code_d = estimate_distance_upper_bound(rref_h, logicals["X_bar"], logicals["Z_bar"])
        exact_d = False

    t = max(0, (code_d - 1) // 2)

    is_permuted = any(c != i for i, c in enumerate(sf.col_perm))
    perm_hx = hx_assembled[:, sf.col_perm].copy()
    perm_hz = hz_assembled[:, sf.col_perm].copy()
    code_name = name if name is not None else f"[[{n},{k},{code_d}]] Stabilizer Code"

    return StabilizerCode(
        name=code_name,
        code_type=ctype,
        h_x=hx_assembled,
        h_z=hz_assembled,
        h_sym=h_sym,
        n=n,
        k=k,
        r=r,
        d=code_d,
        t=t,
        standard_form=sf,
        x_bar=logicals["X_bar"],
        z_bar=logicals["Z_bar"],
        x_bar_st=logicals["X_bar_st"],
        z_bar_st=logicals["Z_bar_st"],
        col_perm=sf.col_perm,
        is_permuted=is_permuted,
        perm_hx=perm_hx,
        perm_hz=perm_hz,
        is_exact_distance=exact_d,
    )


# Apply local single-qubit Clifford deformations (e.g. XZZX / Hadamard tailoring) to a code.
def deform_stabilizer_code(
    code: StabilizerCode,
    qubit_ops: str | Sequence[str] | Mapping[int, str] = "xzzx",
    *,
    name: str | None = None,
) -> StabilizerCode:
    """Apply single-qubit Clifford Pauli permutations to `code` (Bonilla Ataides et al., 2021).

    Local Clifford deformations rotate the Pauli axes on selected physical qubits via the
    six elements of $\\mathrm{Sp}(2, \\mathbb{F}_2) \\cong S_3$ while preserving mutual
    stabilizer commutation and minimum distance $[[n, k, d]]$:
    - ``"I"``: Identity $(X, Y, Z) \\mapsto (X, Y, Z)$.
    - ``"H"`` or ``"XZ"``: Hadamard $(X, Y, Z) \\mapsto (Z, Y, X)$ (swaps $X \\leftrightarrow Z$).
    - ``"S"`` or ``"XY"``: Phase $(X, Y, Z) \\mapsto (Y, X, Z)$,
      $z_j \\leftarrow z_j \\oplus x_j$.
    - ``"HSH"`` or ``"YZ"``: $\\sqrt{X}$ $(X, Y, Z) \\mapsto (X, Z, Y)$,
      $x_j \\leftarrow x_j \\oplus z_j$.
    - ``"SH"``: Cyclic $(X, Y, Z) \\mapsto (Z, X, Y)$,
      $(x_j, z_j) \\leftarrow (z_j, x_j \\oplus z_j)$.
    - ``"HS"``: Cyclic $(X, Y, Z) \\mapsto (Y, Z, X)$,
      $(x_j, z_j) \\leftarrow (x_j \\oplus z_j, x_j)$.

    Preset string patterns for ``qubit_ops``:
    - ``"xzzx"``: Applies ``"H"`` ($X \\leftrightarrow Z$) on odd qubits ($j \\equiv 1 \\pmod 2$).
    - ``"hadamard_all"`` or ``"dual"``: Applies ``"H"`` ($X \\leftrightarrow Z$) on all $n$ qubits.
    - ``"xy_code"``: Applies ``"YZ"`` ($Z \\leftrightarrow Y$, i.e. ``"HSH"``) on all $n$ qubits.

    Constructs the $+1$-stabilizer code generated by unsigned $\\mathrm{Sp}(2, \\mathbb{F}_2)$
    Pauli-axis permutations (canonicalizing redundant generators via reduced row-echelon form if
    local Clifford phases frustrate a dependent row).
    """
    n = code.n
    ops_per_qubit: list[str]
    if isinstance(qubit_ops, str):
        preset = qubit_ops.lower().strip()
        if preset == "xzzx":
            ops_per_qubit = ["H" if (j % 2 == 1) else "I" for j in range(n)]
        elif preset in ("hadamard_all", "dual", "h", "xz"):
            ops_per_qubit = ["H"] * n
        elif preset in ("xy_code", "hsh", "yz"):
            ops_per_qubit = ["HSH"] * n
        elif preset in ("s", "xy"):
            ops_per_qubit = ["S"] * n
        elif preset in ("sh",):
            ops_per_qubit = ["SH"] * n
        elif preset in ("hs",):
            ops_per_qubit = ["HS"] * n
        elif preset in ("i",):
            ops_per_qubit = ["I"] * n
        else:
            raise ValueError(
                f"Unknown deformation preset {qubit_ops!r}. "
                "Expected 'xzzx', 'hadamard_all', 'dual', 'xy_code', 'H'/'XZ', 'S'/'XY', "
                "'HSH'/'YZ', 'SH', 'HS', or a sequence/dict of ops."
            )
    elif isinstance(qubit_ops, Mapping):
        norm_map: dict[int, str] = {}
        for q, raw_op in qubit_ops.items():
            if isinstance(q, (bool, np.bool_)) or not isinstance(q, (int, np.integer)):
                raise ValueError(
                    f"Qubit index {q!r} in qubit_ops is out of range for n={n} "
                    f"(expected 0-based indices 0..{n - 1})."
                )
            q_idx = operator.index(q)
            if not (0 <= q_idx < n):
                raise ValueError(
                    f"Qubit index {q!r} in qubit_ops is out of range for n={n} "
                    f"(expected 0-based indices 0..{n - 1})."
                )
            if not isinstance(raw_op, str):
                raise ValueError(f"Gate operation at qubit {q_idx} must be a str, got {raw_op!r}.")
            norm_map[q_idx] = raw_op.upper().strip()
        ops_per_qubit = [norm_map.get(j, "I") for j in range(n)]
    else:
        if isinstance(qubit_ops, (bytes, bytearray)) or not isinstance(qubit_ops, Sequence):
            raise ValueError("qubit_ops must be a preset str, sequence of gate strings, or dict.")
        seq: list[str] = []
        for raw_op in qubit_ops:
            if not isinstance(raw_op, str):
                raise ValueError(f"Each element of qubit_ops must be a str, got {raw_op!r}.")
            seq.append(raw_op.upper().strip())
        if len(seq) != n:
            raise ValueError(f"qubit_ops sequence length must equal n={n}, got {len(seq)}.")
        ops_per_qubit = seq

    # Apply the per-qubit Sp(2, F_2) symplectic column permutations to (hx_in, hz_in).
    def _permute_cols(
        hx_in: NDArray[np.uint8], hz_in: NDArray[np.uint8]
    ) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
        hx_out = hx_in.copy()
        hz_out = hz_in.copy()
        for j, op in enumerate(ops_per_qubit):
            x_col = hx_out[:, j].copy()
            z_col = hz_out[:, j].copy()
            if op == "I":
                continue
            elif op in ("H", "XZ"):
                hx_out[:, j] = z_col
                hz_out[:, j] = x_col
            elif op in ("S", "XY"):
                hz_out[:, j] = (z_col ^ x_col).astype(np.uint8)
            elif op in ("HSH", "YZ"):
                hx_out[:, j] = (x_col ^ z_col).astype(np.uint8)
            elif op == "SH":
                hx_out[:, j] = z_col
                hz_out[:, j] = (x_col ^ z_col).astype(np.uint8)
            elif op == "HS":
                hx_out[:, j] = (x_col ^ z_col).astype(np.uint8)
                hz_out[:, j] = x_col
            else:
                raise ValueError(
                    f"Unsupported single-qubit Clifford deformation {op!r} at qubit {j}. "
                    "Expected 'I', 'H'/'XZ', 'S'/'XY', 'HSH'/'YZ', 'SH', or 'HS'."
                )
        return hx_out, hz_out

    hx_new, hz_new = _permute_cols(code.h_x, code.h_z)
    deformed_name = name if name is not None else f"{code.name} (Deformed)"
    if hx_new.shape[0] > code.r:
        sf_check = to_standard_form(hx_new, hz_new)
        if sf_check.phases is not None and bool(
            np.any(sf_check.phases[sf_check.r + sf_check.s :] == 1)
        ):
            rref_sym, _ = rref_gf2(code.h_sym)
            canon = rref_sym[: code.r]
            hx_new, hz_new = _permute_cols(canon[:, :n], canon[:, n:])
    deformed_type = _classify_code_type(hx_new, hz_new)

    deformed = build_stabilizer_code(
        h_x=hx_new,
        h_z=hz_new,
        code_type="non-css",
        d=code.d if (code.is_exact_distance and code.d >= 1) else None,
        name=deformed_name,
    )
    return replace(deformed, code_type=deformed_type)


# Build a Tillich-Zemor Hypergraph Product (HGP) CSS qLDPC code from binary check matrices H1, H2.
def build_hypergraph_product_code(
    h1: ArrayLike | str,
    h2: ArrayLike | str | None = None,
    *,
    d: int | None = None,
    name: str | None = None,
) -> StabilizerCode:
    """Construct the Tillich–Zémor hypergraph product (HGP) CSS qLDPC code (Tillich & Zémor, 2014).

    Given classical binary parity-check matrices $H_1 \\in \\mathbb{F}_2^{m_1 \\times n_1}$ and
    $H_2 \\in \\mathbb{F}_2^{m_2 \\times n_2}$ (defaulting to $H_2 = H_1$), defines a CSS code on
    $n = n_1 n_2 + m_1 m_2$ physical qubits with check matrices:
    $$H_X = \\left[\\, H_1 \\otimes I_{n_2} \\;\\middle|\\; I_{m_1} \\otimes H_2^T \\,\\right],
      \\qquad
      H_Z = \\left[\\, I_{n_1} \\otimes H_2 \\;\\middle|\\; H_1^T \\otimes I_{m_2} \\,\\right],$$
    which satisfy $H_X H_Z^T = 2(H_1 \\otimes H_2^T) \\equiv 0 \\pmod 2$ identically.
    """
    mat1 = parse_matrix(h1, base=2) if isinstance(h1, str) else validate_gf2(h1, "h1")
    mat2 = (
        mat1.copy()
        if h2 is None
        else (parse_matrix(h2, base=2) if isinstance(h2, str) else validate_gf2(h2, "h2"))
    )
    m1, n1 = mat1.shape
    m2, n2 = mat2.shape

    i_n1 = np.eye(n1, dtype=np.uint8)
    i_n2 = np.eye(n2, dtype=np.uint8)
    i_m1 = np.eye(m1, dtype=np.uint8)
    i_m2 = np.eye(m2, dtype=np.uint8)

    hx_css = np.hstack(
        [
            np.kron(mat1, i_n2).astype(np.uint8),
            np.kron(i_m1, mat2.T).astype(np.uint8),
        ]
    )
    hz_css = np.hstack(
        [
            np.kron(i_n1, mat2).astype(np.uint8),
            np.kron(mat1.T, i_m2).astype(np.uint8),
        ]
    )

    return build_stabilizer_code(
        h_x=hx_css,
        h_z=hz_css,
        code_type="nondual-css",
        d=d,
        name=name,
    )


# Build a cyclic shift matrix S_L of shape (L, L) with entries (S_L)_{i, (i+1) mod L} = 1.
def _cyclic_shift_matrix(length: int, power: int = 1) -> NDArray[np.uint8]:
    """Return the (length x length) circulant shift matrix S^power over GF(2)."""
    mat = np.zeros((length, length), dtype=np.uint8)
    shift = power % length
    for i in range(length):
        mat[i, (i + shift) % length] = 1
    return mat


# Build a Bravyi et al. (Nature 2024) Bivariate Bicycle (BB) CSS qLDPC code.
def build_bivariate_bicycle_code(
    ell: int,
    m: int,
    a_terms: Sequence[tuple[int, int]],
    b_terms: Sequence[tuple[int, int]],
    *,
    d: int | None = None,
    name: str | None = None,
) -> StabilizerCode:
    """Construct a Bivariate Bicycle (BB) qLDPC CSS code (Bravyi et al., *Nature* 2024).

    Over the commutative group algebra $\\mathbb{F}_2[x, y] / (x^\\ell - 1, y^m - 1)$ with
    $x = S_\\ell \\otimes I_m$ and $y = I_\\ell \\otimes S_m$ of size $(\\ell m) \\times (\\ell m)$,
    evaluates the bivariate polynomials:
    $$A(x, y) = \\sum_{(i, j) \\in \\text{a\\_terms}} x^i y^j \\pmod 2,
      \\qquad
      B(x, y) = \\sum_{(i, j) \\in \\text{b\\_terms}} x^i y^j \\pmod 2,$$
    and forms the weight-sparse CSS check matrices $H_X = [A \\mid B]$ and
    $H_Z = [B^T \\mid A^T]$ on $n = 2\\ell m$ physical data qubits.
    """
    if (
        isinstance(ell, bool)
        or isinstance(m, bool)
        or not isinstance(ell, (int, np.integer))
        or not isinstance(m, (int, np.integer))
        or ell < 1
        or m < 1
    ):
        raise ValueError(f"ell and m must be positive integers, got ell={ell!r}, m={m!r}.")
    if not a_terms or not b_terms:
        raise ValueError("a_terms and b_terms must be non-empty sequences of (i, j) exponents.")

    ell_i, m_i = operator.index(ell), operator.index(m)
    dim = ell_i * m_i
    a_mat = np.zeros((dim, dim), dtype=np.uint8)
    for exp_x, exp_y in a_terms:
        if (
            isinstance(exp_x, (bool, np.bool_))
            or isinstance(exp_y, (bool, np.bool_))
            or not isinstance(exp_x, (int, np.integer))
            or not isinstance(exp_y, (int, np.integer))
        ):
            raise ValueError(f"a_terms exponents must be integers, got {(exp_x, exp_y)!r}.")
        term = np.kron(
            _cyclic_shift_matrix(ell_i, operator.index(exp_x)),
            _cyclic_shift_matrix(m_i, operator.index(exp_y)),
        ).astype(np.uint8)
        a_mat ^= term

    b_mat = np.zeros((dim, dim), dtype=np.uint8)
    for exp_x, exp_y in b_terms:
        if (
            isinstance(exp_x, (bool, np.bool_))
            or isinstance(exp_y, (bool, np.bool_))
            or not isinstance(exp_x, (int, np.integer))
            or not isinstance(exp_y, (int, np.integer))
        ):
            raise ValueError(f"b_terms exponents must be integers, got {(exp_x, exp_y)!r}.")
        term = np.kron(
            _cyclic_shift_matrix(ell_i, operator.index(exp_x)),
            _cyclic_shift_matrix(m_i, operator.index(exp_y)),
        ).astype(np.uint8)
        b_mat ^= term

    hx_css = np.hstack([a_mat, b_mat]).astype(np.uint8)
    hz_css = np.hstack([b_mat.T, a_mat.T]).astype(np.uint8)

    return build_stabilizer_code(
        h_x=hx_css,
        h_z=hz_css,
        code_type="nondual-css",
        d=d,
        name=name,
    )


# Load a preset stabilizer or qLDPC code from PRESETS by identifier.
def get_preset_code(preset_id: str) -> StabilizerCode:
    """Return a pre-configured :class:`StabilizerCode` from :data:`PRESETS`."""
    if preset_id not in PRESETS:
        valid = ", ".join(sorted(PRESETS))
        raise ValueError(f"Unknown preset {preset_id!r}. Available presets: {valid}.")
    spec = PRESETS[preset_id]
    ctype = str(spec["code_type"])
    d_val = spec.get("d")
    if ctype == "hgp":
        return build_hypergraph_product_code(
            spec["h1"],
            spec.get("h2"),
            d=d_val,
            name=spec["name"],
        )
    if ctype == "bb":
        return build_bivariate_bicycle_code(
            int(spec["ell"]),
            int(spec["m"]),
            spec["a_terms"],
            spec["b_terms"],
            d=d_val,
            name=spec["name"],
        )
    if ctype == "custom":
        return build_stabilizer_code(
            h_gf4=spec["h"],
            code_type="custom",
            d=d_val,
            name=spec["name"],
        )
    if ctype == "dual-css":
        return build_stabilizer_code(
            h_x=spec["hx"],
            code_type="dual-css",
            d=d_val,
            name=spec["name"],
        )
    hx_parsed = (
        parse_matrix(spec["hx"], base=2)
        if isinstance(spec["hx"], str)
        else validate_gf2(spec["hx"], "hx")
    )
    if ctype == "nondual-css" and not np.any(hx_parsed):
        built = build_stabilizer_code(
            h_x=hx_parsed,
            h_z=spec["hz"],
            code_type="non-css",
            d=d_val,
            name=spec["name"],
        )
        return replace(built, code_type="nondual-css")
    return build_stabilizer_code(
        h_x=spec["hx"],
        h_z=spec["hz"],
        code_type=ctype,
        d=d_val,
        name=spec["name"],
    )
