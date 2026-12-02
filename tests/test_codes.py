"""Stabilizer codes, presets, qLDPC constructions, and Clifford deformations."""

from __future__ import annotations

import numpy as np
import pytest
from qiskit.quantum_info import Pauli, Statevector

from paulicert import (
    PRESETS,
    build_bivariate_bicycle_code,
    build_hypergraph_product_code,
    deform_stabilizer_code,
    encoding_circuit,
    get_preset_code,
)
from paulicert._gf2 import check_sip, estimate_distance_upper_bound

SMALL = {
    "3-1-1-bitflip": (3, 1, 1),
    "5-1-3-perfect": (5, 1, 3),
    "7-1-3-steane": (7, 1, 3),
    "8-3-3-gottesman": (8, 3, 3),
    "9-1-3-shor": (9, 1, 3),
}


# Verify [[n, k, d]] parameters and canonical logical commutation relations on small presets.
@pytest.mark.parametrize(("preset", "nkd"), SMALL.items())
def test_small_presets_parameters_and_logicals(preset: str, nkd: tuple[int, int, int]) -> None:
    assert preset in PRESETS
    code = get_preset_code(preset)
    assert (code.n, code.k, code.d) == nkd
    n = code.n
    hx, hz = code.h_x.astype(int), code.h_z.astype(int)
    xbx, xbz = code.x_bar[:, :n].astype(int), code.x_bar[:, n:].astype(int)
    zbx, zbz = code.z_bar[:, :n].astype(int), code.z_bar[:, n:].astype(int)
    assert np.all((hx @ xbz.T + hz @ xbx.T) % 2 == 0)
    assert np.all((hx @ zbz.T + hz @ zbx.T) % 2 == 0)
    assert np.array_equal((xbx @ zbz.T + xbz @ zbx.T) % 2, np.eye(code.k, dtype=int))


# Verify HGP and bivariate bicycle qLDPC presets, constructors, and distance upper-bound estimation.
def test_qldpc_presets_and_constructors() -> None:
    expected = {
        "58-16-3-hgp": (58, 16, 3, 42),
        "72-12-6-bb": (72, 12, 6, 60),
        "90-8-10-bb": (90, 8, 10, 82),
        "144-12-12-bb": (144, 12, 12, 132),
    }
    for pid, nkdr in expected.items():
        code = get_preset_code(pid)
        assert (code.n, code.k, code.d, code.r) == nkdr
        assert check_sip(code.h_x, code.h_z)
    hgp = build_hypergraph_product_code("1 1 0; 0 1 1", name="[[13,1,3]] surface HGP")
    assert (hgp.n, hgp.k, hgp.d) == (13, 1, 3)
    assert hgp.is_exact_distance
    bb = build_bivariate_bicycle_code(6, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)])
    assert (bb.n, bb.k) == (72, 12)
    assert not bb.is_exact_distance
    assert estimate_distance_upper_bound(bb.h_sym, bb.x_bar, bb.z_bar, num_trials=16) >= 6
    bb_k0 = build_bivariate_bicycle_code(6, 3, [(1, 0), (0, 1), (0, 2)], [(0, 1), (1, 0), (2, 0)])
    assert (bb_k0.k, bb_k0.d) == (0, 0)


# Compute real Pauli expectation values of `code_state` for each label in `labels`.
def _expectations(code_state: Statevector, labels: list[str]) -> np.ndarray:
    return np.array([float(np.real(code_state.expectation_value(Pauli(lbl)))) for lbl in labels])


# Local Sp(2, F_2) Clifford deformations must preserve [[n, k, d]] and group order 3 of SH.
def test_clifford_deformations_preserve_parameters() -> None:
    c5 = get_preset_code("5-1-3-perfect")
    for op in ("I", "H", "S", "HSH", "SH", "HS", "XZ", "XY", "YZ"):
        deformed = deform_stabilizer_code(c5, op)
        deformed_seq = deform_stabilizer_code(c5, [op] * c5.n)
        deformed_map = deform_stabilizer_code(c5, dict.fromkeys(range(c5.n), op))
        assert (deformed.n, deformed.k, deformed.d) == (5, 1, 3)
        assert np.array_equal(deformed.h_x, deformed_seq.h_x)
        assert np.array_equal(deformed.h_z, deformed_seq.h_z)
        assert np.array_equal(deformed.h_x, deformed_map.h_x)
        assert np.array_equal(deformed.h_z, deformed_map.h_z)
        sv = Statevector(encoding_circuit(deformed))
        assert np.allclose(_expectations(sv, deformed.to_pauli_list().to_labels()), 1.0, atol=1e-9)
    # Transposition aliases match their canonical gates identically; xy_code matches HSH/YZ
    assert np.array_equal(
        deform_stabilizer_code(c5, "XY").h_sym, deform_stabilizer_code(c5, "S").h_sym
    )
    assert np.array_equal(
        deform_stabilizer_code(c5, "XZ").h_sym, deform_stabilizer_code(c5, "H").h_sym
    )
    assert np.array_equal(
        deform_stabilizer_code(c5, "xy_code").h_sym, deform_stabilizer_code(c5, "YZ").h_sym
    )
    c_sh3 = deform_stabilizer_code(
        deform_stabilizer_code(deform_stabilizer_code(c5, "SH"), "SH"), "SH"
    )
    assert np.array_equal(c_sh3.h_x, c5.h_x) and np.array_equal(c_sh3.h_z, c5.h_z)


# Validate deformation qubit-key bounds, CSS code_type updates, and strict binary GF(2) parsing.
def test_deform_validation_code_type_and_gf2_parsing() -> None:
    from paulicert import build_stabilizer_code

    steane = get_preset_code("7-1-3-steane")
    shor = get_preset_code("9-1-3-shor")

    # Out-of-range or boolean mapping keys must raise ValueError instead of being silently ignored
    with pytest.raises(ValueError, match="out of range"):
        deform_stabilizer_code(shor, {1: "H", 9: "H"})
    with pytest.raises(ValueError, match="out of range"):
        deform_stabilizer_code(shor, {-1: "H"})
    with pytest.raises(ValueError, match="out of range"):
        deform_stabilizer_code(shor, {True: "H"})

    # Preserving CSS structure under global Hadamard / dual deformation updates code_type accurately
    assert deform_stabilizer_code(steane, "dual").code_type == "dual-css"
    assert deform_stabilizer_code(shor, "hadamard_all").code_type == "nondual-css"
    assert deform_stabilizer_code(steane, "xzzx").code_type == "non-css"

    # GF(2) string inputs must reject non-binary symbols immediately via parse_matrix(..., base=2)
    with pytest.raises(ValueError, match="base=2"):
        build_stabilizer_code(h_x="1 2 0\n0 1 1", code_type="dual-css")


# Reject frustrated generator sets containing -I while accepting harmless +I redundancy.
def test_frustrated_minus_identity_stabilizers_rejected() -> None:
    from paulicert import build_stabilizer_code, from_pauli_list

    # Pairwise-commuting +1 Paulis whose product is -I (empty +1 code space) must be rejected
    with pytest.raises(ValueError, match="-I lies in the stabilizer group"):
        from_pauli_list(["XX", "ZZ", "YY"])
    with pytest.raises(ValueError, match="-I lies in the stabilizer group"):
        from_pauli_list(["IXYI", "IYZI", "IZXI"])

    # Harmless redundant +I generator (g3 = +g1 * g2) remains valid
    steane = get_preset_code("7-1-3-steane")
    hx_red = np.vstack([steane.h_x, steane.h_x[0] ^ steane.h_x[1]])
    hz_red = np.vstack([steane.h_z, steane.h_z[0] ^ steane.h_z[1]])
    c_red = build_stabilizer_code(h_x=hx_red, h_z=hz_red, code_type="non-css", d=3)
    assert (c_red.n, c_red.k, c_red.r, c_red.d) == (7, 1, 6, 3)


# Verify RREF-canonicalized deformation on redundant generators, qiskit_order, and StabilizerState.
def test_deform_redundant_generators_qiskit_order_and_stabilizer_state() -> None:
    from qiskit.quantum_info import PauliList, StabilizerState

    from paulicert import StabilizerCode, build_stabilizer_code, from_pauli_list

    # Redundant +1 generator g3 = +g1 * g2 ("IZX" * "IXZ" = +"IYY") must not crash under {0: "S"}
    # and must be invariant to redundant generator ordering
    c_red = from_pauli_list(["IZX", "IXZ", "IYY"])
    c_red_perm = from_pauli_list(["IYY", "IZX", "IXZ"])
    c_def = deform_stabilizer_code(c_red, {0: "S"})
    c_def_perm = deform_stabilizer_code(c_red_perm, {0: "S"})
    assert (c_def.n, c_def.k, c_def.r) == (3, 1, 2)
    assert c_def.to_stabilizer_state().equiv(c_def_perm.to_stabilizer_state())
    sv_def = Statevector(encoding_circuit(c_def))
    assert np.allclose(_expectations(sv_def, c_def.to_pauli_list().to_labels()), 1.0, atol=1e-9)

    # qiskit_order=False parses textbook left-to-right strings identically to preset Steane
    steane = get_preset_code("7-1-3-steane")
    steane_lr = StabilizerCode.from_pauli_list(
        ["XIIXIXX", "IXIXXIX", "IIXIXXX", "ZIIZIZZ", "IZIZZIZ", "IIZIZZZ"],
        d=3,
        qiskit_order=False,
    )
    assert np.array_equal(steane_lr.h_x, steane.h_x)
    assert np.array_equal(steane_lr.h_z, steane.h_z)
    with pytest.raises(ValueError, match="qiskit_order=False"):
        from_pauli_list(PauliList(["XX", "ZZ"]), qiskit_order=False)

    # StabilizerCode.to_stabilizer_state matches encoding_circuit |0_L> on presets & redundant codes
    for cand in (steane, get_preset_code("8-3-3-gottesman"), c_red):
        st = cand.to_stabilizer_state()
        assert isinstance(st, StabilizerState)
        assert st.equiv(StabilizerState(encoding_circuit(cand)))

    # CSS / non-CSS code_type classification and scalar/bare-string/float validation
    assert steane_lr.code_type == "dual-css"
    assert get_preset_code("3-1-1-bitflip").code_type == "nondual-css"
    assert from_pauli_list(["ZZI", "IZZ"]).code_type == "nondual-css"
    assert from_pauli_list(["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]).code_type == "non-css"
    # NumPy integer keys (e.g. from np.arange / np.nonzero) work in deform_stabilizer_code
    assert np.array_equal(
        deform_stabilizer_code(steane, {np.int64(0): "H"}).h_sym,
        deform_stabilizer_code(steane, {0: "H"}).h_sym,
    )
    with pytest.raises(ValueError, match="out of range"):
        deform_stabilizer_code(steane, {np.bool_(True): "H"})  # type: ignore[dict-item]
    with pytest.raises(ValueError, match="qubit_ops"):
        deform_stabilizer_code(steane, b"HHHHHHH")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="bare str"):
        from_pauli_list("XXXX")
    with pytest.raises(ValueError, match="bare str"):
        from_pauli_list(b"XXXX")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="integer >= 1"):
        from_pauli_list(["XXXX", "ZZZZ"], d=True)
    with pytest.raises(ValueError, match="positive integers"):
        build_bivariate_bicycle_code(True, 3, [(0, 0)], [(0, 0)])
    with pytest.raises(ValueError, match="binary entries"):
        build_stabilizer_code(h_x=[[0.4, 0.9, 0.0], [0.0, 0.4, 0.9]], code_type="dual-css")
    with pytest.raises(ValueError, match="at least 1 physical qubit"):
        from_pauli_list([""])
    # Deforming a k=0 stabilizer-state code (d=0) succeeds without d >= 1 ValueError
    c_k0 = from_pauli_list(["XX", "ZZ"])
    c_k0_def = deform_stabilizer_code(c_k0, "xzzx")
    assert (c_k0_def.n, c_k0_def.k, c_k0_def.r) == (2, 0, 2)
