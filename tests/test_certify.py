"""Certificate (pauli_exact) and exact logical channels (logical_channel).

Reference values come from an independent dense-matrix prototype (full 4^n Kraus expansion).
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit.quantum_info import Chi, Kraus, SuperOp

from paulicert import (
    CHANNEL_FAMILIES,
    amplitude_damping,
    block_logical_error_rate,
    depolarizing,
    get_preset_code,
    logical_channel,
    pauli_channel,
    pauli_exact,
    pauli_twirl,
    phase_damping,
)
from paulicert._gf2 import rank_gf2

P = 0.01


# Single-qubit coherent rotation about (X + Z)/sqrt(2) at twirled error probability p.
def coherent_xz(p: float) -> Kraus:
    th = math.asin(math.sqrt(p))
    ax = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
    return Kraus([math.cos(th) * np.eye(2) - 1j * math.sin(th) * ax])


FAMILIES = {
    "coherent_x": CHANNEL_FAMILIES["coherent_x"],
    "coherent_z": CHANNEL_FAMILIES["coherent_z"],
    "coherent_xz": coherent_xz,
    "amplitude_damping": amplitude_damping,
    "phase_damping": phase_damping,
}

# (code, channel, certified exact, #witnesses, min witness weight, true/PTA infidelity at p=0.01)
TABLE = [
    ("5-1-3-perfect", "coherent_x", True, 0, None, 1.0),
    ("5-1-3-perfect", "coherent_z", True, 0, None, 1.0),
    ("5-1-3-perfect", "coherent_xz", False, 15, 4, 1.73935),
    ("5-1-3-perfect", "amplitude_damping", True, 0, None, 1.0),
    ("5-1-3-perfect", "phase_damping", True, 0, None, 1.0),
    ("7-1-3-steane", "coherent_x", False, 7, 4, 2.93323),
    ("7-1-3-steane", "coherent_z", False, 7, 4, 2.93323),
    ("7-1-3-steane", "coherent_xz", False, 63, 4, 2.16570),
    ("7-1-3-steane", "amplitude_damping", False, 7, 4, 1.00002),
    ("7-1-3-steane", "phase_damping", True, 0, None, 1.0),
    ("9-1-3-shor", "coherent_x", False, 3, 6, 1.02605),
    ("9-1-3-shor", "coherent_z", False, 63, 2, 8.52734),
]


# Verify exactness certificates, witness counts, and gap values across the reference table.
@pytest.mark.parametrize(("preset", "channel", "exact", "nwit", "minw", "gap"), TABLE)
def test_verified_table(
    preset: str, channel: str, exact: bool, nwit: int, minw: int | None, gap: float
) -> None:
    code = get_preset_code(preset)
    ch = FAMILIES[channel](P)
    cert = pauli_exact(code, ch)
    assert cert.exact is exact
    assert cert.num_witnesses == nwit
    assert cert.min_witness_weight == minw
    lc = logical_channel(code, ch)
    assert lc.gap == pytest.approx(gap, rel=2e-5)
    if exact:  # the certificate is a proof: equality to numerical precision
        assert lc.infidelity == pytest.approx(lc.twirled_infidelity, rel=1e-8)
    assert lc.superop.is_cptp(atol=1e-8)


# Returned witnesses must lie in the stabilizer group, respect A_q, and be sorted by weight.
def test_witnesses_are_stabilizers_inside_the_coherent_sets() -> None:
    code = get_preset_code("7-1-3-steane")
    cert = pauli_exact(code, CHANNEL_FAMILIES["coherent_x"](P))
    assert cert.coherent_sets == ("IX",) * 7
    n = code.n
    h = np.hstack([code.h_x, code.h_z]).astype(int)
    for g in cert.witnesses.astype(int):
        assert not g[n:].any()  # pure X, as A_q = {I, X}
        # g commutes with every generator and lies in their span
        assert np.all((h[:, :n] @ g[n:] + h[:, n:] @ g[:n]) % 2 == 0)
        assert rank_gf2(np.vstack([h, g])) == rank_gf2(h)
    weights = [np.count_nonzero(g[:n] | g[n:]) for g in cert.witnesses]
    assert weights == sorted(weights) and weights[0] == cert.min_witness_weight


# Zero physical noise produces the exact identity logical superoperator with zero infidelity.
def test_noiseless_logical_channel_is_identity() -> None:
    for preset in ("5-1-3-perfect", "8-3-3-gottesman"):
        code = get_preset_code(preset)
        lc = logical_channel(code, depolarizing(0.0))
        assert np.allclose(lc.superop.data, np.eye(4**code.k), atol=1e-10)
        assert lc.infidelity == pytest.approx(0.0, abs=1e-12)


# For a Pauli channel the logical channel is a logical Pauli channel equal to the PTA one.
@pytest.mark.parametrize("decoder", ["min_weight", "mpe", "ml"])
def test_pauli_channel_logical_channel_matches_engine(decoder: str) -> None:
    code = get_preset_code("7-1-3-steane")
    ch = pauli_channel(0.02, 0.005, 0.03)
    lc = logical_channel(code, ch, decoder=decoder)
    assert lc.gap == pytest.approx(1.0, rel=1e-9)
    chi = np.asarray(Chi(lc.superop).data) / 2
    assert np.allclose(chi - np.diag(np.diag(chi)), 0.0, atol=1e-10)
    engine = block_logical_error_rate(
        code, lambda p: pauli_channel(0.02, 0.005, 0.03), [0.5], decoder=decoder
    )[0]
    assert lc.infidelity == pytest.approx(engine, rel=1e-8)


# Twirling only an information set of qubits restores exactness (Steane, coherent X).
def test_partial_twirl_per_qubit_channels() -> None:
    code = get_preset_code("7-1-3-steane")
    ch = CHANNEL_FAMILIES["coherent_x"](P)
    twirled = pauli_channel(*pauli_twirl(ch)[1:])

    # Replace `ch` by its Pauli twirl on the selected subset of data qubits.
    def mixed(qubits: set[int]) -> list[SuperOp | Kraus]:
        return [twirled if q in qubits else ch for q in range(code.n)]

    good, bad = mixed({0, 1, 2}), mixed({0, 1, 3})
    assert pauli_exact(code, good).exact
    assert not pauli_exact(code, bad).exact
    assert logical_channel(code, good).gap == pytest.approx(1.0, rel=1e-8)
    assert logical_channel(code, bad).gap == pytest.approx(1.276, rel=1e-3)


# Validate per-qubit channel length checks, n <= 10 guard, and large-code Pauli fast path.
def test_input_validation() -> None:
    c5 = get_preset_code("5-1-3-perfect")
    with pytest.raises(ValueError, match="per-qubit"):
        pauli_exact(c5, [depolarizing(0.1)] * 4)
    with pytest.raises(ValueError, match="per-qubit"):
        logical_channel(c5, [depolarizing(0.1)] * 4)
    with pytest.raises(ValueError, match="n <= 10"):
        logical_channel(get_preset_code("58-16-3-hgp"), depolarizing(0.1))
    # Pauli channels are trivially exact, even for large codes.
    assert pauli_exact(get_preset_code("144-12-12-bb"), depolarizing(0.1)).exact


# Equal mixture of X and Z rotations with non-group coherent support A_q = {I, X, Z}.
def mixed_rotation(p: float) -> Kraus:
    """Half X rotation, half Z rotation: A = {I, X, Z}, which is not a group."""
    th = math.asin(math.sqrt(p))
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    z = np.diag([1.0, -1.0]).astype(complex)
    c, s_ = math.cos(th), math.sin(th)
    return Kraus(
        [(c * np.eye(2) - 1j * s_ * x) / math.sqrt(2), (c * np.eye(2) - 1j * s_ * z) / math.sqrt(2)]
    )


# Exhaustively enumerate the stabilizer group to count witnesses and minimum witness weight.
def _brute_force(code, masks):  # type: ignore[no-untyped-def]
    """Enumerate the whole stabilizer group (independent reference implementation)."""
    from itertools import product

    n = code.n
    gens = np.hstack([code.h_x, code.h_z]).astype(int)
    found = set()
    for c in product((0, 1), repeat=gens.shape[0]):
        g = (np.array(c) @ gens) % 2
        if not g.any():
            continue
        idx = np.array([[0, 3], [1, 2]])[g[:n], g[n:]]
        if all(masks[q][idx[q]] for q in range(n)):
            found.add(tuple(g))
    weights = [np.count_nonzero(np.array(g[:n]) | np.array(g[n:])) for g in found]
    return len(found), (min(weights) if weights else None)


# Subspace witness intersection must match exhaustive stabilizer enumeration across channels.
@pytest.mark.parametrize(
    "preset", ["5-1-3-perfect", "7-1-3-steane", "8-3-3-gottesman", "9-1-3-shor"]
)
@pytest.mark.parametrize(
    "make",
    [
        lambda n: CHANNEL_FAMILIES["coherent_z"](P),
        lambda n: coherent_xz(P),
        lambda n: mixed_rotation(P),  # non-group branch
        lambda n: [
            amplitude_damping(P) if q % 2 else CHANNEL_FAMILIES["coherent_x"](P) for q in range(n)
        ],
        lambda n: [phase_damping(P) if q < 3 else mixed_rotation(P) for q in range(n)],
    ],
)
def test_subspace_method_matches_brute_force(preset: str, make) -> None:  # type: ignore[no-untyped-def]
    from paulicert.certify import _channel_masks

    code = get_preset_code(preset)
    ch = make(code.n)
    res = pauli_exact(code, ch)
    count, minw = _brute_force(code, _channel_masks(code, ch, 1e-10))
    assert res.num_witnesses == count
    assert res.min_witness_weight == minw
    assert res.exact is (count == 0)


# Non-group coherent support A_q = {I, X, Z} must preserve exactness soundness on [[5, 1, 3]].
def test_mixed_rotation_is_non_group_and_certificate_still_sound() -> None:
    code = get_preset_code("5-1-3-perfect")
    res = pauli_exact(code, mixed_rotation(P))
    assert res.coherent_sets[0] == "IXZ"
    lc = logical_channel(code, mixed_rotation(P))
    if res.exact:
        assert lc.gap == pytest.approx(1.0, rel=1e-8)


# Twirling the returned qubits must make the certificate pass AND the logical channel exact.
@pytest.mark.parametrize(
    ("preset", "channel", "size", "minimal"),
    [
        ("7-1-3-steane", "coherent_x", 3, True),
        ("7-1-3-steane", "amplitude_damping", 3, True),
        ("9-1-3-shor", "coherent_z", 6, True),
        ("5-1-3-perfect", "coherent_xz", 2, True),
        ("5-1-3-perfect", "amplitude_damping", 0, True),
    ],
)
def test_minimal_twirl_set_restores_exactness(
    preset: str, channel: str, size: int | None, minimal: bool
) -> None:
    from paulicert import minimal_twirl_set

    code = get_preset_code(preset)
    ch = FAMILIES[channel](P)
    ts = minimal_twirl_set(code, ch)
    if size is not None:
        assert len(ts.qubits) == size
    assert ts.provably_minimal is minimal
    twirled = pauli_channel(*pauli_twirl(ch)[1:])
    mixed = [twirled if q in ts.qubits else ch for q in range(code.n)]
    assert pauli_exact(code, mixed).exact
    if ts.qubits:
        assert logical_channel(code, mixed).gap == pytest.approx(1.0, rel=1e-8)
    if minimal and ts.qubits:  # no smaller subset can work
        from itertools import combinations

        for t in combinations(range(code.n), len(ts.qubits) - 1):
            trial = [twirled if q in t else ch for q in range(code.n)]
            assert not pauli_exact(code, trial).exact


# Bit-packed certification and minimal twirl extraction must run well under 5 s on [[144, 12, 12]].
def test_scales_to_the_gross_code() -> None:
    import time

    from paulicert import minimal_twirl_set

    gross = get_preset_code("144-12-12-bb")
    t0 = time.perf_counter()
    res = pauli_exact(gross, amplitude_damping(P))
    ts = minimal_twirl_set(gross, amplitude_damping(P))
    assert time.perf_counter() - t0 < 5.0
    # CSS code + Z-type coherence: witnesses are exactly the Z-type stabilizers.
    assert res.witness_space_dim == 66 == len(ts.qubits)
    assert res.num_witnesses == 2**66 - 1
    assert ts.provably_minimal


# Checkerboard Hadamard deformation on the [[9, 1, 3]] surface code eliminates all Z witnesses.
def test_custom_rotated_surface_and_xzzx_deformation() -> None:
    from paulicert import deform_stabilizer_code, from_pauli_list

    # Build a 9-qubit Qiskit-order Pauli label from X and Z support indices.
    def _label(xs: tuple[int, ...] = (), zs: tuple[int, ...] = ()) -> str:
        chars = ["I"] * 9
        for q in xs:
            chars[8 - q] = "X"
        for q in zs:
            chars[8 - q] = "Z"
        return "".join(chars)

    surf = from_pauli_list(
        [
            _label(xs=(0, 1, 3, 4)),
            _label(xs=(4, 5, 7, 8)),
            _label(xs=(1, 2)),
            _label(xs=(6, 7)),
            _label(zs=(1, 2, 4, 5)),
            _label(zs=(3, 4, 6, 7)),
            _label(zs=(0, 3)),
            _label(zs=(5, 8)),
        ],
        name="[[9,1,3]] Rotated Surface",
    )
    assert (surf.n, surf.k, surf.d) == (9, 1, 3)

    ch = CHANNEL_FAMILIES["coherent_z"](P)
    cert_css = pauli_exact(surf, ch)
    assert not cert_css.exact
    assert cert_css.num_witnesses == 15
    # Default min_weight and mpe decoders must automatically cover all 256 syndromes
    lc_mw = logical_channel(surf, ch)
    lc_mpe = logical_channel(surf, ch, decoder="mpe")
    assert lc_mw.gap > 2.5
    assert lc_mpe.gap > 2.5

    # Checkerboard Hadamard deformation turns it into the XZZX surface code: zero Z witnesses
    xzzx = deform_stabilizer_code(surf, {1: "H", 3: "H", 5: "H", 7: "H"})
    assert (xzzx.n, xzzx.k, xzzx.d) == (9, 1, 3)
    cert_xzzx = pauli_exact(xzzx, ch)
    assert cert_xzzx.exact
    assert cert_xzzx.num_witnesses == 0
    assert logical_channel(xzzx, ch).gap == pytest.approx(1.0, rel=1e-8)


# XZZX deformation on [[108, 8, 10]] BB slashes coherent-Z witness dimension from 50 to 2.
def test_custom_qldpc_bb108_and_xzzx_deformation() -> None:
    from paulicert import build_bivariate_bicycle_code, deform_stabilizer_code, minimal_twirl_set

    bb108 = build_bivariate_bicycle_code(
        9, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], d=10, name="[[108,8,10]] BB"
    )
    assert (bb108.n, bb108.k, bb108.d) == (108, 8, 10)
    ch = CHANNEL_FAMILIES["coherent_z"](P)
    assert pauli_exact(bb108, ch).witness_space_dim == 50

    bb108_xzzx = deform_stabilizer_code(bb108, "xzzx")
    cert = pauli_exact(bb108_xzzx, ch)
    ts = minimal_twirl_set(bb108_xzzx, ch)
    assert not cert.exact
    assert cert.witness_space_dim == 2
    assert len(ts.qubits) == 2
    assert ts.provably_minimal
    twirled = pauli_channel(*pauli_twirl(ch)[1:])
    mixed = [twirled if q in ts.qubits else ch for q in range(bb108_xzzx.n)]
    assert pauli_exact(bb108_xzzx, mixed).exact


# Verify witness filtering and exact hitting-set minimality on non-group coherent channels.
def test_nongroup_zero_witness_minimal_twirl_set_consistency() -> None:
    """Non-group A_q with 0 filtered witnesses in W must yield an empty minimal_twirl_set."""
    from qiskit.quantum_info import SuperOp

    from paulicert import coherent_rotation, from_pauli_list, minimal_twirl_set

    code = from_pauli_list(["YYYY"], name="YYYY-only")
    ch_mix = SuperOp(
        0.5 * SuperOp(coherent_rotation("X", 0.3)).data
        + 0.5 * SuperOp(coherent_rotation("Z", 0.3)).data
    )
    cert = pauli_exact(code, ch_mix, full_channel=False)
    assert cert.exact is True
    assert cert.witness_space_dim == 1
    assert cert.num_witnesses == 0
    ts = minimal_twirl_set(code, ch_mix, full_channel=False)
    assert ts.qubits == ()
    assert ts.provably_minimal is True
    assert ts.witness_space_dim == 1 == cert.witness_space_dim
    assert logical_channel(code, ch_mix).gap == pytest.approx(1.0, rel=1e-9)

    # Non-group ["IIYY", "ZZII"] under 0.5 Rx + 0.5 Rz has 1 witness (ZZII on {2, 3}): twirl 1 qubit
    code_1w = from_pauli_list(["IIYY", "ZZII"], name="IIYY-ZZII")
    cert_1w = pauli_exact(code_1w, ch_mix)
    assert cert_1w.num_witnesses == 1
    ts_1w = minimal_twirl_set(code_1w, ch_mix)
    assert len(ts_1w.qubits) == 1 and ts_1w.qubits[0] in (2, 3)
    assert ts_1w.provably_minimal is True
    tw_mix = pauli_channel(*pauli_twirl(ch_mix)[1:])
    assert pauli_exact(code_1w, [tw_mix if q in ts_1w.qubits else ch_mix for q in range(4)]).exact


# Verify full_channel=True normalizer witnesses N(S) ∩ L and zero-Choi-distance selective twirling.
def test_full_channel_exactness_and_selective_twirling() -> None:
    """full_channel=True intersects N(S) ∩ L to certify Lambda == Lambda_PTA (D_Choi == 0)."""
    from paulicert import (
        build_bivariate_bicycle_code,
        coherent_rotation,
        minimal_twirl_set,
    )

    c5 = get_preset_code("5-1-3-perfect")
    ch = coherent_rotation("X", 0.15)
    cert_diag = pauli_exact(c5, ch, full_channel=False)
    cert_full = pauli_exact(c5, ch, full_channel=True)
    assert cert_diag.exact is True
    assert cert_full.exact is False
    assert cert_full.witness_space_dim == 1
    assert cert_full.min_witness_weight == 5  # logical X_bar = XXXXX

    lc = logical_channel(c5, ch)
    assert lc.gap == pytest.approx(1.0, rel=1e-9)
    assert lc.choi_distance > 1e-6

    ts = minimal_twirl_set(c5, ch, full_channel=True)
    assert ts.provably_minimal is True
    assert len(ts.qubits) == 1
    tw = pauli_channel(*pauli_twirl(ch)[1:])
    mixed = [tw if q in ts.qubits else ch for q in range(5)]
    assert pauli_exact(c5, mixed, full_channel=True).exact is True
    assert logical_channel(c5, mixed).choi_distance < 1e-13

    # [[144, 12, 12]] gross code: N(S) ∩ Z adds k=12 logical Z operators to 66 Z stabilizers
    gross = get_preset_code("144-12-12-bb")
    ch_z = coherent_rotation("Z", 0.1)
    assert pauli_exact(gross, ch_z, full_channel=False).witness_space_dim == 66
    assert pauli_exact(gross, ch_z, full_channel=True).witness_space_dim == 78

    # Edge case k = 0: full_channel=True equals full_channel=False
    k0 = build_bivariate_bicycle_code(6, 3, [(1, 0), (0, 1), (0, 2)], [(0, 1), (1, 0), (2, 0)])
    assert k0.k == 0
    assert (
        pauli_exact(k0, ch_z, full_channel=True).witness_space_dim
        == pauli_exact(k0, ch_z, full_channel=False).witness_space_dim
    )

    # Non-group channel with dim(S ∩ L) = 1 but 0 surviving witnesses keeps witness_space_dim == 1,
    # and non-CPTP channels raise ValueError
    from qiskit.quantum_info import Kraus

    from paulicert import from_pauli_list

    y4 = from_pauli_list(["YYYY"])
    ch_ng = mixed_rotation(P)
    assert pauli_exact(y4, ch_ng).witness_space_dim == 1
    assert minimal_twirl_set(y4, ch_ng) == minimal_twirl_set(y4, ch_ng).__class__((), True, 1)
    with pytest.raises(ValueError, match="CPTP"):
        pauli_exact(y4, Kraus([np.zeros((2, 2))]))


# Validate tol bounds ([0, 0.5), finite, non-bool) and max_witnesses >= 0 in certify.
def test_tol_and_max_witnesses_validation() -> None:
    from paulicert import minimal_twirl_set

    steane = get_preset_code("7-1-3-steane")
    ch = CHANNEL_FAMILIES["coherent_x"](0.02)

    for bad_tol in (float("nan"), float("inf"), float("-inf"), -1e-12, 0.5, 1.0, True):
        with pytest.raises(ValueError, match="tol"):
            pauli_exact(steane, ch, tol=bad_tol)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="tol"):
            minimal_twirl_set(steane, ch, tol=bad_tol)  # type: ignore[arg-type]

    # Exact zero threshold is allowed; max_witnesses=0 counts witnesses without returning rows
    assert pauli_exact(steane, ch, tol=0.0).exact is False
    cert_zero = pauli_exact(steane, ch, max_witnesses=0)
    assert cert_zero.exact is False
    assert cert_zero.num_witnesses == 7 and cert_zero.min_witness_weight == 4
    assert cert_zero.witnesses.shape == (0, 2 * steane.n)

    for bad_mw in (-1, -10, True):
        with pytest.raises(ValueError, match="max_witnesses"):
            pauli_exact(steane, ch, max_witnesses=bad_mw)  # type: ignore[arg-type]
