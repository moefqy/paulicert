"""Cross-validation benchmarks against published QEC literature and independent verification.

Verifies paulicert's algebraic certificates and exact logical channels against closed-form
equations and code tables from:
- Geller & Zhou, PRA 88, 012314 (2013) [arXiv:1305.2021], Eqs. (20)-(22)
- Gutiérrez et al., PRA 94, 042338 (2016) [arXiv:1605.03604], p. 2
- Greenbaum & Dutton, QST 3, 015007 (2017) [arXiv:1612.03908], Eqs. (9)-(10), (A.15)-(A.34)
- Beale et al., PRL 121, 190501 (2018) [arXiv:1805.08802], Theorem 2
- Iverson & Preskill, NJP 22, 073066 (2020) [arXiv:1912.04319], Sec. 3 Eqs. (74)-(87)
- Rahn, Doherty & Mabuchi, PRA 66, 032304 (2002) [quant-ph/0206061]
- Tillich & Zémor, IEEE Trans. Inf. Theory 60, 1193 (2014) [arXiv:0903.0566]
- Iyer & Poulin, IEEE Trans. Inf. Theory 61, 5209 (2015) [arXiv:1310.3235]
- Bonilla Ataides et al., Nat. Commun. 12, 2172 (2021) [arXiv:2009.07851]
- Bravyi et al., Nature 627, 778 (2024) [arXiv:2308.07915], Table 3
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit.quantum_info import PTM, Chi, Kraus, Operator, SuperOp

from paulicert import (
    StabilizerCode,
    StabilizerLUTDecoder,
    amplitude_damping,
    build_bivariate_bicycle_code,
    build_hypergraph_product_code,
    build_stabilizer_code,
    coherent_rotation,
    deform_stabilizer_code,
    depolarizing,
    from_pauli_list,
    get_preset_code,
    logical_channel,
    minimal_twirl_set,
    pauli_channel,
    pauli_exact,
    pauli_twirl,
    thermal_relaxation,
)


# Construct an n-qubit 1D repetition bit-flip code from nearest-neighbor ZZ stabilizers.
def _repetition_bitflip(n: int) -> StabilizerCode:
    stabs = ["I" * i + "ZZ" + "I" * (n - 2 - i) for i in range(n - 1)]
    return from_pauli_list(stabs, name=f"rep-{n}-bitflip")


# Build the Pauli-twirled Kraus channel corresponding to a single-qubit channel `ch`.
def _twirled_channel(ch: SuperOp | Kraus) -> Kraus:
    _, px, py, pz = pauli_twirl(ch)
    return pauli_channel(float(px), float(py), float(pz))


# Verify 3-qubit repetition logical chi matrix against Gutiérrez (2016) & Iverson-Preskill (2020).
@pytest.mark.parametrize("theta", [1e-3, 0.05, 0.25, 0.7])
def test_gutierrez_2016_and_iverson_preskill_rep3_chi(theta: float) -> None:
    """Exact 3-qubit bit-flip chi matrix under R_X(theta) (Gutiérrez 2016 p. 2; IP 2020 Eq. 80)."""
    code = get_preset_code("3-1-1-bitflip")
    lc = logical_channel(code, coherent_rotation("X", theta))
    chi = np.asarray(Chi(lc.superop).data, dtype=np.complex128)
    p = math.sin(theta / 2.0) ** 2
    assert chi[0, 0].real == pytest.approx(
        2.0 * ((1.0 - p) ** 3 + 3.0 * (1.0 - p) ** 2 * p), abs=1e-13
    )
    assert chi[1, 1].real == pytest.approx(2.0 * (p**3 + 3.0 * (1.0 - p) * p**2), abs=1e-13)
    # Trivial syndrome (-2i c^3 s^3) + 3 weight-1 syndromes (+6i c^3 s^3) = +4i [p(1-p)]^(3/2)
    assert chi[0, 1] == pytest.approx(4.0j * (p * (1.0 - p)) ** 1.5, abs=1e-13)
    assert chi[1, 0] == pytest.approx(-chi[0, 1], abs=1e-13)
    assert np.allclose(chi[2:, :], 0.0, atol=1e-13)


# Verify odd-N repetition logical PTM against Iverson-Preskill (2020) and Greenbaum-Dutton (2017).
@pytest.mark.parametrize("n", [3, 5, 7])
def test_iverson_preskill_2020_and_greenbaum_dutton_rep_n(n: int) -> None:
    """Exact odd-N repetition logical PTM under pure coherent R_X(eps) and combined + bit-flip q."""
    code = _repetition_bitflip(n)
    for eps, q in [(0.15, 0.0), (0.35, 0.0), (0.2, 0.03), (0.4, 0.08)]:
        u = Operator(coherent_rotation("X", eps)).data
        x_mat = np.array([[0, 1], [1, 0]], dtype=complex)
        ch = SuperOp(Kraus([math.sqrt(1.0 - q) * u, math.sqrt(q) * (x_mat @ u)]))
        lc = logical_channel(code, ch)
        ptm = np.asarray(PTM(lc.superop).data, dtype=np.complex128).real

        c, s = math.cos(eps / 2.0), math.sin(eps / 2.0)
        p_inc = (1.0 - q) * (s**2) + q * (c**2)
        q_l = sum(
            math.comb(n, k) * (p_inc**k) * ((1.0 - p_inc) ** (n - k))
            for k in range((n + 1) // 2, n + 1)
        )
        delta_l = 2.0 * math.comb(n - 1, (n - 1) // 2) * (((1.0 - 2.0 * q) * c * s) ** n)
        assert lc.infidelity == pytest.approx(q_l, abs=1e-13)
        assert ptm[1, 1] == pytest.approx(1.0, abs=1e-13)
        assert ptm[2, 2] == pytest.approx(1.0 - 2.0 * q_l, abs=1e-13)
        assert ptm[3, 3] == pytest.approx(1.0 - 2.0 * q_l, abs=1e-13)
        assert ptm[3, 2] == pytest.approx(delta_l, abs=1e-13)
        assert ptm[2, 3] == pytest.approx(-delta_l, abs=1e-13)


# Verify T1/T2 thermal relaxation Pauli twirl against Geller & Zhou (PRA 2013, Eqs. 20-22).
def test_geller_zhou_2013_thermal_relaxation_pta() -> None:
    """Geller & Zhou (PRA 2013) Eqs. (20)-(22): exact PTA of T1/T2 thermal relaxation."""
    rng = np.random.default_rng(42)
    for _ in range(30):
        t1 = float(rng.uniform(10.0, 200.0))
        t2 = float(rng.uniform(0.2 * t1, 2.0 * t1))
        t = float(rng.uniform(0.01, 0.5 * t1))
        probs = np.asarray(pauli_twirl(thermal_relaxation(t1, t2, t)), dtype=float)
        px = (1.0 - math.exp(-t / t1)) / 4.0
        pz = 0.5 - px - math.exp(-t / t2) / 2.0
        expected = np.array([1.0 - 2.0 * px - pz, px, px, pz])
        assert np.allclose(probs, expected, atol=1e-14)
    # Eq. (21)-(22): T2 = T1 yields isotropic depolarizing channel (p_X = p_Y = p_Z)
    probs_iso = np.asarray(pauli_twirl(thermal_relaxation(50.0, 50.0, 5.0)), dtype=float)
    assert np.allclose(probs_iso[1:], (1.0 - math.exp(-0.1)) / 4.0, atol=1e-14)


# Verify closed-form logical channels on [[5, 1, 3]], Steane [[7, 1, 3]], and Shor [[9, 1, 3]].
def test_rahn_doherty_mabuchi_and_steane_shor_exact_closed_forms() -> None:
    """Exact closed-form logical channels for [[5,1,3]], [[7,1,3]] Steane, and [[9,1,3]] Shor."""
    # (a) [[5,1,3]] perfect code under symmetric depolarizing noise (RDM 2002)
    c5 = get_preset_code("5-1-3-perfect")
    for p in (0.01, 0.08, 0.1893):
        lc = logical_channel(c5, depolarizing(p))
        q = p / 3.0
        fe = (
            (1.0 - p) ** 5
            + 15.0 * q * (1.0 - p) ** 4
            + 60.0 * (q**3) * (1.0 - p) ** 2
            + 135.0 * (q**4) * (1.0 - p)
            + 45.0 * (q**5)
        )
        assert 1.0 - lc.infidelity == pytest.approx(fe, abs=1e-13)
        chi = np.asarray(Chi(lc.superop).data)
        expected_chi = np.diag([2.0 * fe, *(2.0 * (1.0 - fe) / 3.0 for _ in range(3))])
        assert np.allclose(chi, expected_chi, atol=1e-13)

    # (b) [[7,1,3]] Steane under independent bit-flip p and coherent_x(theta)
    c7 = get_preset_code("7-1-3-steane")
    for p in (0.01, 0.05, 0.15):
        lc = logical_channel(c7, pauli_channel(px=p))
        fe = (
            (1.0 - p) ** 7
            + 7.0 * p * (1.0 - p) ** 6
            + 28.0 * (p**3) * (1.0 - p) ** 4
            + 7.0 * (p**4) * (1.0 - p) ** 3
            + 21.0 * (p**5) * (1.0 - p) ** 2
        )
        assert 1.0 - lc.infidelity == pytest.approx(fe, abs=1e-13)

    for theta in (0.01, 0.15, 0.5):
        lc = logical_channel(c7, coherent_rotation("X", theta))
        c, s = math.cos(theta / 2.0), math.sin(theta / 2.0)
        a0_i = c**7 + 7.0 * (c**3) * (s**4)
        a0_x = 1j * (7.0 * (c**4) * (s**3) + s**7)
        a1_i = -1j * s * (c**6) + 4.0j * (s**3) * (c**4) - 3.0j * (s**5) * (c**2)
        a1_x = -3.0 * (s**2) * (c**5) + 4.0 * (s**4) * (c**3) - (s**6) * c
        inf_exact = abs(a0_x) ** 2 + 7.0 * abs(a1_x) ** 2
        chi_ix_half = a0_i * np.conj(a0_x) + 7.0 * a1_i * np.conj(a1_x)
        chi = np.asarray(Chi(lc.superop).data)
        assert lc.infidelity == pytest.approx(inf_exact, abs=1e-13)
        assert abs(chi[0, 1]) == pytest.approx(2.0 * abs(chi_ix_half), abs=1e-13)

    # (c) [[9,1,3]] Shor under coherent Z(theta) — exact true & PTA closed forms (gap -> 9)
    c9 = get_preset_code("9-1-3-shor")
    for theta in (0.01, 0.08, 0.2):
        lc = logical_channel(c9, coherent_rotation("Z", theta))
        p_true = math.sin(1.5 * theta) ** 2
        inf_true = 3.0 * (p_true**2) * (1.0 - p_true) + p_true**3
        pz = math.sin(theta / 2.0) ** 2
        p_pta = 3.0 * pz * ((1.0 - pz) ** 2) + pz**3
        inf_pta = 3.0 * (p_pta**2) * (1.0 - p_pta) + p_pta**3
        assert lc.infidelity == pytest.approx(inf_true, abs=1e-13)
        assert lc.twirled_infidelity == pytest.approx(inf_pta, abs=1e-13)


# Verify Bravyi et al. (Nature 2024, Table 3) bivariate bicycle code parameters and check weights.
@pytest.mark.parametrize(
    ("ell", "m", "a_terms", "b_terms", "exp_n", "exp_k"),
    [
        (6, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0)), 72, 12),
        (15, 3, ((9, 0), (0, 1), (0, 2)), ((0, 0), (2, 0), (7, 0)), 90, 8),
        (9, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0)), 108, 8),
        (12, 6, ((3, 0), (0, 1), (0, 2)), ((0, 3), (1, 0), (2, 0)), 144, 12),
        (12, 12, ((3, 0), (0, 2), (0, 7)), ((0, 3), (1, 0), (2, 0)), 288, 12),
    ],
)
def test_bravyi_2024_table3_bivariate_bicycle_codes(
    ell: int,
    m: int,
    a_terms: tuple[tuple[int, int], ...],
    b_terms: tuple[tuple[int, int], ...],
    exp_n: int,
    exp_k: int,
) -> None:
    """Bravyi et al. (Nature 2024) Table 3: exact (n, k), weight-6 checks, CSS orthogonality."""
    code = build_bivariate_bicycle_code(ell, m, a_terms, b_terms)
    assert (code.n, code.k) == (exp_n, exp_k)
    hx = code.h_x[np.any(code.h_x, axis=1)]
    hz = code.h_z[np.any(code.h_z, axis=1)]
    assert np.all((hx.astype(int) @ hz.astype(int).T) % 2 == 0)
    assert np.all(hx.sum(axis=1) == 6) and np.all(hz.sum(axis=1) == 6)
    ch_z = coherent_rotation("Z", 0.1)
    assert pauli_exact(code, ch_z, full_channel=False).witness_space_dim == (exp_n - exp_k) // 2
    assert pauli_exact(code, ch_z, full_channel=True).witness_space_dim == (exp_n + exp_k) // 2


# Verify Tillich & Zémor (IEEE TIT 2014) hypergraph-product blocklength and rate formulas.
def test_tillich_zemor_hgp_parameters() -> None:
    """Tillich & Zémor (IEEE TIT 2014): HGP blocklength n1*n2 + r1*r2 and dimension k1*k2."""
    h_ham7 = np.array(
        [[1, 0, 1, 0, 1, 0, 1], [0, 1, 1, 0, 0, 1, 1], [0, 0, 0, 1, 1, 1, 1]], dtype=np.uint8
    )
    h_rep3 = np.array([[1, 1, 0], [0, 1, 1]], dtype=np.uint8)
    c13 = build_hypergraph_product_code(h_rep3, h_rep3)
    assert (c13.n, c13.k) == (13, 1)
    c27 = build_hypergraph_product_code(h_ham7, h_rep3)
    assert (c27.n, c27.k) == (27, 4)


# Verify Iyer & Poulin (IEEE TIT 2015) strict separation between coset ML and MPE decoding.
def test_iyer_poulin_2015_ml_strictly_beats_mpe() -> None:
    """Iyer & Poulin (IEEE TIT 2015): degenerate coset ML strictly beats single-error MPE."""
    steane = get_preset_code("7-1-3-steane")
    ch = pauli_channel(px=0.15, py=0.15, pz=0.01)
    lc_mpe = logical_channel(steane, ch, decoder="mpe")
    lc_ml = logical_channel(steane, ch, decoder="ml")
    assert lc_ml.infidelity < lc_mpe.infidelity - 1e-4


# Cross-check logical_channel against an independent eigen-projector density-matrix calculation.
def test_independent_bruteforce_density_matrix_verification() -> None:
    """Zero-shared-code eigen-projector + Kraus density-matrix verification of logical_channel."""
    rng = np.random.default_rng(12345)

    # Convert a symplectic row (x_row, z_row) into an explicit 2^n x 2^n Kronecker Pauli matrix.
    def symp_to_mat(x_row: np.ndarray, z_row: np.ndarray, n: int) -> np.ndarray:
        mats = []
        for q in range(n - 1, -1, -1):
            x, z = int(x_row[q]), int(z_row[q])
            if (x, z) == (0, 0):
                mats.append(np.eye(2, dtype=complex))
            elif (x, z) == (1, 0):
                mats.append(np.array([[0, 1], [1, 0]], dtype=complex))
            elif (x, z) == (0, 1):
                mats.append(np.array([[1, 0], [0, -1]], dtype=complex))
            else:
                mats.append(np.array([[0, -1j], [1j, 0]], dtype=complex))
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    for code in [
        get_preset_code("3-1-1-bitflip"),
        from_pauli_list(["XXXX", "ZZZZ"]),
        from_pauli_list(["YYYY"]),
        get_preset_code("5-1-3-perfect"),
    ]:
        n, k = code.n, code.k
        dim, d_l = 1 << n, 1 << k
        chs = []
        for _ in range(n):
            mat = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
            q_mat, _ = np.linalg.qr(mat)
            chs.append(SuperOp(Kraus([q_mat[:2, :], q_mat[2:, :]])))

        dec = StabilizerLUTDecoder(code)
        lc = logical_channel(code, chs, decoder=dec)

        gens = [symp_to_mat(code.h_x[i], code.h_z[i], n) for i in range(code.r)]
        p0 = np.eye(dim, dtype=complex)
        for g in gens:
            p0 = p0 @ (0.5 * (np.eye(dim, dtype=complex) + g))
        zbars = [symp_to_mat(code.z_bar[j, :n], code.z_bar[j, n:], n) for j in range(k)]
        xbars = [symp_to_mat(code.x_bar[j, :n], code.x_bar[j, n:], n) for j in range(k)]
        p_zero = p0.copy()
        for zb in zbars:
            p_zero = p_zero @ (0.5 * (np.eye(dim, dtype=complex) + zb))
        vals, vecs = np.linalg.eigh(p_zero)
        ket0 = vecs[:, np.argmax(vals)]
        v_iso = np.column_stack(
            [
                np.linalg.multi_dot([xbars[j] for j in range(k) if (b >> j) & 1] + [ket0])
                if b > 0
                else ket0
                for b in range(d_l)
            ]
        )
        kraus_lists = [Kraus(ch).data for ch in chs]

        syn_ops = []
        for s_int in range(1 << code.r):
            s_bits = np.array([(s_int >> i) & 1 for i in range(code.r)], dtype=np.uint8)
            ps = np.eye(dim, dtype=complex)
            for i, g in enumerate(gens):
                ps = ps @ (0.5 * (np.eye(dim, dtype=complex) + (-1.0 if s_bits[i] else 1.0) * g))
            rx, rz = dec.decode_batch(s_bits[None, :])
            syn_ops.append((ps, symp_to_mat(rx[0], rz[0], n)))

        ref = np.zeros((d_l * d_l, d_l * d_l), dtype=complex)
        for col in range(d_l * d_l):
            e_in = np.zeros((d_l, d_l), dtype=complex)
            e_in[col % d_l, col // d_l] = 1.0
            tensor = (v_iso @ e_in @ v_iso.conj().T).reshape((2,) * (2 * n))
            for q in range(n):
                ax_l, ax_r = n - 1 - q, 2 * n - 1 - q
                nxt = np.zeros_like(tensor)
                for k_op in kraus_lists[q]:
                    t1 = np.moveaxis(np.tensordot(k_op, tensor, axes=([1], [ax_l])), 0, ax_l)
                    nxt += np.moveaxis(np.tensordot(k_op.conj(), t1, axes=([1], [ax_r])), 0, ax_r)
                tensor = nxt
            rho_noisy = tensor.reshape((dim, dim))
            rho_rec = sum(
                (r_op @ ps @ rho_noisy @ ps @ r_op.conj().T for ps, r_op in syn_ops),
                np.zeros((dim, dim), dtype=complex),
            )
            ref[:, col] = (v_iso.conj().T @ rho_rec @ v_iso).reshape(-1, order="F")

        assert np.allclose(lc.superop.data, ref, atol=1e-11)


# Fuzz Theorem 1a/1b and minimal_twirl_set across random Clifford deformations and CPTP channels.
def test_randomized_adversarial_certificate_soundness() -> None:
    """40 randomized trials over Clifford-deformed codes & arbitrary CPTP/non-group channels."""
    rng = np.random.default_rng(2026)
    base_codes = [
        get_preset_code("3-1-1-bitflip"),
        deform_stabilizer_code(get_preset_code("3-1-1-bitflip"), ["H", "H", "H"]),
        from_pauli_list(["XXXX", "ZZZZ"]),
        from_pauli_list(["YYYY"]),
        get_preset_code("5-1-3-perfect"),
    ]

    # Sample a random single-qubit CPTP channel (rotation, mixture, damping, or Haar Kraus).
    def rand_ch() -> SuperOp:
        kind = int(rng.integers(0, 6))
        if kind == 0:
            axis = str(rng.choice(["X", "Y", "Z"]))
            return SuperOp(coherent_rotation(axis, float(rng.uniform(0.05, 0.45))))
        if kind == 1:
            return SuperOp(
                0.4 * SuperOp(coherent_rotation("X", float(rng.uniform(0.1, 0.4)))).data
                + 0.6 * SuperOp(coherent_rotation("Z", float(rng.uniform(0.1, 0.4)))).data
            )
        if kind == 2:
            return SuperOp(amplitude_damping(float(rng.uniform(0.02, 0.25))))
        if kind == 3:
            m = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
            q_mat, _ = np.linalg.qr(m)
            return SuperOp(Kraus([q_mat[:2, :], q_mat[2:, :]]))
        if kind == 4:
            return SuperOp(depolarizing(float(rng.uniform(0.01, 0.15))))
        return SuperOp(thermal_relaxation(60.0, 45.0, float(rng.uniform(1.0, 12.0))))

    for t in range(40):
        base = base_codes[t % len(base_codes)]
        hx, hz = base.h_x.copy(), base.h_z.copy()
        for q in range(base.n):
            perm = int(rng.integers(0, 6))
            x, z = hx[:, q].copy(), hz[:, q].copy()
            if perm == 1:
                hx[:, q], hz[:, q] = z, x
            elif perm == 2:
                hx[:, q], hz[:, q] = x, (x ^ z)
            elif perm == 3:
                hx[:, q], hz[:, q] = (x ^ z), z
            elif perm == 4:
                hx[:, q], hz[:, q] = z, (x ^ z)
            elif perm == 5:
                hx[:, q], hz[:, q] = (x ^ z), x
        code = build_stabilizer_code(hx, hz)
        chs = [rand_ch()] * code.n if t % 2 == 0 else [rand_ch() for _ in range(code.n)]

        c_diag = pauli_exact(code, chs, full_channel=False)
        c_full = pauli_exact(code, chs, full_channel=True)
        if c_full.exact:
            assert c_diag.exact

        lc = logical_channel(code, chs)
        assert lc.superop.is_cptp(atol=1e-10) and lc.twirled_superop.is_cptp(atol=1e-10)
        assert 0.0 <= lc.choi_distance <= 1.0 + 1e-12

        if c_diag.exact:
            d_t = np.real(np.diag(Chi(lc.superop).data))
            d_p = np.real(np.diag(Chi(lc.twirled_superop).data))
            assert np.allclose(d_t, d_p, atol=1e-10)
        if c_full.exact:
            assert lc.choi_distance < 1e-10
            assert np.allclose(lc.superop.data, lc.twirled_superop.data, atol=1e-10)

        for fc, cert in [(False, c_diag), (True, c_full)]:
            ts = minimal_twirl_set(code, chs, full_channel=fc)
            if cert.exact:
                assert ts.qubits == () and ts.provably_minimal is True
            else:
                partial = [_twirled_channel(c) if q in ts.qubits else c for q, c in enumerate(chs)]
                assert pauli_exact(code, partial, full_channel=fc).exact is True
                lc_p = logical_channel(code, partial)
                if fc:
                    assert lc_p.choi_distance < 1e-10
                else:
                    assert np.allclose(
                        np.real(np.diag(Chi(lc_p.superop).data)),
                        np.real(np.diag(Chi(lc_p.twirled_superop).data)),
                        atol=1e-10,
                    )
                if ts.provably_minimal:
                    for drop_q in ts.qubits:
                        sub = set(ts.qubits) - {drop_q}
                        sub_chs = [
                            _twirled_channel(c) if q in sub else c for q, c in enumerate(chs)
                        ]
                        assert pauli_exact(code, sub_chs, full_channel=fc).exact is False
