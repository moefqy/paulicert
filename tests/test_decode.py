"""Look-up-table decoders: minimum weight, most probable error (MPE) and coset ML."""

from __future__ import annotations

import numpy as np
import pytest

from paulicert import (
    StabilizerLUTDecoder,
    build_ml_decoder,
    build_mpe_lut,
    compute_syndrome,
    get_preset_code,
)
from paulicert.decode import pauli_string_to_symplectic


# Steane's min-weight LUT covers all 64 syndromes and corrects disjoint X+Z two-qubit errors.
def test_min_weight_table_is_complete_and_corrects_weight_two_on_steane() -> None:
    c7 = get_preset_code("7-1-3-steane")
    dec = StabilizerLUTDecoder(c7)
    assert len(dec._table) == 2**6
    ex, ez = pauli_string_to_symplectic("XZIIIII")  # X and Z on different qubits: correctable
    px, pz = dec.decode_batch(compute_syndrome(c7.h_x, c7.h_z, ex, ez)[None, :])
    assert not dec.evaluate_word_errors(ex[None, :] ^ px, ez[None, :] ^ pz)[0]


# Every distance-3 preset corrects all single-qubit X, Y, and Z errors under all three LUT rules.
@pytest.mark.parametrize("preset", ["5-1-3-perfect", "7-1-3-steane", "9-1-3-shor"])
def test_all_single_qubit_errors_corrected(preset: str) -> None:
    code = get_preset_code(preset)
    n = code.n
    ex = np.vstack([np.eye(n, dtype=np.uint8)] * 2 + [np.zeros((n, n), np.uint8)])
    ez = np.vstack([np.zeros((n, n), np.uint8)] + [np.eye(n, dtype=np.uint8)] * 2)
    for dec in (
        StabilizerLUTDecoder(code),
        build_mpe_lut(code, (0.97, 0.01, 0.01, 0.01)),
        build_ml_decoder(code, (0.97, 0.01, 0.01, 0.01)),
    ):
        px, pz = dec.decode_batch(compute_syndrome(code.h_x, code.h_z, ex, ez))
        assert not np.any(dec.evaluate_word_errors(ex ^ px, ez ^ pz))


# MPE prioritizes biased Z errors over lower-weight X/Y errors and validates probability inputs.
def test_mpe_uses_channel_bias() -> None:
    code = get_preset_code("5-1-3-perfect")
    # Under pure Z noise every weight-2 Z error is the most probable error for its syndrome.
    dec = build_mpe_lut(code, (0.98, 0.0, 0.0, 0.02))
    for i in range(code.n):
        for j in range(i + 1, code.n):
            ex = np.zeros(code.n, np.uint8)
            ez = np.zeros(code.n, np.uint8)
            ez[[i, j]] = 1
            px, pz = dec.decode_batch(compute_syndrome(code.h_x, code.h_z, ex, ez)[None, :])
            assert np.array_equal(px[0], ex) and np.array_equal(pz[0], ez)
    with pytest.raises(ValueError, match="4-tuple"):
        build_mpe_lut(code, (0.9, 0.05, 0.05))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="non-negative"):
        build_mpe_lut(code, (0.9, -0.05, 0.05, 0.1))
    with pytest.raises(ValueError, match="p_I > 0"):
        build_mpe_lut(code, (0.0, 0.5, 0.25, 0.25))


# Unbounded LUT construction refuses codes with r > 18 stabilizer generators.
def test_lut_refuses_huge_tables() -> None:
    with pytest.raises(ValueError, match="2\\^r"):
        StabilizerLUTDecoder(get_preset_code("72-12-6-bb"))


# Coset ML is optimal, so it can never lose to the min-weight or MPE decoders.
@pytest.mark.parametrize("preset", ["5-1-3-perfect", "7-1-3-steane", "9-1-3-shor"])
@pytest.mark.parametrize("channel", ["depolarizing", "amplitude_damping", "phase_flip"])
def test_ml_never_worse_than_minweight_or_mpe(preset: str, channel: str) -> None:
    import warnings

    from paulicert import PauliTwirlApproximationWarning, block_logical_error_rate

    code = get_preset_code(preset)
    ps = [0.01, 0.1, 0.2]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PauliTwirlApproximationWarning)
        ham = block_logical_error_rate(code, channel, ps, decoder="min_weight")
        mpe = block_logical_error_rate(code, channel, ps, decoder="mpe")
        ml = block_logical_error_rate(code, channel, ps, decoder="ml")
    assert np.all(ml <= ham + 1e-12)
    assert np.all(ml <= mpe + 1e-12)


# MPE is not ML: on [[5,1,3]] under amplitude damping at p = 0.2 the coset ML decoder wins.
def test_ml_strictly_beats_mpe_on_five_qubit_amplitude_damping() -> None:
    import warnings

    from paulicert import PauliTwirlApproximationWarning, block_logical_error_rate

    code = get_preset_code("5-1-3-perfect")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PauliTwirlApproximationWarning)
        mpe = block_logical_error_rate(code, "amplitude_damping", [0.2], decoder="mpe")
        ml = block_logical_error_rate(code, "amplitude_damping", [0.2], decoder="ml")
    assert ml[0] < 0.95 * mpe[0]


# Check the ML table against an independent brute force over the explicit stabilizer group.
def test_ml_decoder_matches_brute_force_coset_probabilities() -> None:
    from itertools import product

    code = get_preset_code("5-1-3-perfect")
    n = code.n
    probs = np.array([0.8, 0.03, 0.02, 0.15])
    dec = build_ml_decoder(code, tuple(probs))

    gens = np.hstack([code.h_x, code.h_z]).astype(np.uint8)
    group = [
        np.bitwise_xor.reduce(gens[np.array(c, dtype=bool)], axis=0)
        if any(c)
        else np.zeros(2 * n, dtype=np.uint8)
        for c in product([0, 1], repeat=gens.shape[0])
    ]
    xb, zb = code.x_bar[0], code.z_bar[0]
    logicals = [np.zeros(2 * n, dtype=np.uint8), xb, zb, xb ^ zb]

    # Product probability of a single n-qubit Pauli vector `v` under i.i.d. `probs`.
    def prob(v: np.ndarray) -> float:
        cols = np.array([[0, 3], [1, 2]])[v[:n], v[n:]]
        return float(np.prod(probs[cols]))

    for bits in product([0, 1], repeat=gens.shape[0]):
        synd = np.array(bits, dtype=np.uint8)
        rx, rz = dec.decode_batch(synd[None, :])
        rec = np.concatenate([rx[0], rz[0]])
        assert np.array_equal(compute_syndrome(code.h_x, code.h_z, rx[0], rz[0]), synd)
        coset_p = [sum(prob(rec ^ lg ^ g) for g in group) for lg in logicals]
        assert coset_p[0] >= max(coset_p) - 1e-15


# Coset ML accepts per-qubit (n, 4) distributions and rejects n > 10 or missing probabilities.
def test_ml_decoder_accepts_per_qubit_probs_and_rejects_large_codes() -> None:
    code = get_preset_code("5-1-3-perfect")
    per_qubit = np.tile([0.9, 0.02, 0.02, 0.06], (code.n, 1))
    per_qubit[0] = [0.7, 0.1, 0.1, 0.1]
    dec = build_ml_decoder(code, per_qubit)
    assert dec.ml
    assert build_mpe_lut(code, (0.9, 0.03, 0.03, 0.04)).ml is False
    with pytest.raises(ValueError, match="n <= 10"):
        build_ml_decoder(get_preset_code("58-16-3-hgp"), (0.9, 0.03, 0.03, 0.04))
    with pytest.raises(ValueError, match="requires pauli_probs"):
        StabilizerLUTDecoder(code, ml=True)


# Verify textbook left-to-right vs. Qiskit right-to-left ordering in pauli_string_to_symplectic.
def test_pauli_string_to_symplectic_qubit_ordering() -> None:
    ex_l, ez_l = pauli_string_to_symplectic("IIIXZ")
    assert ex_l.tolist() == [0, 0, 0, 1, 0]
    assert ez_l.tolist() == [0, 0, 0, 0, 1]

    ex_q, ez_q = pauli_string_to_symplectic("IIIXZ", qiskit_order=True)
    assert ex_q.tolist() == [0, 1, 0, 0, 0]
    assert ez_q.tolist() == [1, 0, 0, 0, 0]


# Validate syndrome shape checks, 10-qubit majority LUTs, zero-prob MPE costs, and inverted guards.
def test_compute_syndrome_validation_and_n10_r9_full_lut() -> None:
    from math import comb

    from paulicert import (
        block_logical_error_rate,
        build_stabilizer_code,
        logical_channel,
        pauli_channel,
    )

    c3 = get_preset_code("3-1-1-bitflip")
    with pytest.raises(ValueError, match="identical shape"):
        compute_syndrome(c3.h_x, c3.h_z[:1], [1, 0, 0], [0, 0, 0])
    with pytest.raises(ValueError, match="identical shape"):
        compute_syndrome(c3.h_x, c3.h_z, [1, 0, 0], [0, 0])
    with pytest.raises(ValueError, match="last dimension"):
        compute_syndrome(c3.h_x, c3.h_z, [1, 0], [0, 0])
    with pytest.raises(ValueError, match="binary"):
        compute_syndrome(c3.h_x, c3.h_z, [2, 0, 0], [0, 0, 0])

    # [[10, 1, 1]] 10-qubit bit-flip code (n = 10, k = 1, r = 9 -> 512 syndromes)
    hx = np.zeros((9, 10), dtype=np.uint8)
    hz = np.zeros((9, 10), dtype=np.uint8)
    for i in range(9):
        hz[i, i] = 1
        hz[i, i + 1] = 1
    rep10 = build_stabilizer_code(h_x=hx, h_z=hz, code_type="non-css", d=1)
    assert len(StabilizerLUTDecoder(rep10)._table) == 512
    assert len(build_mpe_lut(rep10, (0.95, 0.05, 0.0, 0.0))._table) == 512

    p = 0.05
    expected_majority = 0.5 * comb(10, 5) * p**5 * (1 - p) ** 5 + sum(
        comb(10, w) * p**w * (1 - p) ** (10 - w) for w in range(6, 11)
    )
    for dec_name in ("min_weight", "mpe", "ml"):
        lc = logical_channel(rep10, pauli_channel(px=p), decoder=dec_name)
        rate = block_logical_error_rate(
            rep10, "bit_flip", [p], decoder=dec_name, method="pauli_enumeration"
        )[0]
        assert lc.infidelity == pytest.approx(expected_majority, rel=1e-12)
        assert rate == pytest.approx(expected_majority, rel=1e-12)

    # Bounded-weight MPE fallback (max_weight < n and n > 10 with >60 checks) works cleanly
    mpe_w1 = build_mpe_lut(get_preset_code("5-1-3-perfect"), (0.94, 0.01, 0.01, 0.04), max_weight=1)
    assert len(mpe_w1._table) == 16
    bb72 = get_preset_code("72-12-6-bb")
    mpe_72 = build_mpe_lut(bb72, (0.97, 0.01, 0.01, 0.01), max_weight=1)
    assert len(mpe_72._table) > 1
    # Verify >60-check syndrome grouping helper handles wide syndrome arrays without int64 overflow
    from paulicert.decode import _syndrome_group_ids

    s72 = compute_syndrome(
        bb72.h_x, bb72.h_z, np.eye(72, dtype=np.uint8), np.zeros((72, 72), np.uint8)
    )
    assert len(set(_syndrome_group_ids(s72).tolist())) == 72

    # Zero-probability Paulis get math.inf cost (never beat positive-prob errors even at px=1e-18)
    c5 = get_preset_code("5-1-3-perfect")
    mpe_tiny = build_mpe_lut(c5, (1.0 - 1e-18, 1e-18, 0.0, 0.0))
    for _, (_, ez_rec) in mpe_tiny._table.items():
        assert not ez_rec.any()

    # Bounded-weight MPE rejects inverted channels where p_sigma > p_I
    with pytest.raises(ValueError, match="p_I >= max"):
        build_mpe_lut(bb72, (0.2, 0.8, 0.0, 0.0), max_weight=1)


# Verify [[13,1,3]] complete LUT, incomplete-LUT warnings, (n, 4) MPE, and finite-cost MPE guards.
def test_hgp13_complete_lut_inhomogeneous_mpe_and_finite_cost_guards() -> None:
    import warnings

    from paulicert import (
        block_logical_error_rate,
        build_hypergraph_product_code,
        build_stabilizer_code,
        from_pauli_list,
    )

    # [[13, 1, 3]] HGP surface code (r = 12 -> 4096 syndromes) covers 100% of syndromes by default
    hgp13 = build_hypergraph_product_code("1 1 0\n0 1 1", d=3)
    with warnings.catch_warnings(record=True) as rec13:
        warnings.simplefilter("always")
        dec13 = StabilizerLUTDecoder(hgp13)
        dec13_mpe = build_mpe_lut(hgp13, (0.97, 0.01, 0.01, 0.01))
    assert not rec13
    assert len(dec13._table) == (1 << hgp13.r) == 4096
    assert len(dec13_mpe._table) == 4096
    rate13 = block_logical_error_rate(
        hgp13, "depolarizing", [0.005], method="pauli_sampling", shots=4000, seed=5
    )[0]
    assert rate13 < 0.005

    # Single-axis noise on [[13, 1, 3]] covers all 64 reachable Z-check syndromes with zero warning
    with warnings.catch_warnings(record=True) as rec_x:
        warnings.simplefilter("always")
        dec13_x = build_mpe_lut(hgp13, (0.98, 0.02, 0.0, 0.0))
    assert not rec_x
    assert len(dec13_x._table) == 64

    # [[15, 1, 1]] repetition code (n = 15, r = 14 -> 16384 syndromes, default max_weight = 3)
    # warns on incomplete default LUT, while explicit max_weight=1 stays silent
    hx15 = np.zeros((14, 15), dtype=np.uint8)
    hz15 = np.zeros((14, 15), dtype=np.uint8)
    for i in range(14):
        hz15[i, i] = 1
        hz15[i, i + 1] = 1
    rep15 = build_stabilizer_code(h_x=hx15, h_z=hz15, code_type="non-css", d=1)
    with pytest.warns(UserWarning, match="reachable syndromes"):
        StabilizerLUTDecoder(rep15)
    with warnings.catch_warnings(record=True) as rec_explicit:
        warnings.simplefilter("always")
        StabilizerLUTDecoder(rep15, max_weight=1)
    assert not rec_explicit

    # n == 4 with a (4, 4) per-qubit array works in MPE without unpacking TypeError
    code422 = from_pauli_list(["XXXX", "ZZZZ"], d=2)
    probs_4x4 = np.array(
        [
            [0.85, 0.13, 0.01, 0.01],
            [0.97, 0.01, 0.01, 0.01],
            [0.97, 0.01, 0.01, 0.01],
            [0.97, 0.01, 0.01, 0.01],
        ]
    )
    dec4_mpe = build_mpe_lut(code422, probs_4x4)
    rx4, rz4 = dec4_mpe.decode_batch(np.array([[0, 1]], dtype=np.uint8))
    # Qubit 0 has 13x higher X error rate than qubits 1..3, so MPE picks X on qubit 0
    assert rx4[0].tolist() == [1, 0, 0, 0] and rz4[0].tolist() == [0, 0, 0, 0]

    # Bounded-weight MPE never inserts zero-probability (inf-cost) recoveries
    c5 = get_preset_code("5-1-3-perfect")
    dec5_pure_x = build_mpe_lut(c5, (0.95, 0.05, 0.0, 0.0), max_weight=1)
    assert len(dec5_pure_x._table) == 6  # identity + 5 single-qubit X recoveries only
    for _, (_, ez_r) in dec5_pure_x._table.items():
        assert not ez_r.any()

    for bad_w in (-1, True):
        with pytest.raises(ValueError, match="max_weight"):
            StabilizerLUTDecoder(c5, max_weight=bad_w)  # type: ignore[arg-type]

    # Non-subspace 2-axis single-qubit noise (X and Z active on q0, Y=0) has 3 reachable syndromes
    # (not 1 << rank == 4) and must NOT emit a false incomplete-LUT UserWarning
    probs_non_subspace = np.zeros((13, 4), dtype=np.float64)
    probs_non_subspace[:, 0] = 1.0
    probs_non_subspace[0] = [0.8, 0.1, 0.0, 0.1]
    with warnings.catch_warnings(record=True) as rec_ns:
        warnings.simplefilter("always")
        dec_ns = build_mpe_lut(hgp13, probs_non_subspace)
    assert not rec_ns and len(dec_ns._table) == 3

    # Over-complete check matrices (num_checks > 16 and > 60) validate syndrome width & vectorize
    toric18 = build_hypergraph_product_code("1 1 0\n0 1 1\n1 0 1")
    dec_toric = StabilizerLUTDecoder(toric18, max_weight=1)
    with pytest.raises(ValueError, match="columns"):
        dec_toric.decode_batch(np.zeros((4, 3), dtype=np.uint8))

    hx65 = np.zeros((65, 11), dtype=np.uint8)
    hz65 = np.zeros((65, 11), dtype=np.uint8)
    for i in range(10):
        hz65[i, i] = 1
        hz65[i, i + 1] = 1
    for i in range(10, 65):
        hz65[i] = hz65[i % 10]
    c65 = build_stabilizer_code(h_x=hx65, h_z=hz65, code_type="non-css", d=1)
    with pytest.warns(UserWarning, match="reachable syndromes"):
        dec65 = StabilizerLUTDecoder(c65)
    assert len(dec65._table) == 562

    # Non-integer float errors in compute_syndrome must raise ValueError instead of truncating
    with pytest.raises(ValueError, match="binary"):
        compute_syndrome(c5.h_x, c5.h_z, [0.4, 0.9, 0.0, 0.0, 0.0], [0, 0, 0, 0, 0])

    # Empty Pauli string and all-zero probability rows raise ValueError
    with pytest.raises(ValueError, match="non-empty"):
        pauli_string_to_symplectic("")
    with pytest.raises(ValueError, match="positive total probability"):
        build_ml_decoder(c5, (0.0, 0.0, 0.0, 0.0))

    # Over-complete 60-check matrix on k=3 [[8,3,3]] has zero int64 overflow in build_ml_decoder
    c8 = get_preset_code("8-3-3-gottesman")
    hx60 = np.vstack([np.tile(c8.h_x[:1], (55, 1)), c8.h_x])
    hz60 = np.vstack([np.tile(c8.h_z[:1], (55, 1)), c8.h_z])
    c8_high = build_stabilizer_code(h_x=hx60, h_z=hz60, code_type="non-css", d=3)
    dec_ml_high = build_ml_decoder(c8_high, (0.91, 0.03, 0.03, 0.03))
    assert len(dec_ml_high._table) == (1 << c8_high.r) == 32
