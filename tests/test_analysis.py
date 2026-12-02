"""Logical error rate engines, their mutual consistency, and the PTA warning."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from paulicert import (
    PauliTwirlApproximationWarning,
    StabilizerLUTDecoder,
    block_logical_error_rate,
    bounded_distance_estimate,
    build_bivariate_bicycle_code,
    depolarizing,
    get_preset_code,
    logical_error_rate_per_qubit,
    pseudo_threshold,
)


# Check whether a Monte Carlo estimate lies within `sigmas` binomial standard errors of `exact`.
def _within(sample: float, exact: float, shots: int, sigmas: float = 4.5) -> bool:
    return abs(sample - exact) <= sigmas * np.sqrt(max(exact * (1 - exact), 1e-6) / shots)


# Zero physical noise yields zero logical error, and tiny noise has no Monte Carlo floor.
def test_zero_noise_and_tiny_noise_exactness() -> None:
    shor = get_preset_code("9-1-3-shor")
    rates = block_logical_error_rate(shor, "depolarizing", [0.0, 1e-4], method="pauli_enumeration")
    assert rates[0] == 0.0
    assert 0.0 < rates[1] < 1e-6  # no Monte Carlo floor


# On the 3-qubit bit-flip code under bit-flip noise, bounded_distance_estimate is exact.
def test_bounded_distance_estimate_is_exact_for_repetition_code() -> None:
    rep = get_preset_code("3-1-1-bitflip")
    ps = np.array([1e-3, 1e-2, 0.1, 0.3])
    exact = block_logical_error_rate(rep, "bit_flip", ps, method="pauli_enumeration")
    assert np.allclose(exact, bounded_distance_estimate(ps, 3, 1), atol=1e-14)


# Monte Carlo Pauli sampling must agree statistically with exact 4^n Pauli enumeration.
def test_sampling_agrees_with_exact() -> None:
    code = get_preset_code("5-1-3-perfect")
    exact = block_logical_error_rate(code, "depolarizing", [0.05], method="pauli_enumeration")[0]
    mc = block_logical_error_rate(
        code, "depolarizing", [0.05], method="pauli_sampling", shots=20_000, seed=3
    )[0]
    assert _within(mc, exact, 20_000)


# The Aer circuit (full channel) must reproduce the exact Pauli result for a Pauli channel.
@pytest.mark.parametrize(
    ("preset", "channel"), [("3-1-1-bitflip", "bit_flip"), ("5-1-3-perfect", "depolarizing")]
)
def test_aer_circuit_matches_exact_for_pauli_channels(preset: str, channel: str) -> None:
    code = get_preset_code(preset)
    p = 0.05
    exact = block_logical_error_rate(code, channel, [0.0, p], method="pauli_enumeration")
    aer = block_logical_error_rate(code, channel, [0.0, p], method="aer_circuit", shots=6000)
    assert aer[0] == 0.0
    assert _within(aer[1], exact[1], 6000)


# Certified case: amplitude damping on [[5,1,3]] has no witness, so PTA is exact (no warning).
def test_aer_circuit_matches_pta_for_certified_non_pauli_channel() -> None:
    code = get_preset_code("5-1-3-perfect")
    with warnings.catch_warnings():
        warnings.simplefilter("error", PauliTwirlApproximationWarning)
        pta = block_logical_error_rate(
            code, "amplitude_damping", [0.1], method="pauli_enumeration"
        )[0]
    aer = block_logical_error_rate(
        code, "amplitude_damping", [0.1], method="aer_circuit", shots=6000
    )[0]
    assert _within(aer, pta, 6000)


# Per-logical-qubit error rate equals block rate for k = 1 and satisfies union bounds for k > 1.
def test_per_qubit_rate_relations() -> None:
    c5 = get_preset_code("5-1-3-perfect")
    ps = [0.01, 0.05]
    assert np.allclose(
        block_logical_error_rate(c5, "depolarizing", ps),
        logical_error_rate_per_qubit(c5, "depolarizing", ps),
    )
    c8 = get_preset_code("8-3-3-gottesman")
    block = block_logical_error_rate(c8, "depolarizing", ps)
    per_q = logical_error_rate_per_qubit(c8, "depolarizing", ps)
    assert np.all(block / c8.k <= per_q + 1e-15) and np.all(per_q <= block + 1e-15)


# Custom channel callables and prebuilt StabilizerLUTDecoder instances match named defaults.
def test_custom_callable_channel_and_fixed_decoder() -> None:
    code = get_preset_code("7-1-3-steane")
    dec = StabilizerLUTDecoder(code)
    a = block_logical_error_rate(code, depolarizing, [0.02], decoder=dec)
    b = block_logical_error_rate(code, "depolarizing", [0.02])
    assert np.allclose(a, b)


# Interpolated pseudo-threshold lies in (0.05, 0.3) on [[5, 1, 3]] and returns None if uncrossed.
def test_pseudo_threshold() -> None:
    code = get_preset_code("5-1-3-perfect")
    ps = np.logspace(-3, -0.3, 25)
    p_star = pseudo_threshold(ps, block_logical_error_rate(code, "depolarizing", ps))
    assert p_star is not None and 0.05 < p_star < 0.3
    assert pseudo_threshold(ps, ps * 2) is None


# Reject invalid decoders, engine names, channel names, probability bounds, and oversized codes.
def test_input_validation() -> None:
    c5 = get_preset_code("5-1-3-perfect")
    with pytest.raises(ValueError, match="decoder"):
        block_logical_error_rate(c5, "depolarizing", [0.01], decoder="bp_osd")
    with pytest.raises(ValueError, match="method"):
        block_logical_error_rate(c5, "depolarizing", [0.01], method="exact")
    with pytest.raises(ValueError, match="Unknown channel"):
        block_logical_error_rate(c5, "nope", [0.01])
    with pytest.raises(ValueError, match="\\[0, 1\\]"):
        block_logical_error_rate(c5, "depolarizing", [1.5])
    with pytest.raises(ValueError, match="k = 0"):
        bb_k0 = build_bivariate_bicycle_code(
            6, 3, [(1, 0), (0, 1), (0, 2)], [(0, 1), (1, 0), (2, 0)]
        )
        block_logical_error_rate(bb_k0, "depolarizing", [0.01])
    with pytest.raises(ValueError, match="r <= 16"):
        block_logical_error_rate(get_preset_code("72-12-6-bb"), "depolarizing", [0.01], shots=10)
    with pytest.raises(ValueError, match="n <= 10"):
        block_logical_error_rate(
            get_preset_code("58-16-3-hgp"), "depolarizing", [0.01], decoder="ml"
        )


# Warn exactly when coherent terms can survive decoding (certificate has a witness stabilizer).
@pytest.mark.parametrize(
    ("preset", "channel", "expected"),
    [
        ("7-1-3-steane", "amplitude_damping", True),
        ("9-1-3-shor", "amplitude_damping", True),
        ("5-1-3-perfect", "amplitude_damping", False),
        ("7-1-3-steane", "phase_damping", False),
        ("7-1-3-steane", "depolarizing", False),
        ("9-1-3-shor", "bit_flip", False),
    ],
)
def test_pta_warning(preset: str, channel: str, expected: bool) -> None:
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        block_logical_error_rate(get_preset_code(preset), channel, [0.01])
    warned = any(issubclass(w.category, PauliTwirlApproximationWarning) for w in rec)
    assert warned is expected


# Verify Choi trace distance closed forms and Householder infidelity precision at small angles.
def test_logical_channel_choi_distance_and_small_angle_precision() -> None:
    """Verify LogicalChannel.choi_distance bounds and Householder infidelity precision."""
    import math

    from paulicert import coherent_rotation, logical_channel

    # On Pauli channels, choi_distance == 0 identically
    c5 = get_preset_code("5-1-3-perfect")
    lc_dep = logical_channel(c5, depolarizing(0.05))
    assert lc_dep.choi_distance < 1e-14

    # On 3-qubit bit-flip under coherent X(theta), exact choi_distance = 2 [p(1-p)]^(3/2)
    rep = get_preset_code("3-1-1-bitflip")
    theta = 0.25
    p = math.sin(theta / 2.0) ** 2
    lc_rep = logical_channel(rep, coherent_rotation("X", theta))
    assert 0.0 <= lc_rep.choi_distance <= 1.0
    assert lc_rep.choi_distance == pytest.approx(2.0 * (p * (1.0 - p)) ** 1.5, abs=1e-13)

    # Small-angle Householder precision: Shor [[9,1,3]] at theta=1e-3 stays accurate near gap = 9
    shor = get_preset_code("9-1-3-shor")
    lc_shor = logical_channel(shor, coherent_rotation("Z", 1e-3))
    assert lc_shor.gap == pytest.approx(9.0, abs=1e-3)


# Verify per-qubit channel families, bounded LRU caches, and large-code PTA warning messages.
def test_per_qubit_channel_family_validation_lru_cache_and_pseudo_threshold_edge() -> None:
    from paulicert import CHANNEL_FAMILIES, logical_channel, pauli_channel, pauli_twirl
    from paulicert.analysis import _EXACT_CACHE, _MAX_EXACT_CACHE

    steane = get_preset_code("7-1-3-steane")
    rep = get_preset_code("3-1-1-bitflip")

    # aer_circuit validates shots >= 1
    with pytest.raises(ValueError, match="shots must be >= 1"):
        block_logical_error_rate(rep, "bit_flip", [0.05], method="aer_circuit", shots=0)

    # Selectively twirled Steane family: zero warning and exact match with logical_channel
    def selective_steane(p: float):
        ch = CHANNEL_FAMILIES["coherent_x"](p)
        tw = pauli_channel(*pauli_twirl(ch)[1:])
        return [tw if q in (0, 1, 2) else ch for q in range(steane.n)]

    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        enum_r = block_logical_error_rate(
            steane, selective_steane, [0.02], method="pauli_enumeration"
        )[0]
    assert not any(issubclass(w.category, PauliTwirlApproximationWarning) for w in rec)
    exact_r = logical_channel(steane, selective_steane(0.02)).infidelity
    assert enum_r == pytest.approx(exact_r, abs=1e-12)

    # Inhomogeneous per-qubit rates on [[3,1,1]] across enumeration, sampling, and aer_circuit
    def inhom_rep(p: float):
        return [pauli_channel(px=p), pauli_channel(px=2.0 * p), pauli_channel(px=0.5 * p)]

    exact_inhom = logical_channel(rep, inhom_rep(0.05)).infidelity
    enum_inhom = block_logical_error_rate(rep, inhom_rep, [0.05], method="pauli_enumeration")[0]
    samp_inhom = block_logical_error_rate(
        rep, inhom_rep, [0.05], method="pauli_sampling", shots=15_000, seed=7
    )[0]
    aer_inhom = block_logical_error_rate(
        rep, inhom_rep, [0.05], method="aer_circuit", shots=4000, seed=7
    )[0]
    assert enum_inhom == pytest.approx(exact_inhom, abs=1e-12)
    assert _within(samp_inhom, exact_inhom, 15_000)
    assert _within(aer_inhom, exact_inhom, 4000)

    # LRU cache evicts oldest entries and stays bounded at _MAX_EXACT_CACHE
    from paulicert.analysis import _exact_pauli_space

    _EXACT_CACHE.clear()
    for i in range(_MAX_EXACT_CACHE + 4):
        dec_i = StabilizerLUTDecoder(rep)
        first_k = next(k for k in dec_i._table if any(k))
        dec_i._table[first_k] = (
            np.array([i % 2, (i >> 1) % 2, (i >> 2) % 2], dtype=np.uint8),
            np.array([(i >> 3) % 2, 0, 0], dtype=np.uint8),
        )
        _exact_pauli_space(rep, dec_i)
    assert len(_EXACT_CACHE) == _MAX_EXACT_CACHE

    # pseudo_threshold catches exact break-even hit on the left grid endpoint
    assert pseudo_threshold([0.01, 0.05], [0.01, 0.10]) == pytest.approx(0.01)
    assert pseudo_threshold([0.01, 0.05], [0.01, 0.005]) is None

    # _LOGICAL_ISO_CACHE stays bounded at _MAX_ISO_CACHE across distinct decoder tables
    from paulicert.analysis import (
        _LOGICAL_ISO_CACHE,
        _MAX_ISO_CACHE,
        _cached_isometry_and_recoveries,
    )

    _LOGICAL_ISO_CACHE.clear()
    for i in range(_MAX_ISO_CACHE + 3):
        dec_iso = StabilizerLUTDecoder(rep)
        fk = next(k for k in dec_iso._table if any(k))
        dec_iso._table[fk] = (
            np.array([i % 2, (i >> 1) % 2, (i >> 2) % 2], dtype=np.uint8),
            np.array([(i >> 3) % 2, 0, 0], dtype=np.uint8),
        )
        _cached_isometry_and_recoveries(rep, dec_iso)
    assert len(_LOGICAL_ISO_CACHE) == _MAX_ISO_CACHE

    # Large-code PTA warning never formats literal 'None' when min_witness_weight/num_witnesses=None
    bb72 = get_preset_code("72-12-6-bb")
    dec72 = StabilizerLUTDecoder(bb72, max_weight=1)
    with pytest.warns(PauliTwirlApproximationWarning) as rec_grp:
        block_logical_error_rate(
            bb72, "coherent_z", [0.01], decoder=dec72, method="pauli_sampling", shots=64
        )
    assert "None" not in str(rec_grp[0].message)
    assert "witness dim 30" in str(rec_grp[0].message)

    from qiskit.quantum_info import Kraus

    from paulicert.noise import coherent_rotation

    # Build an equal mixture of coherent X and coherent Z rotations with non-group support.
    def non_group_xz(p: float) -> Kraus:
        th = 2.0 * np.arcsin(np.sqrt(p))
        kx = np.asarray(coherent_rotation("X", th).data)[0]
        kz = np.asarray(coherent_rotation("Z", th).data)[0]
        return Kraus([np.sqrt(0.5) * kx, np.sqrt(0.5) * kz])

    with pytest.warns(PauliTwirlApproximationWarning) as rec_ng:
        block_logical_error_rate(
            bb72, non_group_xz, [0.01], decoder=dec72, method="pauli_sampling", shots=64
        )
    assert "None" not in str(rec_ng[0].message)
    assert "witness subspace" in str(rec_ng[0].message)


# Verify SamplerV2 Pauli-frame parity, exact_channel mode, StatevectorSampler, and custom sweeps.
def test_sampler_v2_incomplete_lut_exact_channel_probe_and_custom_domain() -> None:
    import time

    from qiskit_aer.primitives import SamplerV2 as AerSamplerV2

    from paulicert import (
        coherent_rotation,
        from_pauli_list,
        logical_channel,
        pauli_channel,
        thermal_relaxation,
    )

    steane = get_preset_code("7-1-3-steane")
    shor = get_preset_code("9-1-3-shor")
    c8 = get_preset_code("8-3-3-gottesman")

    # Incomplete LUT (max_weight=1): aer_circuit matches pauli_enumeration out-of-codespace rate
    dec_w1 = StabilizerLUTDecoder(steane, max_weight=1)
    r_enum = block_logical_error_rate(
        steane, "depolarizing", [0.2], decoder=dec_w1, method="pauli_enumeration"
    )[0]
    custom_sampler = AerSamplerV2(
        options={
            "backend_options": {"method": "density_matrix"},
            "run_options": {"seed_simulator": 9},
        }
    )
    r_aer = block_logical_error_rate(
        steane,
        "depolarizing",
        [0.2],
        decoder=dec_w1,
        method="aer_circuit",
        shots=10_000,
        sampler=custom_sampler,
    )[0]
    assert _within(r_aer, r_enum, 10_000)

    with pytest.raises(TypeError, match="BaseSamplerV2"):
        block_logical_error_rate(
            steane,
            "depolarizing",
            [0.05],
            method="aer_circuit",
            sampler="invalid",  # type: ignore[arg-type]
        )

    # Pauli-frame aer_circuit on 9-qubit Shor runs 4096 shots in < 5 s and matches exact channel
    t0 = time.perf_counter()
    shor_aer = block_logical_error_rate(
        shor, "coherent_z", [0.02], method="aer_circuit", shots=4096, seed=11
    )[0]
    assert time.perf_counter() - t0 < 5.0
    shor_exact = block_logical_error_rate(shor, "coherent_z", [0.02], method="exact_channel")[0]
    assert shor_exact == pytest.approx(
        logical_channel(shor, coherent_rotation("Z", 2.0 * np.arcsin(np.sqrt(0.02)))).infidelity,
        abs=1e-13,
    )
    assert _within(shor_aer, shor_exact, 4096)

    # method="exact_channel" and "aer_circuit" per-logical-qubit rates match on [[8, 3, 3]]
    pq_exact = logical_error_rate_per_qubit(c8, "depolarizing", [0.06], method="exact_channel")[0]
    pq_enum = logical_error_rate_per_qubit(c8, "depolarizing", [0.06], method="pauli_enumeration")[
        0
    ]
    pq_aer = logical_error_rate_per_qubit(
        c8, "depolarizing", [0.06], method="aer_circuit", shots=4096, seed=7
    )[0]
    assert pq_exact == pytest.approx(pq_enum, abs=1e-12)
    assert _within(pq_aer, pq_exact, 4096)

    # StatevectorSampler runs unitary channels via UnitaryGate and rejects non-unitary cleanly
    from qiskit.primitives import StatevectorSampler

    sv_sampler = StatevectorSampler(seed=13)
    r_sv = block_logical_error_rate(
        steane, "coherent_x", [0.03], method="aer_circuit", shots=4096, sampler=sv_sampler
    )[0]
    r_ex_steane = block_logical_error_rate(steane, "coherent_x", [0.03], method="exact_channel")[0]
    assert _within(r_sv, r_ex_steane, 4096)
    with pytest.raises(ValueError, match="non-unitary Kraus"):
        block_logical_error_rate(
            steane, "depolarizing", [0.03], method="aer_circuit", shots=64, sampler=sv_sampler
        )

    # _resolve_decoder uses exact p_val without 1e-4 clamping on non-CSS biased channels
    xz_code = from_pauli_list(["XZ"])

    # Biased Pauli family with fixed tiny X error and swept Z error.
    def fam_bias(p):
        return pauli_channel(px=5e-5, pz=p)

    for dec_mode in ("mpe", "ml"):
        r_sweep = block_logical_error_rate(
            xz_code, fam_bias, [1e-5], decoder=dec_mode, method="pauli_enumeration"
        )[0]
        r_lc = logical_channel(xz_code, fam_bias(1e-5), decoder=dec_mode).infidelity
        assert r_sweep == pytest.approx(r_lc, rel=1e-12)

    # Custom callables accept parameters > 1.0 (e.g. time in us) and warn at param == 1.0
    with pytest.warns(PauliTwirlApproximationWarning):
        t_rates = block_logical_error_rate(
            steane, lambda t: thermal_relaxation(50.0, 40.0, t), [0.5, 1.0, 2.0]
        )
    assert t_rates.shape == (3,) and np.all(np.diff(t_rates) > 0)
    with pytest.warns(PauliTwirlApproximationWarning):
        block_logical_error_rate(steane, lambda th: coherent_rotation("X", th), [1.0])


# Verify pseudo_threshold 0.0 Monte Carlo handling, inhomogeneous MPE, and multi-Kraus unitaries.
def test_pseudo_threshold_zero_mc_inhomogeneous_mpe_and_multi_kraus_unitary() -> None:
    from qiskit.primitives import StatevectorSampler
    from qiskit.quantum_info import Kraus

    from paulicert import coherent_rotation, logical_channel, pauli_channel

    # Zero Monte Carlo points (q == 0.0 < p) are preserved instead of silently dropped
    p_cross = pseudo_threshold([0.01, 0.02], [0.0, 0.025])
    assert p_cross == pytest.approx(0.01 + 0.01 * (0.01 / 0.015))
    p_mid = pseudo_threshold([0.005, 0.01, 0.02], [0.0002, 0.0, 0.025])
    assert p_mid is not None and 0.01 < p_mid < 0.02
    assert pseudo_threshold([0.0, 0.01, 0.02], [0.0, 0.0, 0.005]) is None

    # Reject 2D inputs, non-finite inputs, negative/out-of-range rates, and duplicate error_rates
    with pytest.raises(ValueError, match="1D arrays"):
        pseudo_threshold([[0.01, 0.02]], [[0.005, 0.03]])
    with pytest.raises(ValueError, match="finite"):
        pseudo_threshold([0.01, float("nan")], [0.005, 0.03])
    with pytest.raises(ValueError, match="non-negative"):
        pseudo_threshold([0.01, 0.02], [-0.001, 0.03])
    with pytest.raises(ValueError, match="\\[0, 1\\]"):
        pseudo_threshold([-0.01, 0.02], [0.005, 0.03])
    with pytest.raises(ValueError, match="\\[0, 1\\]"):
        pseudo_threshold([0.01, 1.2], [0.005, 0.03])
    with pytest.raises(ValueError, match="distinct"):
        pseudo_threshold([0.01, 0.01], [0.005, 0.015])

    # bounded_distance_estimate validates [0, 1], finiteness, and non-bool n/t
    for bad_rates in ([-0.1], [1.1], [float("nan")], [float("inf")]):
        with pytest.raises(ValueError, match="\\[0, 1\\]"):
            bounded_distance_estimate(bad_rates, 3, 1)
    with pytest.raises(ValueError, match="Invalid parameters"):
        bounded_distance_estimate([0.1], True, 1)

    # decoder="mpe" supports inhomogeneous per-qubit channels and beats min_weight on biased noise
    rep = get_preset_code("3-1-1-bitflip")
    inhom = [pauli_channel(px=0.35), pauli_channel(px=0.35), pauli_channel(px=0.001)]
    lc_mw = logical_channel(rep, inhom, decoder="min_weight")
    lc_mpe = logical_channel(rep, inhom, decoder="mpe")
    lc_ml = logical_channel(rep, inhom, decoder="ml")
    assert lc_mpe.infidelity == pytest.approx(lc_ml.infidelity, abs=1e-13)
    assert lc_mpe.infidelity < lc_mw.infidelity - 0.1
    r_mpe = block_logical_error_rate(
        rep, lambda _: inhom, [0.1], decoder="mpe", method="pauli_enumeration"
    )[0]
    assert r_mpe == pytest.approx(lc_mpe.infidelity, abs=1e-13)

    # Multi-Kraus and norm-perturbed (1e-8 boundary) representations of non-symmetric unitaries
    # both polar-polish to exact unitaries and execute cleanly on StatevectorSampler
    from qiskit.quantum_info import Operator, SuperOp

    h_mat = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
    s_mat = np.array([[1, 0], [0, 1j]], dtype=complex)
    u_nonsym = h_mat @ s_mat @ Operator(coherent_rotation("X", 0.35)).data
    split_unitary = Kraus([np.sqrt(0.6) * u_nonsym, np.sqrt(0.4) * u_nonsym])
    pert_unitary = Kraus([np.sqrt(1.0 + 4e-8) * u_nonsym])
    assert len(split_unitary.data) == 2 and SuperOp(split_unitary).is_unitary()
    sv_sampler = StatevectorSampler(seed=21)
    for cand_u in (split_unitary, pert_unitary):
        r_cand = block_logical_error_rate(
            rep, lambda _, c=cand_u: c, [0.35], method="aer_circuit", shots=2048, sampler=sv_sampler
        )[0]
        r_exact = logical_channel(rep, cand_u).infidelity
        assert _within(r_cand, r_exact, 2048)


# External BaseSamplerV2 sweeps submit a single batched run() job across all error_rates points.
def test_external_sampler_batches_all_sweep_points_in_single_run() -> None:
    from qiskit.primitives import BaseSamplerV2, StatevectorSampler
    from qiskit_aer.primitives import SamplerV2 as AerSamplerV2

    from paulicert import pauli_channel

    class _SpySampler(BaseSamplerV2):
        # Wrap a BaseSamplerV2 instance and record each batched run() call's PUB count.
        def __init__(self, inner: BaseSamplerV2) -> None:
            self._inner = inner
            self.batch_sizes: list[int] = []

        # Forward PUBs to the wrapped sampler while logging batch length.
        def run(self, pubs, *, shots: int | None = None):  # type: ignore[override]
            pub_list = list(pubs)
            self.batch_sizes.append(len(pub_list))
            return self._inner.run(pub_list, shots=shots)

    c8 = get_preset_code("8-3-3-gottesman")
    aer_inner = AerSamplerV2(
        options={
            "backend_options": {"method": "density_matrix"},
            "run_options": {"seed_simulator": 17},
        }
    )
    spy = _SpySampler(aer_inner)

    # Per-point MPE LUT changes across p: p=0.1 favors X on q0, p=0.4 favors Z on q0
    def switching_family(p: float):
        base = pauli_channel(px=0.01, pz=0.01)
        q0 = pauli_channel(px=0.25, pz=0.05) if p < 0.25 else pauli_channel(px=0.05, pz=0.25)
        return [q0] + [base] * (c8.n - 1)

    grid = [0.0, 0.1, 0.3]
    rates_block = block_logical_error_rate(
        c8,
        switching_family,
        grid,
        decoder="mpe",
        method="aer_circuit",
        shots=np.int64(4096),  # type: ignore[arg-type]
        sampler=spy,
    )
    rates_pq = logical_error_rate_per_qubit(
        c8,
        switching_family,
        grid,
        decoder="mpe",
        method="aer_circuit",
        shots=4096,
        sampler=spy,
    )
    assert spy.batch_sizes == [3, 3]
    exact_block = block_logical_error_rate(
        c8, switching_family, grid, decoder="mpe", method="exact_channel"
    )
    exact_pq = logical_error_rate_per_qubit(
        c8, switching_family, grid, decoder="mpe", method="exact_channel"
    )
    for m_val, ex_val in zip(rates_block, exact_block, strict=True):
        assert _within(float(m_val), float(ex_val), 4096)
    for m_val, ex_val in zip(rates_pq, exact_pq, strict=True):
        assert _within(float(m_val), float(ex_val), 4096)

    # Mixed [0.0 (unitary), 0.05 (Kraus)] batch on StatevectorSampler still raises ValueError
    sv_spy = _SpySampler(StatevectorSampler(seed=5))
    with pytest.raises(ValueError, match="non-unitary Kraus"):
        block_logical_error_rate(
            c8, "depolarizing", [0.0, 0.05], method="aer_circuit", shots=32, sampler=sv_spy
        )
    assert sv_spy.batch_sizes == [2]
