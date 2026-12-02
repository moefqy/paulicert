"""Logical error rates of stabilizer codes, and when Pauli-channel simulation is exact.

Four engines are available through ``method``:

- ``"pauli_enumeration"``: exact sum over all $4^n$ Pauli errors of the **Pauli-twirled** channel
  ($n \\le 10$). No sampling noise.
- ``"pauli_sampling"``: Monte Carlo over the Pauli-twirled channel.
- ``"exact_channel"``: exact decoded logical superoperator of the **full** physical channel via
  :func:`logical_channel` ($n \\le 10$). No sampling noise; captures coherent effects directly.
- ``"aer_circuit"``: Qiskit V2 Primitive (:class:`~qiskit_aer.primitives.SamplerV2`) simulation of
  the encoder, **full** channel, terminal stabilizer readout, and classical Pauli-frame recovery
  ($n + k \\le 24$). Accepts custom :class:`~qiskit.primitives.BaseSamplerV2` primitives via
  ``sampler`` (unitary channels run on any ``BaseSamplerV2``; non-unitary Kraus channels require a
  noise-capable sampler such as :class:`~qiskit_aer.primitives.SamplerV2`).

The Pauli engines are exact for Pauli channels. For other channels they rely on the Pauli twirl
approximation (PTA); :class:`PauliTwirlApproximationWarning` is raised when the code/channel pair
is not certified PTA-exact.

All engines assume perfect syndrome measurement and one round of error correction.
"""

from __future__ import annotations

import math
import operator
import warnings
from collections import OrderedDict
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from qiskit.exceptions import QiskitError
from qiskit.primitives import BaseSamplerV2
from qiskit.quantum_info import Chi, Choi, Kraus, Operator, Pauli, SuperOp
from qiskit.quantum_info.operators.channel.quantum_channel import QuantumChannel

from paulicert.certify import _channel_masks, pauli_exact
from paulicert.codes import StabilizerCode
from paulicert.decode import StabilizerLUTDecoder, build_ml_decoder, build_mpe_lut, compute_syndrome
from paulicert.noise import ChannelFamily, _as_family, _family_label, pauli_channel, pauli_twirl

_DECODERS = ("min_weight", "mpe", "ml")
_METHODS = ("auto", "pauli_enumeration", "pauli_sampling", "exact_channel", "aer_circuit")
_MAX_EXACT_CACHE = 8


class PauliTwirlApproximationWarning(UserWarning):
    """Issued when a Pauli-only simulation may misestimate a non-Pauli channel's logical error."""


# Normalize a broadcast or per-qubit channel specification to a length-n list of channels.
def _as_per_qubit(
    code: StabilizerCode,
    channel: QuantumChannel | Sequence[QuantumChannel],
) -> list[QuantumChannel]:
    if isinstance(channel, QuantumChannel):
        if channel.num_qubits != 1:
            raise ValueError("Expected single-qubit QuantumChannel instances.")
        if not channel.is_cptp(atol=1e-7):
            raise ValueError("Channel must be completely positive and trace-preserving (CPTP).")
        return [channel] * code.n
    channels = list(channel)
    if len(channels) != code.n:
        raise ValueError(
            f"Expected one channel or {code.n} per-qubit channels, got {len(channels)}."
        )
    for ch in channels:
        if not isinstance(ch, QuantumChannel) or ch.num_qubits != 1:
            raise ValueError("Expected single-qubit QuantumChannel instances.")
        if not ch.is_cptp(atol=1e-7):
            raise ValueError("Channel must be completely positive and trace-preserving (CPTP).")
    return channels


# Emit PauliTwirlApproximationWarning when a swept channel has non-empty witness support.
def _maybe_warn_pta(
    code: StabilizerCode,
    per_p_channels: list[list[QuantumChannel]],
    label: str,
) -> None:
    seen: set[bytes] = set()
    for ch_spec in per_p_channels:
        masks = _channel_masks(code, ch_spec, 1e-10)
        if not masks[:, 1:].any():
            continue
        mask_key = masks.tobytes()
        if mask_key in seen:
            continue
        seen.add(mask_key)
        res = pauli_exact(code, ch_spec)
        if not res.exact:
            if res.num_witnesses is not None and res.min_witness_weight is not None:
                detail = (
                    f"has {res.num_witnesses} stabilizer(s) "
                    f"(min weight {res.min_witness_weight}) that"
                )
            elif res.num_witnesses is not None:
                detail = (
                    f"has {res.num_witnesses} stabilizer(s) "
                    f"(witness dim {res.witness_space_dim}) that"
                )
            else:
                detail = f"has a {res.witness_space_dim}-dimensional witness subspace that"
            warnings.warn(
                f"Channel {label!r} is not a Pauli channel and code {code.name!r} {detail} "
                "can carry its coherent terms through decoding. The Pauli engines use the Pauli "
                "twirl approximation, which can misestimate the logical error rate under coherent "
                "noise (for example, ~3x on [[7,1,3]] Steane or ~9x on [[9,1,3]] Shor). Use "
                "method='exact_channel', method='aer_circuit', or logical_channel() for the full "
                "channel.",
                PauliTwirlApproximationWarning,
                stacklevel=4,
            )
            return


# Decoder for a concrete list of per-qubit channels (MPE/ML decoders are channel-informed).
def _resolve_decoder(
    code: StabilizerCode,
    decoder: str | StabilizerLUTDecoder,
    channels: list[QuantumChannel],
    cache: dict[str, StabilizerLUTDecoder],
) -> StabilizerLUTDecoder:
    if isinstance(decoder, StabilizerLUTDecoder):
        return decoder
    if decoder == "min_weight":
        if "min_weight" not in cache:
            cache["min_weight"] = StabilizerLUTDecoder(code)
        return cache["min_weight"]
    twirls = np.array([pauli_twirl(ch) for ch in channels], dtype=np.float64)
    if decoder == "ml":
        return build_ml_decoder(code, twirls)
    twirls_mpe = twirls.copy()
    twirls_mpe[:, 0] = np.maximum(twirls_mpe[:, 0], 1e-15)
    return build_mpe_lut(code, twirls_mpe)


_EXACT_CACHE: OrderedDict[
    tuple[bytes, bytes, bytes, bytes, bytes],
    tuple[NDArray[np.bool_], NDArray[np.float64], NDArray[np.uint8], NDArray[np.uint8]],
] = OrderedDict()


# Failure mask, per-shot fraction of erred logical qubits, (n_I,n_X,n_Y,n_Z), and per-qubit index.
def _exact_pauli_space(
    code: StabilizerCode, decoder: StabilizerLUTDecoder
) -> tuple[NDArray[np.bool_], NDArray[np.float64], NDArray[np.uint8], NDArray[np.uint8]]:
    lut_bytes = b"".join(
        ex.tobytes() + ez.tobytes() for _, (ex, ez) in sorted(decoder._table.items())
    )
    key = (
        code.h_x.tobytes(),
        code.h_z.tobytes(),
        code.x_bar.tobytes(),
        code.z_bar.tobytes(),
        lut_bytes,
    )
    if key in _EXACT_CACHE:
        _EXACT_CACHE.move_to_end(key)
        return _EXACT_CACHE[key]
    n = code.n
    idx = np.arange(1 << (2 * n), dtype=np.int64)[:, None]
    ex = ((idx >> np.arange(n)) & 1).astype(np.uint8)
    ez = ((idx >> np.arange(n, 2 * n)) & 1).astype(np.uint8)
    pred_ex, pred_ez = decoder.decode_batch(compute_syndrome(code.h_x, code.h_z, ex, ez))
    res_ex, res_ez = ex ^ pred_ex, ez ^ pred_ez
    failed = decoder.evaluate_word_errors(res_ex, res_ez)
    frac = decoder.evaluate_qber(res_ex, res_ez)
    col = np.array([[0, 3], [1, 2]], dtype=np.uint8)[ex, ez]
    counts = np.stack([(col == c).sum(axis=1) for c in range(4)], axis=1).astype(np.uint8)
    result = (failed, frac, counts, col)
    _EXACT_CACHE[key] = result
    if len(_EXACT_CACHE) > _MAX_EXACT_CACHE:
        _EXACT_CACHE.popitem(last=False)
    return result


# Sample `shots` independent n-qubit Pauli errors (ex, ez) from per-qubit twirl distributions.
def _sample_pauli_errors(
    rng: np.random.Generator,
    shots: int,
    n: int,
    twirls: NDArray[np.float64],
) -> tuple[NDArray[np.uint8], NDArray[np.uint8]]:
    if np.allclose(twirls, twirls[0]):
        p = np.clip(twirls[0], 0.0, None)
        draws = rng.choice(4, size=(shots, n), p=p / p.sum())
    else:
        draws = np.empty((shots, n), dtype=np.int64)
        for j in range(n):
            p = np.clip(twirls[j], 0.0, None)
            draws[:, j] = rng.choice(4, size=shots, p=p / p.sum())
    ex = ((draws == 1) | (draws == 2)).astype(np.uint8)
    ez = ((draws == 2) | (draws == 3)).astype(np.uint8)
    return ex, ez


# Decode a single SamplerV2 PUB result via classical Pauli-frame bit-flip recovery.
def _decode_aer_pub(
    pub: object,
    code: StabilizerCode,
    decoder: StabilizerLUTDecoder,
    per_qubit: bool,
    inputs: list[int],
    non_inputs: list[int],
    s_basis: NDArray[np.uint8],
    flip_mat: NDArray[np.uint8],
) -> float:
    out_bits = np.asarray(pub.data.out.to_bool_array(order="little"), dtype=np.uint8)  # type: ignore[attr-defined]
    s_tilde = out_bits[:, non_inputs]
    synd_m = ((s_tilde.astype(np.int64) @ s_basis.astype(np.int64)) % 2).astype(np.uint8)
    pred_ex, pred_ez = decoder.decode_batch(synd_m)
    rec_sym = np.hstack([pred_ex, pred_ez]).astype(np.int64)
    flips = ((rec_sym @ flip_mat.astype(np.int64)) % 2).astype(np.uint8)
    corr = out_bits ^ flips
    if not per_qubit:
        return float(np.mean(np.any(corr != 0, axis=1)))
    out_of_code = np.any(corr[:, non_inputs] != 0, axis=1)[:, None]
    per_q = (corr[:, inputs] != 0) | (corr[:, code.n :] != 0) | out_of_code
    return float(np.mean(per_q))


# Mean single-logical-qubit infidelity across the k logical qubits from the Chi diagonal.
def _per_qubit_superop_infidelity(op: SuperOp, k: int) -> float:
    """Average single-logical-qubit infidelity across the k logical qubits from Chi diagonal."""
    if k == 1:
        return _entanglement_infidelity(op)
    diag = np.clip(np.real(np.diag(Chi(op).data)) / (1 << k), 0.0, None)
    idx = np.arange(1 << (2 * k), dtype=np.int64)
    total = sum(float(np.sum(diag[((idx >> (2 * j)) & 3) != 0])) for j in range(k))
    return float(np.clip(total / k, 0.0, 1.0))


# Shared parameter-sweep driver for block and per-logical-qubit error-rate engines.
def _simulate(
    code: StabilizerCode,
    channel: str | ChannelFamily,
    error_rates: Sequence[float] | NDArray[np.float64],
    *,
    decoder: str | StabilizerLUTDecoder,
    method: str,
    shots: int | None,
    seed: int,
    per_qubit: bool,
    sampler: BaseSamplerV2 | None = None,
) -> NDArray[np.float64]:
    p_in = np.asarray(error_rates)
    if p_in.dtype == np.bool_:
        raise ValueError("error_rates must contain numeric values, not booleans.")
    p_arr = np.asarray(p_in, dtype=np.float64)
    if p_arr.ndim != 1 or p_arr.size == 0:
        raise ValueError("error_rates must be a non-empty 1D sequence.")
    if np.any(~np.isfinite(p_arr)):
        raise ValueError("error_rates must contain only finite numbers.")
    if isinstance(channel, str) and np.any((p_arr < 0.0) | (p_arr > 1.0)):
        raise ValueError("All error_rates must lie in [0, 1].")
    if code.k == 0:
        raise ValueError("The code encodes no logical qubits (k = 0).")
    if not isinstance(decoder, StabilizerLUTDecoder) and decoder not in _DECODERS:
        raise ValueError(f"Unknown decoder {decoder!r}. Expected one of {_DECODERS}.")
    if decoder == "ml" and code.n > 10:
        raise ValueError(f"decoder='ml' requires n <= 10 (got n={code.n}).")
    if shots is not None and (
        isinstance(shots, (bool, np.bool_)) or not isinstance(shots, (int, np.integer)) or shots < 1
    ):
        raise ValueError(f"shots must be >= 1, got {shots!r}.")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)):
        raise ValueError(f"seed must be an integer, got {seed!r}.")
    seed_i = operator.index(seed)
    if sampler is not None and not isinstance(sampler, BaseSamplerV2):
        raise TypeError("sampler must be a Qiskit BaseSamplerV2 instance.")
    mode = method.lower().strip()
    if mode not in _METHODS:
        raise ValueError(f"Unknown method {method!r}. Expected one of {_METHODS}.")
    if mode == "auto":
        mode = "pauli_enumeration" if (shots is None and code.n <= 10) else "pauli_sampling"
    if mode in ("pauli_enumeration", "exact_channel") and code.n > 10:
        raise ValueError(f"method={mode!r} requires n <= 10 (got n={code.n}).")
    if code.r > 16 and not isinstance(decoder, StabilizerLUTDecoder):
        raise ValueError(
            f"Built-in LUT decoders need r <= 16 stabilizer generators (got r={code.r}). "
            "Pass a StabilizerLUTDecoder with a small max_weight, or use the PTA certificate "
            "tools, which scale to large codes."
        )

    family = _as_family(channel)
    label = _family_label(channel)
    cache: dict[str, StabilizerLUTDecoder] = {}
    out = np.zeros(p_arr.size, dtype=np.float64)

    if mode == "aer_circuit":
        num_qubits = code.n + code.k
        if num_qubits > 24:
            raise ValueError(
                f"method='aer_circuit' simulates {num_qubits} qubits (data + reference); "
                "the limit is 24."
            )
        n_shots = 4096 if shots is None else operator.index(shots)
        if n_shots < 1:
            raise ValueError(f"shots must be >= 1, got {shots!r}.")

    per_p_channels = [_as_per_qubit(code, family(float(p_val))) for p_val in p_arr]

    if mode == "exact_channel":
        for i, chs in enumerate(per_p_channels):
            dec = _resolve_decoder(code, decoder, chs, cache)
            lc = logical_channel(code, chs, decoder=dec)
            out[i] = (
                _per_qubit_superop_infidelity(lc.superop, code.k) if per_qubit else lc.infidelity
            )
        return out

    if mode == "aer_circuit":
        from paulicert.circuits import _logical_memory_circuit, _memory_pauli_frame_maps

        enc, u_after, inputs, non_inputs, s_basis, flip_mat = _memory_pauli_frame_maps(code)
        decs: list[StabilizerLUTDecoder] = []
        qcs = []
        for channels in per_p_channels:
            decs.append(_resolve_decoder(code, decoder, channels, cache))
            qcs.append(
                _logical_memory_circuit(
                    code,
                    channels,
                    enc=enc,
                    u_after=u_after,
                    inputs=inputs,
                )
            )
        if sampler is not None:
            try:
                pubs = sampler.run(qcs, shots=n_shots).result()
            except QiskitError as exc:
                if any(inst.operation.name == "kraus" for qc in qcs for inst in qc.data):
                    raise ValueError(
                        "The supplied BaseSamplerV2 could not execute non-unitary Kraus noise "
                        "instructions; use qiskit_aer.primitives.SamplerV2 (default) for "
                        "non-unitary channels."
                    ) from exc
                raise
            for i, dec in enumerate(decs):
                out[i] = _decode_aer_pub(
                    pubs[i], code, dec, per_qubit, inputs, non_inputs, s_basis, flip_mat
                )
            return out
        from qiskit_aer.primitives import SamplerV2 as AerSamplerV2

        sim_method = "density_matrix" if (code.n + code.k) <= 12 else "statevector"
        for i, (qc, dec) in enumerate(zip(qcs, decs, strict=True)):
            aer_sampler = AerSamplerV2(
                options={
                    "backend_options": {"method": sim_method},
                    "run_options": {"seed_simulator": seed_i + i},
                }
            )
            pub = aer_sampler.run([qc], shots=n_shots).result()[0]
            out[i] = _decode_aer_pub(
                pub, code, dec, per_qubit, inputs, non_inputs, s_basis, flip_mat
            )
        return out

    _maybe_warn_pta(code, per_p_channels, label)

    if mode == "pauli_enumeration":
        q_idx = np.arange(code.n, dtype=np.intp)[None, :]
        for i, channels in enumerate(per_p_channels):
            dec = _resolve_decoder(code, decoder, channels, cache)
            failed, frac, counts, col = _exact_pauli_space(code, dec)
            twirls = np.array([pauli_twirl(ch) for ch in channels], dtype=np.float64)
            if np.allclose(twirls, twirls[0]):
                weights = np.prod(np.power(twirls[0][None, :], counts), axis=1)
            else:
                weights = np.prod(twirls[q_idx, col], axis=1)
            vals = frac if per_qubit else failed.astype(np.float64)
            out[i] = float(np.clip(np.sum(vals * weights), 0.0, 1.0))
        return out

    n_shots = 10_000 if shots is None else operator.index(shots)
    if n_shots < 1:
        raise ValueError(f"shots must be >= 1, got {shots!r}.")
    rng = np.random.default_rng(seed_i)
    for i, channels in enumerate(per_p_channels):
        dec = _resolve_decoder(code, decoder, channels, cache)
        twirls = np.array([pauli_twirl(ch) for ch in channels], dtype=np.float64)
        ex, ez = _sample_pauli_errors(rng, n_shots, code.n, twirls)
        pred_ex, pred_ez = dec.decode_batch(compute_syndrome(code.h_x, code.h_z, ex, ez))
        res_ex, res_ez = ex ^ pred_ex, ez ^ pred_ez
        vals = (
            dec.evaluate_qber(res_ex, res_ez)
            if per_qubit
            else dec.evaluate_word_errors(res_ex, res_ez).astype(np.float64)
        )
        out[i] = float(np.mean(vals))
    return out


# Probability that the decoded block suffers any logical error, for each physical error rate.
def block_logical_error_rate(
    code: StabilizerCode,
    channel: str | ChannelFamily,
    error_rates: Sequence[float] | NDArray[np.float64],
    *,
    decoder: str | StabilizerLUTDecoder = "min_weight",
    method: str = "auto",
    shots: int | None = None,
    seed: int = 42,
    sampler: BaseSamplerV2 | None = None,
) -> NDArray[np.float64]:
    """Return the block logical error rate $1 - F_e$ of one round of error correction.

    Args:
        code: The stabilizer code.
        channel: Name in :data:`~paulicert.noise.CHANNEL_FAMILIES` or a callable
            ``param -> QuantumChannel`` (broadcast to every data qubit) or
            ``param -> Sequence[QuantumChannel]`` (one channel per data qubit, e.g. selective
            twirling).
        error_rates: 1D sequence of channel parameters to sweep ($p \\in [0, 1]$ for named
            families; any finite parameter such as gate duration $t$ or angle $\\theta$ for custom
            callables).
        decoder: ``"min_weight"``, ``"mpe"`` (most probable error), ``"ml"`` (coset maximum
            likelihood, $n \\le 10$), or a prebuilt :class:`~paulicert.decode.StabilizerLUTDecoder`.
            ``"mpe"`` and ``"ml"`` are rebuilt for the twirled channel at each swept point.
        method: ``"auto"``, ``"pauli_enumeration"``, ``"pauli_sampling"``, ``"exact_channel"``
            ($n \\le 10$), or ``"aer_circuit"`` (see module docstring). ``"auto"`` picks
            ``"pauli_enumeration"`` when ``shots`` is None and $n \\le 10$.
        shots: Number of samples for the sampling engines.
        seed: Random seed.
        sampler: Optional Qiskit V2 :class:`~qiskit.primitives.BaseSamplerV2` primitive used when
            ``method="aer_circuit"`` (all swept circuits are submitted in a single batched
            ``sampler.run(...)`` call; defaults to :class:`~qiskit_aer.primitives.SamplerV2`, as
            non-unitary Kraus channels require an Aer-backed or noise-capable sampler).
    """
    return _simulate(
        code,
        channel,
        error_rates,
        decoder=decoder,
        method=method,
        shots=shots,
        seed=seed,
        per_qubit=False,
        sampler=sampler,
    )


# Average fraction of logical qubits that suffer an error, for each physical error rate.
def logical_error_rate_per_qubit(
    code: StabilizerCode,
    channel: str | ChannelFamily,
    error_rates: Sequence[float] | NDArray[np.float64],
    *,
    decoder: str | StabilizerLUTDecoder = "min_weight",
    method: str = "auto",
    shots: int | None = None,
    seed: int = 42,
    sampler: BaseSamplerV2 | None = None,
) -> NDArray[np.float64]:
    """Return the mean fraction of the $k$ logical qubits hit by a logical error.

    Logical qubit $l$ counts as erred if the residual error anticommutes with $\\bar{X}_l$ or
    $\\bar{Z}_l$. Equals :func:`block_logical_error_rate` for $k = 1$. Arguments are the same.
    """
    return _simulate(
        code,
        channel,
        error_rates,
        decoder=decoder,
        method=method,
        shots=shots,
        seed=seed,
        per_qubit=True,
        sampler=sampler,
    )


@dataclass(frozen=True)
class LogicalChannel:
    """Result of :func:`logical_channel`.

    Attributes:
        superop: The decoded $k$-qubit logical channel under the true physical noise.
        twirled_superop: The same under the Pauli-twirled physical noise.
        infidelity: $1 - F_e$ of ``superop`` (the block logical error rate).
        twirled_infidelity: $1 - F_e$ of ``twirled_superop`` (what Pauli engines report).
    """

    superop: SuperOp
    twirled_superop: SuperOp
    infidelity: float
    twirled_infidelity: float

    # Ratio of true logical infidelity to Pauli-twirled logical infidelity.
    @property
    def gap(self) -> float:
        """Ratio ``infidelity / twirled_infidelity`` (1 means the PTA is exact)."""
        if self.twirled_infidelity == 0.0:
            return 1.0 if self.infidelity == 0.0 else math.inf
        return self.infidelity / self.twirled_infidelity

    # Normalized Choi trace distance in [0, 1] between true and twirled logical superoperators.
    @property
    def choi_distance(self) -> float:
        """Normalized Choi trace distance between ``superop`` and ``twirled_superop``.

        Defined as $\\frac{1}{2}\\|J(\\Lambda)/2^k - J(\\Lambda_{\\mathrm{PTA}})/2^k\\|_1
        \\in [0, 1]$, satisfying
        $D_{\\mathrm{Choi}} \\le \\frac{1}{2}\\|\\Lambda - \\Lambda_{\\mathrm{PTA}}\\|_\\diamond
        \\le 2^k D_{\\mathrm{Choi}}$. Vanishes if and only if
        $\\Lambda = \\Lambda_{\\mathrm{PTA}}$ identically (including off-diagonal coherences).
        """
        j_true = np.asarray(Choi(self.superop).data, dtype=np.complex128)
        j_pta = np.asarray(Choi(self.twirled_superop).data, dtype=np.complex128)
        dim_in = float(math.prod(self.superop.input_dims()))
        delta = (j_true - j_pta) / dim_in
        return 0.5 * float(np.sum(np.linalg.svd(delta, compute_uv=False)))


# Build or validate the lookup-table decoder for a concrete list of per-qubit twirl distributions.
def _decoder_for_channels(
    code: StabilizerCode,
    decoder: str | StabilizerLUTDecoder,
    twirls: NDArray[np.float64],
) -> StabilizerLUTDecoder:
    if isinstance(decoder, StabilizerLUTDecoder):
        return decoder
    if decoder == "min_weight":
        return StabilizerLUTDecoder(code)
    if decoder == "ml":
        return build_ml_decoder(code, twirls)
    if decoder == "mpe":
        twirls_mpe = twirls.copy()
        twirls_mpe[:, 0] = np.maximum(twirls_mpe[:, 0], 1e-15)
        return build_mpe_lut(code, twirls_mpe)
    raise ValueError(f"Unknown decoder {decoder!r}. Expected one of {_DECODERS}.")


# Decoded logical channel as a SuperOp, for a list of n per-qubit channels.
def _decoded_superop(
    code: StabilizerCode,
    channels: list[QuantumChannel],
    d_ops: NDArray[np.complex128],
    v_iso: NDArray[np.complex128],
) -> SuperOp:
    n, kdim = code.n, v_iso.shape[1]
    s_ops = []
    for ch in channels:
        ks = np.asarray(Kraus(ch).data, dtype=np.complex128)
        s_ops.append(np.einsum("mab,mdc->adbc", ks, ks.conj()).reshape(4, 4))

    m = np.einsum("ra,cb->rcab", v_iso, v_iso.conj()).reshape((2,) * (2 * n) + (kdim * kdim,))
    perm = [ax for j in range(n) for ax in (n - 1 - j, 2 * n - 1 - j)] + [2 * n]
    t = m.transpose(perm).reshape((4,) * n + (kdim * kdim,))
    for j in range(n):
        t = np.moveaxis(t, j, 0)
        t = (s_ops[j] @ t.reshape(4, -1)).reshape((4, *t.shape[1:]))
        t = np.moveaxis(t, 0, j)
    inv_perm = np.argsort(perm)
    m_out = (
        t.reshape((2,) * (2 * n) + (kdim * kdim,))
        .transpose(inv_perm)
        .reshape(1 << n, 1 << n, kdim * kdim)
    )
    n_synd = d_ops.shape[0]
    dm = (d_ops.reshape(n_synd * kdim, 1 << n) @ m_out.reshape(1 << n, -1)).reshape(
        n_synd, kdim, 1 << n, kdim * kdim
    )
    out = (
        (
            dm.transpose(0, 1, 3, 2).reshape(n_synd, kdim * kdim * kdim, 1 << n)
            @ d_ops.conj().transpose(0, 2, 1)
        )
        .sum(axis=0)
        .reshape(kdim, kdim * kdim, kdim)
        .transpose(0, 2, 1)
        .reshape(kdim, kdim, kdim, kdim)
    )
    data = out.transpose(1, 0, 3, 2).reshape(kdim * kdim, kdim * kdim)
    return SuperOp(data)


# Entanglement infidelity 1 - F_e via Householder orthogonal-complement projection.
def _entanglement_infidelity(op: SuperOp) -> float:
    """Compute $1 - F_e(\\Lambda) = \\operatorname{Tr}((I - |\\Phi^+\\rangle\\langle\\Phi^+|)
    J(\\Lambda)/d)$ via a Householder reflection sending $|\\Phi^+\\rangle \\mapsto -e_0$,
    avoiding catastrophic cancellation in ``1.0 - process_fidelity(op)`` at small error rates.
    """
    dim = math.prod(op.input_dims())
    j = np.asarray(Choi(op).data, dtype=np.complex128) / dim
    phi = np.eye(dim, dtype=np.float64).reshape(-1) / math.sqrt(dim)
    u = phi.copy()
    u[0] += 1.0
    u /= float(np.linalg.norm(u))
    hj = j - 2.0 * np.outer(u, u @ j)
    diag = np.diag(hj) - 2.0 * (hj @ u) * u
    return float(np.clip(np.real(diag[1:]).sum(), 0.0, 1.0))


_LOGICAL_ISO_CACHE: OrderedDict[
    tuple[bytes, bytes, bytes, bytes, bytes],
    tuple[NDArray[np.complex128], NDArray[np.complex128]],
] = OrderedDict()
_MAX_ISO_CACHE = 8


# Build and LRU-cache the encoding isometry V and syndrome recovery operators D_s = V^dagger R_s.
def _cached_isometry_and_recoveries(
    code: StabilizerCode,
    dec: StabilizerLUTDecoder,
) -> tuple[NDArray[np.complex128], NDArray[np.complex128]]:
    from paulicert.circuits import encoding_circuit

    ordered_recs = [rec for _, rec in sorted(dec._table.items())]
    lut_bytes = b"".join(ex.tobytes() + ez.tobytes() for ex, ez in ordered_recs)
    key = (
        code.h_x.tobytes(),
        code.h_z.tobytes(),
        code.x_bar.tobytes(),
        code.z_bar.tobytes(),
        lut_bytes,
    )
    if key in _LOGICAL_ISO_CACHE:
        _LOGICAL_ISO_CACHE.move_to_end(key)
        return _LOGICAL_ISO_CACHE[key]

    enc = encoding_circuit(code)
    u = Operator(enc).data
    inputs = enc.metadata["logical_inputs"]
    cols = [sum(((a >> i) & 1) << q for i, q in enumerate(inputs)) for a in range(1 << code.k)]
    v_iso = np.asarray(u[:, cols], dtype=np.complex128)
    recoveries = [
        Pauli((ez.astype(bool), ex.astype(bool))).to_matrix(sparse=True) for ex, ez in ordered_recs
    ]
    d_ops = np.stack([(r @ v_iso).conj().T for r in recoveries]).astype(np.complex128)
    result = (v_iso, d_ops)
    _LOGICAL_ISO_CACHE[key] = result
    if len(_LOGICAL_ISO_CACHE) > _MAX_ISO_CACHE:
        _LOGICAL_ISO_CACHE.popitem(last=False)
    return result


# Exact decoded logical channel under the true noise and under its Pauli twirl (n <= 10).
def logical_channel(
    code: StabilizerCode,
    channel: QuantumChannel | Sequence[QuantumChannel],
    *,
    decoder: str | StabilizerLUTDecoder = "min_weight",
) -> LogicalChannel:
    """Compute the exact logical channel of one round of ideal-syndrome error correction.

    The physical channel acts independently on each data qubit; syndrome measurement is ideal
    and recovery is the decoder's Pauli correction. The same is done for the Pauli-twirled
    physical channel, so ``result.gap`` measures the error of the Pauli twirl approximation.

    Args:
        code: Stabilizer code with $n \\le 10$.
        channel: One single-qubit channel for every qubit, or a sequence of ``n`` channels.
        decoder: ``"min_weight"``, ``"mpe"``, ``"ml"`` (built from the twirled channel) or a
            :class:`~paulicert.decode.StabilizerLUTDecoder`. The same decoder is used for the
            true and the twirled noise.
    """
    from paulicert._gf2 import rank_gf2

    if code.n > 10:
        raise ValueError(
            f"logical_channel works with dense 2^n matrices; needs n <= 10 (got {code.n})."
        )
    if code.k == 0:
        raise ValueError("The code encodes no logical qubits (k = 0).")
    channels = _as_per_qubit(code, channel)
    twirls = np.array([pauli_twirl(ch) for ch in channels])
    dec = _decoder_for_channels(code, decoder, twirls)
    rank = rank_gf2(np.hstack([code.h_x, code.h_z]))
    if len(dec._table) != 1 << rank:
        raise ValueError("The decoder's table does not cover every syndrome; increase max_weight.")

    v_iso, d_ops = _cached_isometry_and_recoveries(code, dec)

    twirled = [pauli_channel(*t[1:]) for t in twirls]
    true_op = _decoded_superop(code, channels, d_ops, v_iso)
    pta_op = _decoded_superop(code, twirled, d_ops, v_iso)
    return LogicalChannel(
        superop=true_op,
        twirled_superop=pta_op,
        infidelity=_entanglement_infidelity(true_op),
        twirled_infidelity=_entanglement_infidelity(pta_op),
    )


# Probability that more than t of n qubits err: a bounded-distance reference curve.
def bounded_distance_estimate(error_rates: ArrayLike, n: int, t: int) -> NDArray[np.float64]:
    """Return $\\sum_{w > t} \\binom{n}{w} p^w (1 - p)^{n - w}$.

    Upper-bounds the block failure of any decoder correcting all errors of weight $\\le t$
    under i.i.d. noise with single-qubit error probability $p$. Not the true logical error
    rate: degenerate codes and channel-aware decoders can do much better.
    """
    if (
        isinstance(n, bool)
        or isinstance(t, bool)
        or not isinstance(n, (int, np.integer))
        or not isinstance(t, (int, np.integer))
        or n < 1
        or not (0 <= t <= n)
    ):
        raise ValueError(f"Invalid parameters n={n!r}, t={t!r}.")
    n_i, t_i = operator.index(n), operator.index(t)
    p_in = np.asarray(error_rates)
    if p_in.dtype == np.bool_:
        raise ValueError("error_rates must contain finite probabilities in [0, 1].")
    p = np.asarray(p_in, dtype=np.float64)
    if np.any(~np.isfinite(p)) or np.any((p < 0.0) | (p > 1.0)):
        raise ValueError("error_rates must contain finite probabilities in [0, 1].")
    out = np.zeros_like(p)
    for w in range(t_i + 1, n_i + 1):
        out += math.comb(n_i, w) * p**w * (1.0 - p) ** (n_i - w)
    return np.clip(out, 0.0, 1.0)


# Physical error rate where the logical error rate crosses the physical one (log-log interpolation).
def pseudo_threshold(error_rates: ArrayLike, logical_rates: ArrayLike) -> float | None:
    """Return $p^*$ with ``logical_rate(p*) == p*``, or None if the curves do not cross."""
    p_in = np.asarray(error_rates)
    q_in = np.asarray(logical_rates)
    if p_in.dtype == np.bool_ or q_in.dtype == np.bool_:
        raise ValueError("error_rates and logical_rates must contain numeric values, not booleans.")
    p_raw = np.asarray(p_in, dtype=np.float64)
    q_raw = np.asarray(q_in, dtype=np.float64)
    if p_raw.ndim != 1 or q_raw.ndim != 1 or p_raw.shape != q_raw.shape or p_raw.size < 2:
        raise ValueError("error_rates and logical_rates must be 1D arrays of equal length >= 2.")
    if np.any(~np.isfinite(p_raw)) or np.any(~np.isfinite(q_raw)):
        raise ValueError("error_rates and logical_rates must contain finite values.")
    if np.any((p_raw < 0.0) | (p_raw > 1.0)):
        raise ValueError("error_rates must lie in [0, 1].")
    if np.any(q_raw < 0.0):
        raise ValueError("logical_rates must be non-negative.")
    if np.unique(p_raw).size != p_raw.size:
        raise ValueError("error_rates must contain distinct values.")
    ok = (p_raw > 0.0) & (p_raw < 1.0)
    p, q = p_raw[ok], q_raw[ok]
    if p.size < 2:
        return None
    order = np.argsort(p, kind="mergesort")
    p, q = p[order], q[order]
    if q[0] == p[0] and q[1] > p[1]:
        return float(p[0])
    for i in range(p.size - 1):
        d0 = float(q[i] - p[i])
        d1 = float(q[i + 1] - p[i + 1])
        if d0 < 0.0 <= d1:
            if q[i] > 0.0:
                lp0 = math.log10(float(p[i]))
                lp1 = math.log10(float(p[i + 1]))
                ld0 = math.log10(float(q[i])) - lp0
                ld1 = math.log10(float(q[i + 1])) - lp1
                frac = -ld0 / (ld1 - ld0) if ld1 != ld0 else 0.0
                return float(10.0 ** (lp0 + frac * (lp1 - lp0)))
            lin_frac = -d0 / (d1 - d0)
            return float(p[i] + lin_frac * (p[i + 1] - p[i]))
    return None


__all__ = [
    "LogicalChannel",
    "PauliTwirlApproximationWarning",
    "block_logical_error_rate",
    "bounded_distance_estimate",
    "logical_channel",
    "logical_error_rate_per_qubit",
    "pseudo_threshold",
]
