"""Every number and claim in the README's opening sections, checked against the code."""

from __future__ import annotations

import numpy as np
import pytest

import paulicert as pc
from paulicert._gf2 import rank_gf2
from paulicert.decode import pauli_string_to_symplectic

STEANE = pc.get_preset_code("7-1-3-steane")
COH_X = pc.CHANNEL_FAMILIES["coherent_x"]


# Format binary symplectic vectors (ex, ez) as a textbook left-to-right Pauli string.
def _label(ex: np.ndarray, ez: np.ndarray) -> str:  # qubit 0 on the left
    return "".join("IXZY"[int(x) + 2 * int(z)] for x, z in zip(ex, ez, strict=True))


# Verify every cell of the opening Steane break-even table in README.md.
@pytest.mark.parametrize(
    ("p", "pauli_pct", "true_pct"),
    [
        (0.010, 0.20, 0.59),
        (0.015, 0.44, 1.28),
        (0.020, 0.76, 2.19),
        (0.030, 1.64, 4.60),
        (0.050, 4.15, 11.06),
    ],
)
def test_headline_table(p: float, pauli_pct: float, true_pct: float) -> None:
    lc = pc.logical_channel(STEANE, COH_X(p))
    assert round(100 * lc.twirled_infidelity, 2) == pauli_pct
    assert round(100 * lc.infidelity, 2) == true_pct


# Verify the 6.5% Pauli vs. 1.8% true coherent pseudo-thresholds quoted in README.md.
def test_break_even_points() -> None:
    grid = np.round(np.arange(0.005, 0.0805, 0.0025), 4)
    lcs = [pc.logical_channel(STEANE, COH_X(float(p))) for p in grid]
    pauli = pc.pseudo_threshold(grid, [lc.twirled_infidelity for lc in lcs])
    true = pc.pseudo_threshold(grid, [lc.infidelity for lc in lcs])
    assert pauli is not None and round(pauli, 3) == 0.065
    assert true is not None and round(true, 3) == 0.018


# Verify the textbook Steane stabilizer generators and logical X_bar printed in README.md.
def test_stabilizers_as_printed() -> None:
    labels = [_label(STEANE.h_x[i], STEANE.h_z[i]) for i in range(6)]
    assert labels == ["XIIXIXX", "IXIXXIX", "IIXIXXX", "ZIIZIZZ", "IZIZZIZ", "IIZIZZZ"]
    n = STEANE.n
    assert _label(STEANE.x_bar[0, :n], STEANE.x_bar[0, n:]) == "IIIXXXI"


# Verify the Steane syndrome 000110 recovery and three colliding weight-2 X errors.
def test_worked_syndrome_000110() -> None:
    h = np.hstack([STEANE.h_x, STEANE.h_z])
    xbar = STEANE.x_bar[0]
    dec = pc.StabilizerLUTDecoder(STEANE)
    rx, rz = dec.decode_batch(np.array([[0, 0, 0, 1, 1, 0]], dtype=np.uint8))
    assert _label(rx[0], rz[0]) == "IIIXIII"
    for err in ("IIIXIII", "XXIIIII", "IIXIIIX", "IIIIXXI"):
        ex, ez = pauli_string_to_symplectic(err)
        assert "".join(map(str, pc.compute_syndrome(STEANE.h_x, STEANE.h_z, ex, ez))) == "000110"
        residual = np.concatenate([ex ^ rx[0], ez ^ rz[0]])
        in_stabilizers = rank_gf2(np.vstack([h, residual])) == rank_gf2(h)
        is_logical = rank_gf2(np.vstack([h, residual ^ xbar])) == rank_gf2(h)
        assert in_stabilizers is (err == "IIIXIII")
        assert is_logical is (err != "IIIXIII")


# Verify the 21p^2 vs. 63p^2 leading-order Steane coefficients and [[5, 1, 3]] fidelity immunity.
def test_small_p_coefficients_and_five_qubit_immunity() -> None:
    lc = pc.logical_channel(STEANE, COH_X(1e-4))
    assert lc.twirled_infidelity / 1e-8 == pytest.approx(21, rel=2e-3)
    assert lc.infidelity / 1e-8 == pytest.approx(63, rel=2e-3)
    five = pc.get_preset_code("5-1-3-perfect")
    assert pc.logical_channel(five, COH_X(0.01)).gap == pytest.approx(1.0, abs=1e-8)
    assert pc.pauli_exact(five, COH_X(0.01)).exact


# Verify the summary numbers in README.md's "What paulicert does" table.
def test_what_paulicert_does_table() -> None:
    cert = pc.pauli_exact(STEANE, COH_X(0.01))
    assert not cert.exact and cert.num_witnesses == 7
    assert round(pc.logical_channel(STEANE, COH_X(0.01)).gap, 2) == 2.93
    ts = pc.minimal_twirl_set(STEANE, COH_X(0.01))
    assert len(ts.qubits) == 3 and ts.provably_minimal
    with pytest.warns(pc.PauliTwirlApproximationWarning):
        pc.block_logical_error_rate(STEANE, "coherent_x", [0.01])


# Verify the [[9, 1, 3]] XZZX surface code and [[108, 8, 10]] BB twirl-reduction highlights.
def test_readme_xzzx_surface_and_bb108_highlights() -> None:
    # Build a 9-qubit Qiskit-order Pauli label from X and Z support indices.
    def _lbl(xs: tuple[int, ...] = (), zs: tuple[int, ...] = ()) -> str:
        chars = ["I"] * 9
        for q in xs:
            chars[8 - q] = "X"
        for q in zs:
            chars[8 - q] = "Z"
        return "".join(chars)

    surf = pc.from_pauli_list(
        [
            _lbl(xs=(0, 1, 3, 4)),
            _lbl(xs=(4, 5, 7, 8)),
            _lbl(xs=(1, 2)),
            _lbl(xs=(6, 7)),
            _lbl(zs=(1, 2, 4, 5)),
            _lbl(zs=(3, 4, 6, 7)),
            _lbl(zs=(0, 3)),
            _lbl(zs=(5, 8)),
        ]
    )
    xzzx = pc.deform_stabilizer_code(surf, {1: "H", 3: "H", 5: "H", 7: "H"})
    ch_z = pc.CHANNEL_FAMILIES["coherent_z"](0.01)
    assert pc.pauli_exact(surf, ch_z).num_witnesses == 15
    assert round(pc.logical_channel(surf, ch_z).gap, 2) == 2.73
    assert pc.pauli_exact(xzzx, ch_z).exact
    assert pc.logical_channel(xzzx, ch_z).gap == pytest.approx(1.0, abs=1e-8)

    bb108 = pc.build_bivariate_bicycle_code(
        9, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], d=10
    )
    bb108_x = pc.deform_stabilizer_code(bb108, "xzzx")
    assert len(pc.minimal_twirl_set(bb108, ch_z).qubits) == 50
    assert len(pc.minimal_twirl_set(bb108_x, ch_z).qubits) == 2
