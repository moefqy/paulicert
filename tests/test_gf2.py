"""GF(2)/GF(4) linear algebra used by the code constructions."""

from __future__ import annotations

import numpy as np
import pytest

from paulicert._gf2 import (
    build_block_diag,
    build_symplectic,
    check_sip,
    compute_distance,
    compute_nkr,
    derive_logicals,
    gf4_to_symplectic,
    kernel_gf2,
    parse_matrix,
    rank_gf2,
    rref_gf2,
    to_standard_form,
    validate_gf2,
    validate_gf4,
)
from paulicert.codes import build_stabilizer_code, get_preset_code


# Validate GF(2)/GF(4) array checks and string matrix parsing.
def test_gf2_gf4_validation_and_parsing() -> None:
    m_gf2 = parse_matrix("1 0 1; 0 1 1", base=2)
    assert m_gf2.shape == (2, 3)
    assert np.array_equal(validate_gf2(m_gf2), m_gf2)
    m_gf4 = parse_matrix("1 2 3 0 0\n0 1 2 3 0", base=4)
    assert m_gf4.shape == (2, 5)
    assert np.array_equal(validate_gf4(m_gf4), m_gf4)
    with pytest.raises(ValueError, match="binary"):
        validate_gf2([[1, 2]])
    with pytest.raises(ValueError, match="GF\\(4\\)"):
        validate_gf4([[0, 4]])
    with pytest.raises(ValueError, match="empty"):
        parse_matrix("   ")


# Verify GF(2) RREF pivots, matrix rank, and right null-space basis on the Hamming check matrix.
def test_gf2_rref_rank_kernel() -> None:
    h_steane = parse_matrix("0 0 0 1 1 1 1; 0 1 1 0 0 1 1; 1 0 1 0 1 0 1")
    _, pivots = rref_gf2(h_steane)
    assert pivots == [0, 1, 3]
    assert rank_gf2(h_steane) == 3
    kern = kernel_gf2(h_steane)
    assert kern.shape == (4, 7)
    assert np.all((h_steane @ kern.T) % 2 == 0)


# Verify symplectic block assembly, commutation checks, and GF(4)-to-symplectic conversion.
def test_symplectic_construction_and_sip() -> None:
    hx = parse_matrix("1 0 0 1 0; 0 1 0 0 1; 1 0 1 0 0; 0 1 0 1 0")
    hz = parse_matrix("0 1 1 0 0; 0 0 1 1 0; 0 0 0 1 1; 1 0 0 0 1")
    assert build_symplectic(hx, hz).shape == (4, 10)
    assert check_sip(hx, hz)
    assert compute_nkr(hx, hz) == (5, 1, 4)
    assert not check_sip(parse_matrix("1 1 0; 0 0 0"), parse_matrix("0 0 0; 1 0 1"))
    hx_css, hz_css = build_block_diag([[1, 1, 0]], [[0, 1, 1]])
    assert hx_css.shape == hz_css.shape == (2, 3)
    # GF(4) -> symplectic (1 -> X, 2 -> Z, 3 -> Y)
    h_gf4 = parse_matrix("1 2 2 1 0; 0 1 2 2 1; 1 0 1 2 2; 2 1 0 1 2", base=4)
    gx, gz = gf4_to_symplectic(h_gf4)
    assert np.array_equal(gx, hx) and np.array_equal(gz, hz)
    code = build_stabilizer_code(h_gf4=h_gf4, code_type="custom", name="Custom [[5,1,3]]")
    assert (code.n, code.k, code.d) == (5, 1, 3)


# Verify Gottesman standard-form column swaps, logical derivation, and distance on Shor [[9, 1, 3]].
def test_shor_standard_form_needs_column_permutation() -> None:
    shor = get_preset_code("9-1-3-shor")
    assert shor.is_permuted
    sf = to_standard_form(shor.h_x, shor.h_z)
    assert sf.col_perm != list(range(9))
    logicals = derive_logicals(sf)
    assert logicals["X_bar"].shape == (1, 18)
    assert compute_distance(shor.h_sym, logicals["X_bar"], logicals["Z_bar"]) == 3


# Verify bit-packed uint64 rref_gf2 and rank_gf2 across 64-bit word boundaries.
def test_bitpacked_rref_and_rank_multiword_edges() -> None:
    """Verify bit-packed uint64 rref_gf2 and rank_gf2 across 64-bit word boundaries."""
    rng = np.random.default_rng(99)
    for rows, cols in [(0, 5), (5, 0), (1, 1), (8, 63), (8, 64), (8, 65), (40, 130)]:
        m = rng.integers(0, 2, size=(rows, cols), dtype=np.uint8)
        rref, pivs = rref_gf2(m)
        assert rref.shape == (rows, cols)
        assert rank_gf2(m) == len(pivs)
        # Pivot columns form the identity on the first len(pivs) rows
        for idx, col in enumerate(pivs):
            assert rref[idx, col] == 1
            assert int(rref[:, col].sum()) == 1
        # Zero rows below rank
        assert int(rref[len(pivs) :].sum()) == 0
