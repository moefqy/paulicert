"""Smoke tests for the plotting helpers (Agg backend, no display)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402

from paulicert import (  # noqa: E402
    get_preset_code,
    plot_logical_error_rates,
    plot_pauli_twirl,
    plot_stabilizer_tableau,
)


# Verify that all three plotting helpers render without error under the headless Agg backend.
def test_plots_render(tmp_path) -> None:  # type: ignore[no-untyped-def]
    ps = np.array([1e-3, 1e-2, 1e-1])
    ax = plot_logical_error_rates(ps, {"a": ps**2, "b": ps**3})
    assert len(ax.lines) == 3  # two curves + physical reference
    ax.figure.savefig(tmp_path / "rates.png")
    ax = plot_pauli_twirl("amplitude_damping", ps)
    assert len(ax.lines) == 3
    ax = plot_stabilizer_tableau(get_preset_code("5-1-3-perfect"))
    assert ax.get_title().startswith("[[5,1,3]]")


# Reject mismatched curve lengths, 2D error_rates, and non-finite inputs in plotting helpers.
def test_plot_input_validation() -> None:
    import pytest

    ps = np.array([1e-3, 1e-2, 1e-1])
    with pytest.raises(ValueError, match="shape"):
        plot_logical_error_rates(ps, {"bad": [0.01, 0.02]})
    with pytest.raises(ValueError, match="1D"):
        plot_logical_error_rates([[1e-2, 1e-1]], {"bad": [[1e-3, 1e-2]]})
    with pytest.raises(ValueError, match="finite"):
        plot_pauli_twirl("depolarizing", [0.01, float("nan")])
