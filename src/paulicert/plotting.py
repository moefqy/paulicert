"""Minimal plots: logical error rate curves, Pauli twirl of a channel, stabilizer tableau."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike
from qiskit.quantum_info.operators.channel.quantum_channel import QuantumChannel

from paulicert.codes import StabilizerCode
from paulicert.noise import ChannelFamily, _as_family, _family_label, pauli_twirl

if TYPE_CHECKING:
    from matplotlib.axes import Axes

_OKABE_ITO = ("#D55E00", "#0072B2", "#009E73", "#E69F00", "#CC79A7", "#56B4E9")
_PLOT_RC: Any = {
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
    "mathtext.fontset": "stix",
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.85,
}


# Return `ax` if supplied, or create a styled publication-ready Matplotlib Axes.
def _axes(ax: Axes | None) -> Axes:
    if ax is not None:
        return ax
    import matplotlib.pyplot as plt

    with plt.rc_context(_PLOT_RC):
        _, new_ax = plt.subplots(figsize=(5.6, 4.0), constrained_layout=True)
    return new_ax


# Apply clean spine and major/minor grid styling to a line-plot Axes.
def _style_line_axes(ax: Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, which="major", color="#dfdfdf", linewidth=0.65)
    ax.grid(True, which="minor", color="#f1f1f1", linewidth=0.45)


# Log-log logical error rate curves against the physical error rate.
def plot_logical_error_rates(
    error_rates: ArrayLike,
    curves: Mapping[str, ArrayLike],
    *,
    show_physical: bool = True,
    ylabel: str = "Logical error rate",
    ax: Axes | None = None,
) -> Axes:
    """Plot ``{label: logical_rates}`` against ``error_rates`` on log-log axes.

    With ``show_physical=True`` the line $p_L = p$ is drawn for reference.
    """
    import matplotlib.pyplot as plt

    with plt.rc_context(_PLOT_RC):
        p_in = np.asarray(error_rates)
        if p_in.dtype == np.bool_:
            raise ValueError("error_rates must be a non-empty 1D array of finite numbers.")
        p = np.asarray(p_in, dtype=np.float64)
        if p.ndim != 1 or p.size == 0 or np.any(~np.isfinite(p)):
            raise ValueError("error_rates must be a non-empty 1D array of finite numbers.")
        checked: list[tuple[str, np.ndarray]] = []
        for label, vals in curves.items():
            v_in = np.asarray(vals)
            if v_in.dtype == np.bool_:
                raise ValueError(f"Curve {label!r} must contain numeric values, not booleans.")
            v = np.asarray(v_in, dtype=np.float64)
            if v.shape != p.shape or np.any(~np.isfinite(v)):
                raise ValueError(
                    f"Curve {label!r} must match error_rates shape {p.shape} with finite values, "
                    f"got shape {v.shape}."
                )
            checked.append((label, v))
        ax = _axes(ax)
        for idx, (label, v) in enumerate(checked):
            ok = (p > 0) & (v > 0)
            ax.loglog(
                p[ok],
                v[ok],
                marker="o",
                markersize=4.2,
                linewidth=1.8,
                color=_OKABE_ITO[idx % len(_OKABE_ITO)],
                label=label,
            )
        if show_physical:
            ok = p > 0
            ax.loglog(
                p[ok], p[ok], "--", color="#181a1f", linewidth=1.1, label="physical ($p_L = p$)"
            )
        ax.set_xlabel("Physical error rate $p$")
        ax.set_ylabel(ylabel)
        _style_line_axes(ax)
        ax.legend(frameon=True, facecolor="#ffffff", edgecolor="#d5d9e0", fontsize=8.5)
    return ax


# Pauli-twirl probabilities (p_X, p_Y, p_Z) of a channel family across p.
def plot_pauli_twirl(
    channel: str | ChannelFamily,
    error_rates: Sequence[float] | ArrayLike,
    *,
    ax: Axes | None = None,
) -> Axes:
    """Plot $p_X, p_Y, p_Z$ of the Pauli twirl of ``channel(p)`` against $p$."""
    import matplotlib.pyplot as plt

    family = _as_family(channel)
    p_in = np.asarray(error_rates)
    if p_in.dtype == np.bool_:
        raise ValueError("error_rates must be a non-empty 1D array of finite numbers.")
    p = np.asarray(p_in, dtype=np.float64)
    if p.ndim != 1 or p.size == 0 or np.any(~np.isfinite(p)):
        raise ValueError("error_rates must be a non-empty 1D array of finite numbers.")
    rows: list[tuple[float, float, float]] = []
    for v in p:
        ch = family(float(v))
        if not isinstance(ch, QuantumChannel):
            raise ValueError("plot_pauli_twirl expects a single-qubit channel family.")
        rows.append(pauli_twirl(ch)[1:])
    probs = np.array(rows, dtype=np.float64)

    with plt.rc_context(_PLOT_RC):
        ax = _axes(ax)
        for j, (lbl, color) in enumerate(
            (("$p_X$", "#D55E00"), ("$p_Y$", "#009E73"), ("$p_Z$", "#0072B2"))
        ):
            ax.plot(
                p, probs[:, j], marker="o", markersize=3.8, linewidth=1.8, color=color, label=lbl
            )
        ax.set_title(f"Pauli twirl of {_family_label(channel)}")
        ax.set_xlabel("Channel parameter $p$")
        ax.set_ylabel("Probability")
        _style_line_axes(ax)
        ax.legend(frameon=True, facecolor="#ffffff", edgecolor="#d5d9e0", fontsize=8.5)
    return ax


# Color-coded I/X/Y/Z table of the stabilizer generators.
def plot_stabilizer_tableau(code: StabilizerCode, *, ax: Axes | None = None) -> Axes:
    """Show the stabilizer generators as a grid of I, X, Y, Z (rows: generators, cols: qubits)."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    with plt.rc_context(_PLOT_RC):
        ax = _axes(ax)
        n = code.n
        idx = np.array([[0, 3], [1, 2]])[code.h_x, code.h_z]  # I=0, X=1, Y=2, Z=3
        cmap = ListedColormap(["#ffffff", "#d55e00", "#009e73", "#0072b2"])
        ax.imshow(idx, cmap=cmap, vmin=0, vmax=3, aspect="equal")
        letters = "IXYZ"
        if idx.size <= 400:
            for (i, j), v in np.ndenumerate(idx):
                if v:
                    ax.text(j, i, letters[v], ha="center", va="center", color="white", fontsize=8.5)
        ax.set_xticks(range(n))
        ax.set_yticks(range(idx.shape[0]))
        ax.set_xlabel("Qubit")
        ax.set_ylabel("Generator")
        tag = f"[[{code.n},{code.k},{code.d}]]"
        ax.set_title(code.name if f"[[{code.n},{code.k}" in code.name else f"{code.name}  {tag}")
    return ax


__all__ = ["plot_logical_error_rates", "plot_pauli_twirl", "plot_stabilizer_tableau"]
