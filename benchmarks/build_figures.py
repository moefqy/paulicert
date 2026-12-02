"""Regenerate reproducible Steane figures in benchmarks/figures/.

Run (~5 seconds):

    python benchmarks/build_figures.py

Writes:
- benchmarks/figures/steane_break_even.png
- benchmarks/figures/selective_twirl_steane.png
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paulicert as pc

HERE = Path(__file__).resolve().parent
IMG_DIR = HERE / "figures"


# Configure publication-style Matplotlib serif typography and spine widths.
def _configure_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
            "mathtext.fontset": "stix",
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.85,
        }
    )


# Render the Steane break-even figure comparing true coherent, Pauli-twirled, and 3-twirl curves.
def build_steane_break_even() -> Path:
    """Plot Steane break-even shift: true coherent vs. Pauli model vs. 3-qubit twirl."""
    steane = pc.get_preset_code("7-1-3-steane")
    ts = pc.minimal_twirl_set(steane, pc.CHANNEL_FAMILIES["coherent_x"](0.01))

    ps = np.geomspace(0.005, 0.08, 49)
    pta_rates = np.empty_like(ps)
    true_rates = np.empty_like(ps)
    twirl3_rates = np.empty_like(ps)

    for i, p in enumerate(ps):
        ch = pc.CHANNEL_FAMILIES["coherent_x"](float(p))
        lc = pc.logical_channel(steane, ch)
        tw = pc.pauli_channel(*pc.pauli_twirl(ch)[1:])
        lc_t3 = pc.logical_channel(steane, [tw if q in ts.qubits else ch for q in range(steane.n)])
        pta_rates[i] = lc.twirled_infidelity
        true_rates[i] = lc.infidelity
        twirl3_rates[i] = lc_t3.infidelity

    p_true = pc.pseudo_threshold(ps, true_rates)
    p_pta = pc.pseudo_threshold(ps, pta_rates)
    assert p_true is not None and p_pta is not None

    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    ax.axvspan(
        p_true,
        p_pta,
        color="#D55E00",
        alpha=0.10,
        zorder=0,
        label=r"Sign-inversion regime ($1 - F_e(\Lambda_{\mathrm{PTA}}) < p < 1 - F_e(\Lambda)$)",
    )
    ax.loglog(
        ps,
        true_rates,
        "-s",
        color="#D55E00",
        lw=2.0,
        ms=4.6,
        markevery=(0, 4),
        zorder=3,
        label=rf"True coherent channel $\Lambda$ ($p^* \approx {p_true * 100:.1f}\%$)",
    )
    ax.loglog(
        ps,
        pta_rates,
        "-o",
        color="#0072B2",
        lw=2.0,
        ms=4.8,
        markevery=(0, 4),
        zorder=3,
        label=(
            rf"Pauli-twirled model $\Lambda_{{\mathrm{{PTA}}}}$ ($p^* \approx {p_pta * 100:.1f}\%$)"
        ),
    )
    ax.loglog(
        ps,
        twirl3_rates,
        "--^",
        color="#009E73",
        lw=1.9,
        ms=4.8,
        markevery=(2, 4),
        zorder=4,
        label=r"Steane + twirl 3 qubits $\{0, 1, 2\}$ (exact match)",
    )
    ax.loglog(
        ps,
        ps,
        "--",
        color="#181a1f",
        lw=1.2,
        zorder=2,
        label=r"Unencoded physical qubit ($1 - F_e = p$)",
    )

    ax.grid(True, which="major", color="#dfdfdf", lw=0.65)
    ax.grid(True, which="minor", color="#f1f1f1", lw=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel(r"Physical error probability $p = \sin^2(\theta / 2)$", fontsize=11.5)
    ax.set_ylabel(r"Block logical error rate $1 - F_e$", fontsize=11.5)
    ax.set_title(
        r"$[[7, 1, 3]]$ Steane Code Under Coherent $\mathbf{X}$ Over-Rotation", fontsize=13
    )
    ax.tick_params(labelsize=10)
    ax.legend(
        loc="upper left",
        frameon=True,
        facecolor="#ffffff",
        edgecolor="#d5d9e0",
        fontsize=9.3,
        handlelength=2.4,
    )

    out = IMG_DIR / "steane_break_even.png"
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


# Render the bar chart comparing Steane infidelity gap across twirled qubit subsets.
def build_selective_twirl_steane() -> Path:
    """Bar chart comparing gap at p = 0.01 across untwirled, partial, and minimal twirl sets."""
    steane = pc.get_preset_code("7-1-3-steane")
    ch = pc.CHANNEL_FAMILIES["coherent_x"](0.01)
    tw = pc.pauli_channel(*pc.pauli_twirl(ch)[1:])

    configs = [
        ("Untwirled\n" + r"$T = \varnothing$", (), "#D55E00"),
        ("Rank-deficient 3-set\n" + r"$T = \{0, 1, 3\}$", (0, 1, 3), "#E69F00"),
        ("Sub-rank 2-set\n" + r"$T = \{0, 1\}$", (0, 1), "#E69F00"),
        ("Information set\n" + r"$T = \{0, 1, 2\}$", (0, 1, 2), "#009E73"),
    ]
    labels, gaps, colors = [], [], []
    for label, subset, color in configs:
        mixed = [tw if q in subset else ch for q in range(steane.n)]
        lc = pc.logical_channel(steane, mixed)
        labels.append(label)
        gaps.append(lc.gap)
        colors.append(color)

    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8.4, 4.7))
    bars = ax.bar(x, gaps, width=0.52, color=colors, zorder=3)
    ax.axhline(
        1.0,
        color="#181a1f",
        lw=1.2,
        ls="--",
        zorder=4,
        label=r"Exact Pauli-twirl agreement ($\mathrm{gap} = 1$)",
    )
    for bar, val in zip(bars, gaps, strict=True):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            val + 0.08,
            f"{val:.3f}",
            ha="center",
            va="bottom",
            fontsize=11,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10.5)
    ax.set_ylim(0, max(gaps) * 1.15)
    ax.set_ylabel(r"Infidelity ratio $\mathrm{gap}$ at $p = 0.01$", fontsize=11.5)
    ax.set_title(
        r"Selective Pauli Twirling on the $[[7, 1, 3]]$ Steane Code "
        r"Under Coherent $\mathbf{X}$ Noise",
        fontsize=12.5,
        pad=10,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="x", length=0, pad=8)
    ax.tick_params(axis="y", labelsize=10)
    ax.legend(
        loc="upper right",
        frameon=True,
        facecolor="#ffffff",
        edgecolor="#d5d9e0",
        fontsize=10,
    )

    out = IMG_DIR / "selective_twirl_steane.png"
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


# Generate and save both Steane benchmark figures into benchmarks/figures/.
def main() -> None:
    _configure_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    p1 = build_steane_break_even()
    p2 = build_selective_twirl_steane()
    print(f"Wrote {p1}")
    print(f"Wrote {p2}")


if __name__ == "__main__":
    main()
