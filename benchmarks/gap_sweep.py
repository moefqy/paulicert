"""Exact superoperator sweep: how large is the Pauli-twirl gap, and what controls it?

Run (~10 minutes across 8 CPU cores; use --quick for a 5-second smoke run):

    python benchmarks/gap_sweep.py
    python benchmarks/gap_sweep.py --quick
    python benchmarks/gap_sweep.py --num-p 49 --workers 8

Writes:
- benchmarks/data/gap_sweep.csv (4 codes x 5 channels x 49 error rates = 980 exact evaluations)
- benchmarks/figures/gap_<code_id>.png (one figure per code)
- benchmarks/figures/gap_scaling_4codes.png
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np
from qiskit.quantum_info import Kraus

import paulicert as pc

HERE = Path(__file__).resolve().parent
CODES = ["5-1-3-perfect", "7-1-3-steane", "8-3-3-gottesman", "9-1-3-shor"]
CODE_TITLES = {
    "5-1-3-perfect": r"$[[5, 1, 3]]$ Perfect",
    "7-1-3-steane": r"$[[7, 1, 3]]$ Steane",
    "8-3-3-gottesman": r"$[[8, 3, 3]]$ Gottesman",
    "9-1-3-shor": r"$[[9, 1, 3]]$ Shor",
}


# Single-qubit coherent rotation about (X + Z)/sqrt(2) at twirled error probability p.
def coherent_xz(p: float) -> Kraus:
    """Coherent rotation about (X + Z)/sqrt(2), twirled error probability p."""
    th = math.asin(math.sqrt(p))
    axis = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
    return Kraus([math.cos(th) * np.eye(2) - 1j * math.sin(th) * axis])


CHANNELS = {
    "coherent_x": pc.CHANNEL_FAMILIES["coherent_x"],
    "coherent_z": pc.CHANNEL_FAMILIES["coherent_z"],
    "coherent_xz": coherent_xz,
    "amplitude_damping": pc.amplitude_damping,
    "phase_damping": pc.phase_damping,
}

FIELDS = [
    "code", "n", "k", "d", "channel", "p",
    "p_X", "p_Y", "p_Z",
    "certified_exact", "num_witnesses", "min_witness_weight",
    "full_channel_exact", "full_witness_dim",
    "pauli_infidelity", "true_infidelity", "gap", "choi_distance",
]  # fmt: skip


# Load and memoize a preset stabilizer code inside each worker process.
@cache
def _cached_code(preset: str) -> pc.StabilizerCode:
    return pc.get_preset_code(preset)


# Compute and memoize diagonal and full-channel PTA certificates for a (code, channel) pair.
@cache
def _cached_certs(preset: str, channel_name: str) -> tuple[bool, int | None, int | None, bool, int]:
    code = _cached_code(preset)
    ch0 = CHANNELS[channel_name](0.01)
    cert = pc.pauli_exact(code, ch0)
    cert_full = pc.pauli_exact(code, ch0, full_channel=True)
    return (
        cert.exact,
        cert.num_witnesses,
        cert.min_witness_weight,
        cert_full.exact,
        cert_full.witness_space_dim,
    )


# Evaluate the exact true and Pauli-twirled logical channels at one (code, channel, p) point.
def _eval_point(task: tuple[str, str, float]) -> dict[str, object]:
    preset, channel_name, p = task
    code = _cached_code(preset)
    exact, num_w, min_wt, full_exact, full_dim = _cached_certs(preset, channel_name)
    ch = CHANNELS[channel_name](p)
    lc = pc.logical_channel(code, ch)
    _, px, py, pz = pc.pauli_twirl(ch)
    return {
        "code": preset,
        "n": code.n,
        "k": code.k,
        "d": code.d,
        "channel": channel_name,
        "p": f"{p:.6g}",
        "p_X": f"{px:.6g}",
        "p_Y": f"{py:.6g}",
        "p_Z": f"{pz:.6g}",
        "certified_exact": exact,
        "num_witnesses": num_w,
        "min_witness_weight": min_wt,
        "full_channel_exact": full_exact,
        "full_witness_dim": full_dim,
        "pauli_infidelity": f"{lc.twirled_infidelity:.10g}",
        "true_infidelity": f"{lc.infidelity:.10g}",
        "gap": f"{lc.gap:.10g}",
        "choi_distance": f"{lc.choi_distance:.10g}",
    }


# Save per-code semilog gap plots and the combined 2x2 summary figure.
def _plot_figures(
    rows: list[dict[str, object]],
    codes: list[str],
    *,
    num_p: int,
    quick: bool,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
            "mathtext.fontset": "stix",
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.8,
        }
    )

    # Colorblind-safe Okabe-Ito palette with distinct linestyles & offset markers
    # so overlapping identical curves (e.g. coherent_x / coherent_z on Steane) stay readable.
    step = max(1, (num_p - 1) // 12)
    styles = {
        "coherent_x": {
            "color": "#0072B2",
            "ls": "-",
            "marker": "o",
            "ms": 4.2,
            "markevery": (0, step),
            "zorder": 3,
        },
        "coherent_z": {
            "color": "#D55E00",
            "ls": "--",
            "marker": "s",
            "ms": 4.0,
            "markevery": (step // 2, step),
            "zorder": 4,
        },
        "coherent_xz": {
            "color": "#009E73",
            "ls": "-",
            "marker": "^",
            "ms": 4.5,
            "markevery": (0, step),
            "zorder": 3,
        },
        "amplitude_damping": {
            "color": "#CC79A7",
            "ls": "-",
            "marker": "D",
            "ms": 3.8,
            "markevery": (0, step),
            "zorder": 2,
        },
        "phase_damping": {
            "color": "#555555",
            "ls": ":",
            "marker": "v",
            "ms": 3.8,
            "markevery": (step // 2, step),
            "zorder": 2,
        },
    }

    suffix = "_quick" if quick else ""
    for preset in codes:
        fig, ax = plt.subplots(figsize=(5.8, 4.2), constrained_layout=True)
        for name in CHANNELS:
            sel = [r for r in rows if r["code"] == preset and r["channel"] == name]
            ax.semilogx(
                [float(r["p"]) for r in sel],
                [float(r["gap"]) for r in sel],
                lw=1.7,
                label=name,
                **styles[name],
            )
        ax.axhline(1.0, color="#111111", lw=0.85, ls="--", zorder=1)
        ax.grid(True, which="major", color="#e0e0e0", lw=0.6)
        ax.grid(True, which="minor", color="#f0f0f0", lw=0.4)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlabel(r"Physical error parameter $p$", fontsize=10.5)
        ax.set_ylabel(r"Infidelity ratio $\mathrm{gap}(p)$", fontsize=10.5)
        ax.set_title(CODE_TITLES.get(preset, preset), fontsize=11.5)
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.17),
            ncol=3,
            frameon=False,
            fontsize=8.5,
        )
        fig.savefig(HERE / "figures" / f"gap_{preset}{suffix}.png", dpi=180, bbox_inches="tight")
        plt.close(fig)

    # Combined 2x2 summary figure across all four codes
    if not quick and len(codes) == 4:
        fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), sharex=False)
        fig.subplots_adjust(
            left=0.075, right=0.985, top=0.875, bottom=0.085, wspace=0.22, hspace=0.31
        )
        handles = []
        labels = []
        for idx, (ax, preset) in enumerate(zip(axes.flat, codes, strict=True)):
            for name in CHANNELS:
                sel = [r for r in rows if r["code"] == preset and r["channel"] == name]
                (line,) = ax.semilogx(
                    [float(r["p"]) for r in sel],
                    [float(r["gap"]) for r in sel],
                    lw=1.8,
                    label=name,
                    **styles[name],
                )
                if idx == 0:
                    handles.append(line)
                    labels.append(name)
            ax.axhline(1.0, color="#111111", lw=0.9, ls="--", zorder=1)
            ax.grid(True, which="major", color="#dfdfdf", lw=0.65)
            ax.grid(True, which="minor", color="#f1f1f1", lw=0.45)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.set_title(CODE_TITLES.get(preset, preset), fontsize=12.5, pad=8)
            ax.set_xlabel(r"Physical error parameter $p$", fontsize=11)
            ax.set_ylabel(r"Infidelity ratio $\mathrm{gap}(p)$", fontsize=11)
            ax.tick_params(labelsize=9.5)

        fig.legend(
            handles,
            labels,
            loc="upper center",
            bbox_to_anchor=(0.53, 0.985),
            ncol=5,
            frameon=True,
            facecolor="#ffffff",
            edgecolor="#d5d9e0",
            fontsize=10,
            handlelength=2.4,
            columnspacing=1.4,
        )

        combined_out = HERE / "figures" / "gap_scaling_4codes.png"
        fig.savefig(combined_out, dpi=220)
        plt.close(fig)


# Parse CLI flags, run the parallel exact superoperator sweep, and write CSV + figures.
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="2 codes, 4 values of p")
    parser.add_argument(
        "--num-p",
        type=int,
        default=49,
        help="Number of log-spaced error rates p in [1e-4, 1e-1] (default: 49 = 16/decade)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="Parallel worker processes (default: min(8, cpu_count))",
    )
    args = parser.parse_args()

    codes = CODES[:2] if args.quick else CODES
    num_p = 4 if args.quick else args.num_p
    ps = np.logspace(-4, -1, num_p)

    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "figures").mkdir(exist_ok=True)
    out = HERE / "data" / ("gap_sweep_quick.csv" if args.quick else "gap_sweep.csv")

    tasks = [(preset, name, float(p)) for preset in codes for name in CHANNELS for p in ps]
    t0 = time.time()
    workers = 1 if args.quick else max(1, args.workers)

    # Prevent nested BLAS oversubscription inside worker processes
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")

    print(
        f"Running {len(tasks)} exact superoperator evaluations "
        f"({len(codes)} codes x {len(CHANNELS)} channels x {num_p} p-points) "
        f"with {workers} worker(s)...",
        flush=True,
    )
    if workers == 1:
        rows = [_eval_point(task) for task in tasks]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_eval_point, tasks, chunksize=4))

    elapsed = time.time() - t0
    print(f"Completed {len(rows)} exact evaluations in {elapsed:.1f} s", flush=True)

    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")

    _plot_figures(rows, codes, num_p=num_p, quick=args.quick)
    print(f"figures in {HERE / 'figures'}")


if __name__ == "__main__":
    main()
