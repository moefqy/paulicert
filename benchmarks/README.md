# Pauli-Twirl Infidelity Ratio Sweep (`benchmarks/`)

This directory contains the reproducible script, empirical CSV dataset, and benchmark figures evaluating the exact decoded logical superoperator $\Lambda$ against its Pauli-twirled approximation $\Lambda_{\mathrm{PTA}}$ across four distance-3 ($t = 1$) stabilizer codes (`5-1-3-perfect`, `7-1-3-steane`, `8-3-3-gottesman`, `9-1-3-shor`), five physical single-qubit noise channels (`coherent_x`, `coherent_z`, `coherent_xz`, `amplitude_damping`, `phase_damping`), and $49$ log-spaced error rates $p \in [10^{-4}, 10^{-1}]$ ($4 \times 5 \times 49 = 980$ exact superoperator evaluations).

## Reproducing the Dataset and Figures

```bash
python benchmarks/gap_sweep.py --quick   # Fast 4-point smoke test (~5 s)
python benchmarks/gap_sweep.py           # Full 980-point sweep (~10 min across 8 cores)
python benchmarks/build_figures.py       # Regenerate Steane break-even & selective-twirl plots (~5 s)
```

Running `benchmarks/gap_sweep.py` writes:
- `benchmarks/data/gap_sweep.csv`: 980 rows recording `code`, `n`, `k`, `d`, `channel`, `p`, Pauli-twirl probabilities `(p_X, p_Y, p_Z)`, diagonal certificate fields (`certified_exact`, `num_witnesses`, `min_witness_weight`), full-channel normalizer certificate fields (`full_channel_exact`, `full_witness_dim`), `pauli_infidelity`, `true_infidelity`, `gap = true_infidelity / pauli_infidelity`, and normalized Choi trace distance `choi_distance`.
- `benchmarks/figures/gap_<code>.png`: per-code $\operatorname{gap}(p)$ curves across all five physical noise channels.
- `benchmarks/figures/gap_scaling_4codes.png`: combined 2×2 summary figure.

## Summary of Empirical Findings

1. **Zero Certificate Violations (Both Theorem 1a and Theorem 1b):** Across all 980 rows of `benchmarks/data/gap_sweep.csv`, whenever `certified_exact == True` ($\mathcal{W}_{\mathcal{S}} = \emptyset$, 343 rows), $|\operatorname{gap}(p) - 1| \le 3.98 \times 10^{-8}$; and whenever `full_channel_exact == True` ($\mathcal{W}_{\mathcal{N}} = \emptyset$, 196 rows), `choi_distance` $\le 1.01 \times 10^{-14}$. Conversely, on `5-1-3-perfect` under `coherent_x`, `coherent_z`, and `amplitude_damping` (147 rows), `certified_exact == True` ($\operatorname{gap} \equiv 1$) while `full_channel_exact == False` ($\bar{\mathbf{X}} = \mathbf{X}^{\otimes 5}$ or $\bar{\mathbf{Z}} = \mathbf{Z}^{\otimes 5}$), yielding a non-zero residual `choi_distance` (up to $9.72 \times 10^{-3}$ for coherent rotations and $1.25 \times 10^{-6}$ for amplitude damping at $p = 0.1$).
2. **Leading-Order $O(1)$ Gap Regime ($p \to 0$):** When a witness $\mathbf{g} \in \mathcal{W}$ of weight $\operatorname{wt}(\mathbf{g}) \le 2(t + 1) = 4$ couples dominant weight-2 failing error branches in the same syndrome coset and logical equivalence class, $\lim_{p \to 0}\operatorname{gap}(p)$ converges to a rational constant strictly greater than $1$:
   - `9-1-3-shor` under `coherent_z`: $\lim_{p \to 0}\operatorname{gap}(p) = 9$ ($|\mathcal{W}| = 63$, $\min\operatorname{wt}(\mathcal{W}) = 2$).
   - `7-1-3-steane` under `coherent_x` or `coherent_z`: $\lim_{p \to 0}\operatorname{gap}(p) = 3$ ($|\mathcal{W}| = 7$, $\min\operatorname{wt}(\mathcal{W}) = 4$).
   - `9-1-3-shor` under `amplitude_damping`: $\lim_{p \to 0}\operatorname{gap}(p) = 2$ ($|\mathcal{W}| = 63$, $\min\operatorname{wt}(\mathcal{W}) = 2$).
   - `5-1-3-perfect` under `coherent_xz`: $\lim_{p \to 0}\operatorname{gap}(p) = 7/4 = 1.75$ ($|\mathcal{W}| = 15$, $\min\operatorname{wt}(\mathcal{W}) = 4$).
3. **Vanishing Gap Regime ($\operatorname{gap}(p) \to 1$ as $p \to 0$):** When $\min_{\mathbf{g} \in \mathcal{W}}\operatorname{wt}(\mathbf{g}) > 2(t+1) = 4$ (e.g., `9-1-3-shor` under `coherent_x` with $\min\operatorname{wt}(\mathcal{W}) = 6$, or `8-3-3-gottesman` with $\min\operatorname{wt}(\mathcal{W}) \in \{6, 8\}$), or when weight-4 $\mathbf{Z}$-witnesses fail to couple the dominant $O(p)$ error operators (`7-1-3-steane` under `amplitude_damping`, where $p_X = p_Y = p/4 \gg p_Z = O(p^2)$), no weight-2 failing pair interferes at $O(p^2)$ and $\lim_{p \to 0}\operatorname{gap}(p) = 1$.
