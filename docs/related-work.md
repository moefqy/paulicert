# Related Work

## Software Ecosystem

| Project | Purpose | Relationship to `paulicert` |
| --- | --- | --- |
| [Qiskit](https://github.com/Qiskit/qiskit) / [Qiskit Aer](https://github.com/Qiskit/qiskit-aer) | Circuits, `quantum_info`, V2 primitives | `paulicert` is built exclusively on Qiskit 2.x and Qiskit Aer. Physical channels interoperate with `qiskit_aer.noise`, and circuit-level memory simulations run via Qiskit V2 `SamplerV2` primitives. |
| [Stim](https://github.com/quantumlib/Stim) | High-speed stabilizer and Pauli-frame simulation | The standard tool for large-scale Pauli-noise simulation. `paulicert` answers the complementary pre-flight question of *when* a Pauli-channel model is an exact substitute for physical single-qubit noise, and stays inside the Qiskit stack. |
| [qiskit-qec](https://github.com/qiskit-community/qiskit-qec) | Qiskit's community QEC framework | Archived in 2025. |
| [MQT QECC](https://github.com/munich-quantum-toolkit/qecc), [Deltakit](https://github.com/Deltakit/deltakit) | Code construction, decoding, QEC workflows | Broader QEC compilation and decoding toolkits; neither provides $\mathbb{F}_2$ Pauli-twirl exactness certificates or minimal partial-twirling sets. |
| [chflow](https://github.com/paviudes/chflow) | Logical channels under non-Pauli noise | Investigates logical superoperators under coherent noise; not integrated with Qiskit 2.x or $\mathbb{F}_2$ witness-subspace certification. |

---

## Literature Comparison

The discrepancy between coherent or non-Pauli physical channels and their Pauli-twirled approximations (PTA) in stabilizer quantum error correction has been established in a series of foundational papers:

- **Geller & Zhou (PRA 2013, `arXiv:1305.2021`)** derived the closed-form Pauli-twirled error probabilities for $T_1/T_2$ relaxation and examined the accuracy of the PTA on single- and two-qubit gates.
- **Wallman & Emerson (PRA 2016, `arXiv:1512.01098`)** and **Hashim et al. (PRX 2021, `arXiv:2010.00215`)** established and experimentally demonstrated randomized compiling, tailoring coherent gate errors into effective Pauli channels via physical Pauli twirling.
- **Tuckett, Bartlett & Flammia (PRL 2018, `arXiv:1708.08474`)**, **Bonilla Ataides et al. (Nat. Commun. 2021, `arXiv:2009.07851`)**, and **Dua et al. (Nat. Commun. 2024, `arXiv:2201.07802`)** showed how local Clifford deformations (such as XZZX and tailored surface/qLDPC codes) align stabilizer parities with biased or coherent noise axes.
- **Gutiérrez, Smith, Lulushi, Janardan & Brown (PRA 2016, `arXiv:1605.03604`)** compared coherent rotations and amplitude damping against their Pauli twirls on the $[[7, 1, 3]]$ Steane code, showing that coherent rotations substantially lower the pseudothreshold while amplitude damping is well approximated by its Pauli twirl on Steane.
- **Greenbaum & Dutton (QST 2017, `arXiv:1612.03908`)** decomposed the decoded logical channel of a 1D repetition code under coherent rotations into a stochastic incoherent failure rate plus a residual coherent logical rotation within the corrected code space.
- **Beale, Wallman, Gutiérrez, Brown & Laflamme (PRL 2018, `arXiv:1805.08802`)** and **Iverson & Preskill (NJP 2020, `arXiv:1912.04319`)** expanded the decoded logical process matrix $\tilde{\boldsymbol{\chi}}$ in the physical Pauli basis and established the syndrome-projection selection rule: off-diagonal physical process-matrix terms $\chi_{\mathbf{P},\mathbf{P}'}$ ($\mathbf{P} \ne \mathbf{P}'$) survive syndrome measurement only when $\mathbf{P}$ and $\mathbf{P}'$ share a syndrome ($\mathbf{P}\mathbf{P}' \in \mathcal{N}(\mathcal{S})$), with stabilizer differences $\mathbf{P}\mathbf{P}' \in \mathcal{S} \setminus \{\mathbf{I}^{\otimes n}\}$ shifting the diagonal logical error probabilities and entanglement fidelity $F_e(\Lambda)$ and logical differences $\mathbf{P}\mathbf{P}' \in \mathcal{N}(\mathcal{S}) \setminus \mathcal{S}$ producing residual logical coherence suppressed as $O(\theta^d)$.
- **Debroy, Li, Newman & Brown (PRL 2018, `arXiv:1810.01040`)** and **Ouyang (npj QI 2021, `arXiv:2010.00538`)** demonstrated how stabilizer sign choices ("stabilizer slicing") or concatenation with dual-rail constant-excitation codes cancel or avoid coherent phase errors.
- **Iyer & Poulin (IEEE TIT 2015, `arXiv:1310.3235`)** formalized the distinction and computational hardness between most-probable-error decoding (QMLD) and degenerate coset maximum-likelihood decoding (DQMLD). On Shor's $[[9, 1, 3]]$ code both rules coincide under symmetric depolarizing or pure-$\mathbf{X}$/pure-$\mathbf{Z}$ noise, while differing under biased multi-axis i.i.d. Pauli noise (e.g. $p_X = p_Y = 0.2$, $p_Z = 0.02$) and on general degenerate codes.

### How `paulicert` Relates to This Literature

`paulicert` makes no claim to discovering the physics of coherent-error interference in stabilizer codes; the selection rule $\mathbf{P}\mathbf{P}' \in \mathcal{S} \setminus \{\mathbf{I}^{\otimes n}\}$ underlying Theorem 1 in [Theory](theory.md) is a direct specialization of the $\boldsymbol{\chi}$-matrix syndrome-projection analysis of Beale et al. (2018) and Iverson & Preskill (2020) to the logical entanglement fidelity $F_e(\Lambda)$ of a product channel $\bigotimes_{q=0}^{n-1}\mathcal{E}_q$.

The contribution of `paulicert` is algorithmic and software-engineering:

1. **Polynomial-Time Bit-Packed $\mathbb{F}_2$ Witness-Subspace Solver (`pauli_exact`):** Formulates the active off-diagonal Pauli-product support $L = \prod_{q=0}^{n-1}\langle A_q \rangle$ as a binary symplectic subspace so that both $W = \mathcal{S} \cap L$ (diagonal fidelity exactness, `full_channel=False`) and $W = \mathcal{N}(\mathcal{S}) \cap L$ (full superoperator identity $\Lambda = \Lambda_{\mathrm{PTA}}$, `full_channel=True`) are decided in polynomial time via bit-packed $\mathbb{F}_2$ Gaussian elimination, scaling to the $[[144, 12, 12]]$ gross code in $\sim 25\text{ ms}$ and the $[[288, 12, 18]]$ bivariate bicycle code in $\sim 0.1\text{ s}$.
2. **Information-Set & Hitting-Set Minimal Partial Twirling (`minimal_twirl_set`):** Formulates selective Pauli twirling as extracting qubit column pivots of a basis $\mathbf{B}_W$ in a single bit-packed $\mathbb{F}_2$ RREF pass when $\dim_{\mathbb{F}_2}\langle A_q \rangle \le 1$, combined with an exact minimum hitting-set branch-and-bound solver over filtered witness supports when $\dim W \le 20$.
3. **Vectorized Exact Logical Superoperator (`logical_channel`):** Evaluates both $\Lambda$ and $\Lambda_{\mathrm{PTA}}$ as Qiskit `SuperOp` objects for arbitrary $[[n, k, d]]$ codes with $n \le 10$ via single-qubit tensor contractions and syndrome-recovery isometries $\mathbf{D}_{\mathbf{s}} = \mathbf{V}^\dagger \mathbf{R}_{\mathbf{s}}$, together with Householder orthogonal-complement entanglement infidelity and normalized Choi trace distance `choi_distance`.
