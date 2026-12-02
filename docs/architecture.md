# Architecture

## Modules

| Module | Responsibility |
| --- | --- |
| `paulicert._gf2` (internal) | GF(2)/GF(4) linear algebra, Gottesman standard form, logical operators, distance |
| `paulicert.codes` | `StabilizerCode`, presets, HGP / bivariate bicycle constructions, Clifford deformation |
| `paulicert.noise` | Single-qubit channels as Qiskit `Kraus` (built from `qiskit_aer.noise`), `pauli_twirl` |
| `paulicert.decode` | Syndrome look-up-table decoders: minimum weight, MPE, coset ML |
| `paulicert.circuits` | Encoder and syndrome-extraction circuits, logical memory experiment |
| `paulicert.certify` | `pauli_exact` (witness-based certificate that the Pauli twirl approximation is exact) and `minimal_twirl_set` |
| `paulicert.analysis` | Logical error rate engines, exact logical channels, the PTA warning |
| `paulicert.plotting` | Three plotting helpers |

## Conventions

- **Symplectic vectors.** A Pauli on $n$ qubits is $(x \mid z) \in \mathbb{F}_2^{2n}$, with column
  $j$ acting on qubit $j$. The stabilizer generators are the rows of `(code.h_x | code.h_z)`. The
  syndrome of an error $(e_x \mid e_z)$ is $s = H_X e_z + H_Z e_x \pmod 2$.
- **Qiskit labels.** `to_pauli_list()` and `from_pauli_list()` default to Qiskit's convention
  (`qiskit_order=True`): the rightmost label character acts on qubit 0. Pass `qiskit_order=False`
  to `from_pauli_list()` when supplying left-to-right textbook strings.
- **Channel families.** Sweeps take `channel`: a name in `CHANNEL_FAMILIES`, a callable
  `param -> QuantumChannel` (broadcast i.i.d. to every data qubit), or a per-qubit callable
  `param -> Sequence[QuantumChannel]` (independent single-qubit product channel $\bigotimes_q \mathcal{E}_q$,
  such as selective Pauli twirling). For `coherent_x/y/z`, $p$ is the twirled error probability
  $\sin^2(\theta/2)$.

## Engines

All engines use the code-capacity model: noise acts once on the data qubits, syndrome extraction
is ideal, and there is one round of LUT recovery. The reported block logical error rate is
$1 - F_e$ of the decoded logical channel.

| `method` | What is simulated | Limits |
| --- | --- | --- |
| `pauli_enumeration` | Exact sum over all $4^n$ Pauli errors of the **twirled** channel | $n \le 10$ |
| `pauli_sampling` | Monte Carlo over the twirled channel | $r \le 16$ |
| `exact_channel` | Exact decoded logical superoperator of the **full** channel via `logical_channel` | $n \le 10$ |
| `aer_circuit` | Encoder, **full** channel, terminal stabilizer readout, and classical Pauli-frame recovery via Qiskit V2 `SamplerV2` (`sampler` injectable; custom `sampler` sweeps submit one batched `run()` call); Bell pairs with reference qubits measure $F_e$ | $n + k \le 24$ |

## Pauli-twirl exactness warning

Let $A_q = \{I\} \cup \{\sigma_a\sigma_b : \chi^{(q)}_{ab} \neq 0,\ a \neq b\}$ (products up to phase).
If no non-identity stabilizer has every single-qubit factor in $A_q$, then every diagonal entry of
the decoded logical process matrix — including the entanglement fidelity $F_e(\Lambda)$ and average
gate infidelity $r(\Lambda)$ — equals that of its Pauli twirl (`full_channel=False`, default).
Passing `full_channel=True` instead checks the full normalizer $\mathcal{N}(\mathcal{S}) \cap L$,
certifying exact superoperator equality $\Lambda = \Lambda_{\mathrm{PTA}}$ (zero residual logical
coherence and zero diamond distance). `pauli_exact` computes the witness space
$W = \mathcal{S} \cap L$ (or $\mathcal{N}(\mathcal{S}) \cap L$) by $\mathbb{F}_2$ linear algebra,
where $L$ is spanned by the closures $\langle A_q \rangle$ (bit-packed $\mathbb{F}_2$ elimination: ~25 ms for
$[[144, 12, 12]]$, ~0.11 s for $[[288, 12, 18]]$, and ~1.9 s for $[[756, 16, \le 34]]$).
When every $A_q$ is a group, the witnesses are exactly $W \setminus \{0\}$ (enumerated for exact
minimum weight when $\dim W \le 14$, otherwise returned in closed form with $|\mathcal{W}| = 2^{\dim W}-1$);
for non-group channels, $W$ is enumerated and filtered ($\dim W \le 20$). The Pauli engines raise
`PauliTwirlApproximationWarning` whenever a stabilizer witness exists. Both conditions are sufficient, not
necessary (see [theory.md](theory.md) for the formal theorem, proof, and the exact $[[4, 2, 2]]$
cancellation example).

## Minimal twirl set

Twirling qubit $q$ sets $A_q = \{I\}$. When `pauli_exact(..., full_channel=full_channel).exact` is already `True` (including non-group
channels whose filtered witness count is zero), `minimal_twirl_set` immediately returns an empty,
provably minimal set. When each $\langle A_q \rangle$ has at most one non-identity Pauli, every
qubit adds at most one to the rank, so a single bit-packed RREF pass finds a provably minimal
pivot set of size $\dim W$. For multi-axis or non-group channels with $\dim W \le 20$, $W$ is
filtered against $\prod_q A_q$ and an exact minimum hitting-set branch-and-bound solver finds the
smallest twirl subset; for larger multi-axis spaces ($\dim W > 20$), RREF column pivots provide a
fast sufficient upper bound.

> [!NOTE]
> **When the answer is trivial:** For an undeformed CSS code under single-axis coherence (e.g.,
> amplitude damping or coherent $Z$), $W$ is the row space of $\mathbf{H}_Z$ and the minimal twirl
> set is an information set of $\mathbf{H}_Z$ of size $\operatorname{rank} \mathbf{H}_Z$. The
> $\mathbb{F}_2$ solver adds substantial value on non-CSS codes, Clifford-deformed qLDPC codes
> (e.g., XZZX deformations), mixed-axis coherence, and inhomogeneous per-qubit noise.

## Exact logical channel

`logical_channel(code, channel)` ($n \le 10$) builds the decoded logical channel as a Qiskit
`SuperOp` for both the true and the twirled noise. It pushes the $4^k$ logical matrix units
through the encoder, the per-qubit channels (one qubit at a time, $O(n \cdot 4^n)$ per unit) and
the decoding map $\rho \mapsto \sum_s D_s \rho D_s^\dagger$ with $D_s = V^\dagger R_s$. The
last identity uses $V^\dagger R_s \Pi_s = V^\dagger \Pi_0 R_s = V^\dagger R_s$, valid
because $R_s$ has syndrome $s$. Entanglement infidelities $1 - F_e(\Lambda)$ are computed directly
on the orthogonal complement of $|\Phi^+\rangle$ via a Householder reflection of the Choi matrix
$J(\Lambda)/2^k$ to avoid catastrophic cancellation at small error rates, and
`LogicalChannel.choi_distance` reports $\frac{1}{2}\|J(\Lambda)/2^k - J(\Lambda_{\mathrm{PTA}})/2^k\|_1 \in [0, 1]$
to quantify full-channel coherence discrepancies (vanishing iff $\Lambda = \Lambda_{\mathrm{PTA}}$).
