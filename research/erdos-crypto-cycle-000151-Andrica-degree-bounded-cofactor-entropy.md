# 000151 — Andrica rough-core determinant entropy saves a strict constant in the log threshold

Cycle 218/223. Independent arithmetic, improving 150's rank exclusion on bounded-degree prime-factor incidence cores. Let B be a square invertible zero-one triprime incidence basis of v vertices, each column weight3 and each row degree≤D (fixed D≥3). Put
c_D=(D−1−log D)/(9(D−1)^2), β_D=√3 exp(−3c_D)<√3.
Then every cofactor satisfies |cof B|≤exp(5D c_D/2) β_D^(v−1). Consequently no such full-rank actual near-square core can exist on
v≤(1/(6 log β_D)−η)log P
vertices for fixed η>0 and sufficiently large P. At D3, β≈1.6067 and threshold≈.3515 log P, vs .3034 log P without degree information.

Proof. Delete one row and column, leaving C of order m=v−1. Its column sums≤3 and row sums≤D, so G=C^TC has nonnegative eigenvalues λ≤3D (matrix norm bound ||C||₂²≤||C||₁||C||∞). Trace≤3m. At most D remaining columns lose a one through row deletion, thus the sum of remaining row degrees r_i is at least3m−D. All offdiagonal entries of G are integer; hence
Σ_(i≠j)G_ij² ≥ Σ_(i≠j)G_ij =Σ_i r_i(r_i−1) ≥5Σr_i−9m≥6m−5D,
using (r−3)²≥0. Thus Σ(λ−3)²=||G−3I||_F²≥6m−5D.

If C singular the desired bound is immediate. Otherwise the scalar inequality
log(λ/3)≤(λ−3)/3−c_D(λ−3)² for 0<λ≤3D
follows because (x−1−log x)/(x−1)²=∫_0^1 t/[1+t(x−1)]dt decreases with x and its minimum x=D gives the stated constant after λ=3x. Sum over eigenvalues, use trace≤3m, and divide by two since det G=(det C)²:
log|det C|≤ m log3/2 −3c_D m +5D c_D/2.
This is the cofactor bound.

Use it in 150: after centering at log P/3, the actual prime label vector satisfies ||x||∞≤v exp(5D c_D/2)β_D^(v−1) log(1+H/P). At the new logarithmic threshold this is o(P^(−1/3)), forcing all distinct integer labels into an interval of length o(1). Contradiction.

This gain uses forced Gram offdiagonal incidences even when a hypothetical basis has no explicit Pasch or rank-one trade. The sparse triprime hypergraph is linear, so the offdiagonal count is exactly a named common-factor register; linearity is not even necessary for the inequality. An actual bad interval still need not contain a bounded-degree full-rank core, so this is a partial structural restriction, not a proof of Andrica.

Roots:
* [Session139 regular spectral incidence](../05-knowledge/results/session139_incidence_moduli_and_stability_20261102/regular_spectral/REGULAR_CRITICAL_LINE.md): actual regular spectral constraints distinguish a nominal rank from the physical core.
* [Littlewood switch-triangle variance rigidity](./littlewood-crypto047-switch-triangle-variance-rigidity.md): integral Gram offdiagonals force a nonzero variance tariff.
* [Hadamard marked apex slice and pair parity](../05-knowledge/results/hadamard_marked_apex_slice_variance_and_pair_parity_20261212.md): preserve actual named overlap contributions before taking a variance.
* Neményi's normal-crown rank obstruction and Hadamard's new wedge moment signs offer the peer mechanisms: an integral Gram/field constraint can survive aggregate equality. Here the overlap mass strictly lowers the cofactor growth base.

Further improvement would require better information on eigenvalue distributions of real near-square incidence cores or an independent theorem forcing such a core.
