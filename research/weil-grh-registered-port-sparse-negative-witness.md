# How many residue ports are needed to see a negative sector?

This is a finite sparse-observation result for the [registered Dirichlet Weil comparison board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md). It complements the [unweighted squared-error triangle encoding](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md), which does not retain individual Weil sectors. Neither finite representation is meant as a uniform positivity proof.

Write m=|G| for the number of residue ports, V for the fixed finite bank of test functions, and K on C^G⊗V for the Hermitian board whose blocks in the group Fourier basis are M_χ. A size-s test permits any amplitude vector on any s residue labels, and any combination of bank tests at those labels. It sees precisely PSD of each principal port block K[S]. Let D=(1/m)Σ_χ M_χ, the common diagonal port block.

## Exact threshold for one exceptional sector

Fix a character χ₀. Set Mχ=B for all χ≠χ₀ and Mχ₀=A, where A,B are arbitrary Hermitian matrices with B PSD. In physical coordinates,
```
K = I_m ⊗ B + (u u*) ⊗ (A−B),       u_g = χ₀(g)/√m.
```
For every S of s ports, it follows that
```
K[S] ≽ 0    iff    (1−s/m) B+(s/m) A ≽ 0.
```
Indeed u restricted to S has squared length s/m. Along its normalized direction the indicated block acts, and on its orthogonal complement the board still acts by B. This proof needs no relation between eigenspaces of A and B.

For scalar B=b>0 and A=−δ<0, the first possible negative witness uses exactly
```
1 + floor(m b / (b+δ))
```
ports, independent of their positions. A vector proportional to the restricted character achieves that minimum. Thus even checking *every* proper port subset misses this negative sector whenever δ≤b/(m−1). Equality gives a zero on size m−1, not a negative test. For a conjugation-symmetric real example take χ₀ real (one may take a nontrivial quadratic character when available); then u is real. This proof applies over complex coordinates to any character. When χ₀ is genuinely nonreal and conjugate sectors must agree, the analogous exceptional summand has rank two in the port factor and its restriction can depend on the chosen subset; this rank-one formula is not a claim for that case.

## What positive small blocks actually certify

Suppose for some 2≤s≤m all size-s blocks satisfy K[S]≽μ I. Let P_S be the orthogonal coordinate projector. Averaging P_S K P_S over the s-subsets gives the off-diagonal inclusion probability s(s−1)/(m(m−1)), while a port diagonal has probability s/m. Averaging the right-hand side and dividing gives the operator-order certificate
```
K ≽ (m−1)/(s−1) μ I  −  (m−s)/(s−1) I_m ⊗ D.
```
It also holds separately for each M_χ on V, since I_m⊗D is unchanged by the port Fourier transform. In particular μ≥((m−s)/(m−1)) λ_max(D) suffices to certify all sectors. With μ=0 the best universal conclusion is the lower bound −((m−s)/(s−1))λ_max(D), not positivity. Both the operator bound and this scalar constant are sharp: the rank-one family with B=b gives equality along u when μ is the eigenvalue (1−s/m)b+(s/m)A and A≤b. The same bound holds when measurements choose the s-subsets deterministically with constant one-port and two-port inclusion frequencies (a balanced block design suffices), without having to check all subsets if such a family is available. At s=1 there is no off-diagonal information.

These are observation-layer restrictions. A principal port block is not a character sector, a smaller modulus, or an arbitrary induced orientation of the unweighted triangle-count board. The counterexample is an algebraic family of symmetry-preserving boards, not asserted to be realized by the actual von Mangoldt weights or to contain a GRH counterexample.

## Why this observation was the natural archive test

- [The marked APB seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) keeps the middle port name before contraction; projecting onto averaged ports in the Weil board keeps only the trivial sector.
- [Exact/noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) motivates checking the exact observation operator before asking for error bounds. Here one-port/ two-port inclusion counts, not raw board size, control the guarantee.
- [The score compiler's triangle-invisible modes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/grh_triangle_invisible_score_compiler_20261203/README.md) and the [Cayley multiradius pencil](https://github.com/eliottcassidy2000/math/blob/main/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) split compression from phase retention. The sparse threshold is a third case: how much retained phase can ever be used in a local test.
