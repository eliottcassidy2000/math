# Exact quota error: two orthogonal cut layers and a named swap read

2026-12-23 · cycle 66/223 · 000185. Read [pinned minimum-bisection README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000185-minimum-bisection-no-ptas/README.md), including the separated-pair quota and expander error. Extend [Littlewood's exact balanced compensation](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-crypto-cycle-185-exact-bisection-pair-compensation.md) from zero-error balanced quotas to the exact L2 error and its one-swap observable at every slice. No hardness reduction is asserted.

Let n≥4 and arbitrary symmetric real off-diagonal weights w_ij. There is a unique orthogonal decomposition w_ij=a_i+a_j+r_ij with each residual row sum zero. In fact A=Σa_i=(Σ_{i<j}w_ij)/(n−1), a_i=(Σ_{j≠i}w_ij−A)/(n−2). Put V=Σ_i(a_i−A/n)^2 and R=Σ_{i<j}r_ij². For a uniform k-subset S let C(S)=Σ_{i∈S,j∉S}w_ij and D=C(S−i+j)−C(S) where i,j are uniform independent choices from S and its complement.

## Exact two-layer law
The mean is 2k(n−k)/n · A. The variance and mean squared swap are
Var(C)=L+Q,
E D²=2n/[k(n−k)] L + 4(n−1)/[k(n−k)] Q,
where
L=(n−2k)²·k(n−k)/[n(n−1)] · V,
Q=4k(k−1)(n−k)(n−k−1)/[n(n−1)(n−2)(n−3)] · R.

Proof. Additive cut term is k A+(n−2k)Σ_{i∈S}a_i. Its variance follows by sampling without replacement. Row-zero term is −2Σ_{i<j}r_ij 1[i,j∈S], by conservation, and has mean zero. For p_j=(k)_j/(n)_j, expansion of its square gives 4R(p2−2p3+p4): squared terms sum R, unordered pairs of edges sharing a vertex sum −R, and disjoint pairs sum R/2. The latter two identities use zero row and total sums. The cross covariance with the additive term vanishes: Σ r_ij(a_i+a_j)=0 and Σ r_ij=0. Simplification yields the displayed Q.

For the swap choose distinct i,j then choose k−1 of the remaining n−2 uniformly. Additive change is (n−2k)(a_j−a_i). Residual change up to sign is twice the sample sum of h_l=r_il−r_jl; Σ_{l≠i,j}h_l=0. Conditional residual mean is zero and variance equals 4(k−1)(n−k−1)/[(n−2)(n−3)] Σ h_l². Averaging over i,j, Σ h_l² has mean 4R/n, since each residual column sums to zero. Also E(a_i−a_j)²=2V/(n−1). This gives the two coefficients and proves orthogonality for swaps as well.

## Consequences
At exact balance n=2m, additive potentials are invisible and Var(C)=n(n−2)R/[4(n−1)(n−3)], mean-square swap=4(n−2)R/[n(n−3)]. Thus uniform root-mean-square quota error recovers exact Euclidean distance to the additive-potential quotient, not merely an upper bound. Their ratio is 16(n−1)/n².

At any nonbalanced slice 2≤k≤n−2, both coefficients L,Q are strictly positive multiples of V,R and the two observations Var(C), E D² recover them BOTH by solving a two-by-two system with distinct coefficients. Namely Q=[k(n−k) E D²−2n Var(C)]/[2(n−2)], L=Var(C)−Q. A single near-balanced slice plus its one-swap energy suffices to distinguish the hidden potential component from true nonadditive error. Without swap energy, near-balanced potential errors are weakly visible: for k=n/2±1, additive coefficient tends to one, but per-edge additive weight energy equals (n−2)V, so the cut variance response per unit edge energy is O(1/n). Exact balance plus adjacent slice constancy forces all w_ij equal when n≥6; no hidden nonconstant potentials remain. No claim that RMS controls every individual cut without a further extremal estimate.

## Replay
For n=4..10, nine deterministic integer weighted complete graphs per n, enumerated every subset and compared all interior k slice means/variances to formula. 18,288 cuts, 378 slice cases, no discrepancy. Additionally for n=4..8, five weighted graphs each, replayed 28,080 ordered swaps and 125 mean/swap slice cases, matching the mean and swap formulas. No numerical spectral assumption.

## Archive joins
- [Artin exact two-shore Gram kernel](https://github.com/eliottcassidy2000/math/blob/main/research/artin-balanced-clock-exact-two-shore-gram-batch-guarantee.md): pair span at balance uses the second Johnson layer only; the new general-k formula restores the first layer and separates them by swaps.
- [Hardy balanced matching refresh](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-balanced-slab-matching-refresh-exact-tv.md): second Johnson layer determines late matching refresh. Here single-swap exact rates distinguish first and second layers even away from balance, a distinct refresh model.
- [THM-352 quotient transport row checksum](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-352-quotient-transport-row-checksum.md): counts actual escaping half-lines after bucketing; the swap square is a weighted, second-moment read retaining the named exchange instead of just aggregate degree.
- Littlewood's additive completion gives exact rigidity and fractional matching correction cost. Our formula gives a quantitative residual metric and an independent near-balanced check without adding edges.

No claim of improved PCP hardness, bisection approximation, or Erdős #151 solution.
