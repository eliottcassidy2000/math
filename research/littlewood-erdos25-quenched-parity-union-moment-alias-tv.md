# Arbitrarily high-order quenched aliases with a constant total-variation gap

Conditional finite-carrier model for [the all-order annealed tail and quenched alias](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/erdos25-annealed-tail-transform-and-quenched-alias.md). This is an abstract marked-law obstruction, not an arithmetic counterexample to Erdős #25.

Fix n≥2 equally weighted carrier points x_1,...,x_n and one delayed extra hit at each (d=1). Original hit sets S_i consist of named physical marks with independent uniform variables U_q. Thus W_i=|S_i| and the normalized quenched excess is X_p=F_p/p=(1/n)Σ_i 1[U_q>p for every q∈S_i].

## Exact construction

Make two mark universes. For the even bank take one mark for each nonempty even subset T⊆[n]; for the odd bank take one mark for each odd subset T. Mark T is in S_i exactly when i∈T. Both have W_i=2^(n−2), and all d=1, so the entire ordinary annealed tail agrees.

For each nonempty proper collection J⊊[n], its union size is identical in both banks:
    |∪_(i∈J)S_i| = 2^(n−1)−2^(n−|J|−1).
Indeed parity is balanced on the nonempty complement; the omitted empty-set marker cancels between total and complement counts. For the full J the even bank union has size M−1 and odd bank size M, with M=2^(n−1).

For any k<n and arbitrary p_1,...,p_k∈(0,1), the mixed moment E[X_(p_1)...X_(p_k)] agrees exactly. Expand by carrier names i_1,...,i_k. A physical mark must survive the largest requested retention among its incident selected points. Sort thresholds descending, and express the number of marks first encountered at each threshold as differences of the sizes of successive nested unions. These unions involve at most k distinct points, so their sizes agree between the two banks. Independence of physical marks makes the mixed term equal. This applies also with repeated carrier points or thresholds.

## Exact first disagreement, and a nonvanishing gap

Write K=nX_p for number of surviving carrier points. All factorial moments E[binom(K,k)] agree for k<n. At k=n the even-minus-odd difference is
    Δ=p(1−p)^(M−1).
This is the difference of the all-survive event, where every original mark must survive. Thus the entire probability generating polynomial differs by precisely Δ(z−1)^n. Coefficientwise:
    Pr_even(K=j)−Pr_odd(K=j)=Δ(−1)^(n−j) binom(n,j).
Hence exact total variation is
    TV = 2^(n−1) p(1−p)^(2^(n−1)−1).
It is maximized at p=1/M, where TV=(1−1/M)^(M−1)→e^(−1). So even arbitrarily many exact lower-order **mixed** moments fail to give uniform TV at a diminishing retention scale. At n=3 the even bank is the triangle of pair marks, the odd bank is the common triple plus three private singleton marks; first and second moments agree, third differs.

There is no contradiction with weak convergence from moments at fixed p: these increasingly fine laws and their retention parameters change, and the total-variation metric reads exact individual survivor counts.

## Sharp named-carrier cost

Suppose two integer mark multisets (no marks outside all S_i) have the same size of every nonempty proper named union, but different full-union sizes. Let δ_T be the signed difference in multiplicities of marks with exact incidence T≠∅; introduce δ_empty=−Σ_(T≠∅)δ_T. Now total signed mass is zero. Every nonempty proper J has zero signed union, hence Σ_(T⊆K)δ_T=0 for every nonempty proper complement K. Boolean induction gives δ_T=(−1)^|T|δ_empty for each proper T, and total zero gives the same for full T. Therefore the only ambiguity direction is the top parity character. Since multiplicities are integers, a nonzero discrepancy forces at least one copy of every nonempty even pattern in one bank, and every odd pattern in the other. The minimal physical mark counts are M−1 and M. The construction attains them. This is sharp for **named proper-union agreement**, not a claimed minimum for anonymous moment equality.

## Three historical connections

- [Cyclic-triple hypergraph and midpoint obstruction](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md): the tournament refinement retains named cross-face incidences, and this alias shows precisely why low-order common-mark incidences can miss a top parity bit.
- [June S599 inclusion-exclusion cancellation](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/07-reflections/lrc-pvsnp-inclusion-exclusion-cancellation-many-fields-s599.md): the alternating coverage sum is literal here; the parity perturbation lies in its proper-face kernel and survives only in the top term. No complexity separation follows.
- [Granville short quenched two-fiber Poisson–Gamma law](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/gilbreath_granville_short_quenched_poisson_gamma_20261214.md): both fibers share the same exposed start; the mixed factorial moment method proves conditional weak convergence at fixed rank. The present example diagnoses a distinct obstruction to uniform TV when the number of points grows.

The arithmetic missing step is whether the congruence-cylinder incidence families for #25 have the structural restrictions that exclude such high-order carrier trades. Marginal tails alone cannot address that.
