# 217 — Exact exponent budget under the hyperplane-slicing proof's shift axioms

Dec 23, 2026. Cycle 9/223. Source [217](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/tex/logarithm.tex) notes that its random-product distribution cannot remove the logarithm by introducing dependencies while retaining two specific shift axioms. Read intro, proof structure, parity corollary and entire logarithm argument. Here the optimal conditional mean degree and maximum exponent cap under exactly those axioms are computed, including unequal per-axis costs and shift constants. No stronger universal slicing lower bound is asserted.

## Theorem

Let ν be a probability distribution on vectors k in {0,...,A}^m. Let I={k_i≥1 for every i}, and suppose ν(I)≥1−δ, 0<δ<1, and for every k∈I,

    ν(k) ≤ c_i ν(k−e_i),    c_i>1.

For positive weights w_i, the minimum possible conditional expected weighted degree given I is exactly the value of the following finite-dimensional convex optimization:

    min ∑_i w_i F_i(a_i),
    0<a_i≤1,   ∑ a_i/c_i≤δ/(1−δ),
    a_i S_i(A)≥1,

where S_i(j)=(c_i^j−1)/(c_i−1) and

    F_i(a)=∑_{j≥0} (1−a S_i(j))_+.

If the feasible set is empty, no such ν exists. One can allow unbounded finite supports by removing the A constraint. With identical c_i=c, w_i=1 the optimum is exactly m F(a), where a=min(1,cδ/[m(1−δ)]). The least feasible common cap is

    A_min=ceil(log_c(1+(c−1)/a)).

For the source's c=2, δ=1/64, this becomes a=2/(63m) and A_min=ceil(log₂(1+63m/2)), not the source's sufficient cap ceil(log₂(64m)).

### Proof

Write s=ν(I) and let p_i(j)=Pr[k_i=j|I]. Summing the shift inequality along each positive fiber yields p_i(j)≤c_i p_i(j−1) for j≥2. Put a_i=p_i(1). The total ν mass on the face where just k_i=0 is at least s a_i/c_i, because each positive vector with k_i=1 has a different predecessor there. These faces are disjoint, so ∑a_i/c_i≤(1−s)/s≤δ/(1−δ).

For every j≥0, ∑_{r=1}^j p_i(r)≤a_i S_i(j). In particular a_i S_i(A)≥1. The tail-sum formula for nonnegative integer expectation gives E[k_i|I]≥F_i(a_i). This proves the lower bound without assuming any independence. Each F_i is convex and nonincreasing, since it is a finite sum locally of positive parts of affine functions (or equivalently a convergent finite sum on any compact subset of a>0).

For equality, choose any feasible a_i and let p_i be the earliest-fill distribution: p_i(j)=a_i c_i^(j−1) until the first j where cumulative mass would reach or exceed 1, then take exactly the remaining mass there and zero later. It satisfies the shift inequality, has mean F_i(a_i) and supported on ≤A. Put interior mass ν(k)=(1−δ)∏p_i(k_i). For each face with exactly one zero i, assign mass (1−δ)(a_i/c_i)∏_{h≠i}p_h(k_h); place all remaining mass outside I, e.g. at all zeros (for m=1 this only increases its single face). The total assigned does not exceed 1 by feasibility. All shift inequalities hold including k_i=1, and conditional means attain the lower bound. Thus dependencies cannot improve the objective, although the unconditional construction is not independent because its boundary has only one-zero faces.

For the homogeneous case Jensen yields ∑F(a_i)≥mF(mean a_i)≥mF(a), with equality for equal marginals. The cap follows from aS(A)≥1.

For A=A_min, the exact mean per coordinate is

    F(a)=A−a[(c^A−1)/(c−1)^2−A/(c−1)].

Thus the leading obstruction is m log_c(m/δ) up to O_c(m) when δ is bounded above away from 1; it is not an artifact of using independently generated exponents. E.g. c=2, δ=1/64,m=64, a=1/2016, A_min=11, exact conditional mean per coordinate 11−2036/2016=9.990079365..., whereas the source's sufficient cap is 12.

## Weighted budgets and transfer scope

The unequal c_i,w_i theorem gives a separable convex resource allocation on the named one-zero faces. For a fixed threshold family with expensive input factors, reducing its shift penalty c_i or weighting degrees w_i changes the optimum by this explicit tariff. If desired, one can solve the piecewise-linear objective by distributing a_i/c_i resource in order of marginal improvement until the budget is exhausted. This optimizes the *proof mechanism*, not necessarily the actual number of hyperplanes needed. A linear slicing bound must abandon or strengthen some other ingredient, not merely correlate exponent choices subject to the same shift rules.

## Historical joins

- [Square-sum reflection and prime-square chart](https://github.com/eliottcassidy2000/math/commit/1e135a0e0c1d942ad87540009d4b6fc95e14ee4e): it isolates sign/projection costs across named odd moduli; our exact lower faces are similarly marked, and dropping the label of a zero would falsely let different budgets pay one another.
- [March k-nacci convergence rate](https://github.com/eliottcassidy2000/math/commit/76960cb5621908c9b8c9d2b8dfcebd5496d4c89e): a truncated geometric sum controls the growth gap there; here its inverse determines the first feasible exponent cap.
- [March staircase Young hooks](https://github.com/eliottcassidy2000/math/commit/07e4006762f50ca625e7426fdb13d5f12dd97fc7): the staircase distinguishes exact layer counts from merely a maximum level. The earliest-fill distribution gives the complete expected-degree budget rather than just a largest-exponent estimate.

This is a sharp optimization of 217's two shift axioms and its weighted extension, not a proof of the open linear slicing conjecture.
