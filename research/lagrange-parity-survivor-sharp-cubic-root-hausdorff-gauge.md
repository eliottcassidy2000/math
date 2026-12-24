# The cubic-root Hausdorff gauge of the parity-survivor language

Let p∈(1/2,1), h=H₂(p), and let E_p be the infinite binary sequences satisfying Σ_(i≤n) w_i≥pn for every n. Use the dyadic metric: cylinders of length n have diameter 2^(−n). The same conclusions hold in the binary real embedding. This includes p=log₃2 in [KPS's strict survivor observer](https://github.com/eliottcassidy2000/each-problem/commit/1c086d1cab224772fe60dfaa96808c9afdf8a308), whose fixed-level count gave zero at logarithmic gauge corrections with exponent <1/2.

**The stretched-exponential gauge exponent is exactly 1/3.** For gauge g(2^(−n))=2^(−hn) exp(n^γ), the Hausdorff measure of E_p is zero if 0<γ<1/3 and infinite if γ>1/3. At g(2^(−n))=2^(−hn) exp(A n^(1/3)), sufficiently small A>0 gives zero and sufficiently large A gives infinity. The sharp amplitude at γ=1/3 is not determined. In particular every fixed power of log(1/r) is still on the zero side.

## Tilted cylinder identity

Let μ_p be the Bernoulli(p) measure and X_n=Σw_i−pn its centered walk, with variance per step σ²=p(1−p). Set α=log(p/(1−p))>0 using natural log. For each finite word,

    μ_p([w]) = 2^(−h n) exp(α X_n(w)).

The cost of a survivor cylinder in the proposed gauge is its μ_p mass times exp(n^γ−α X_n). This makes the endpoint height and the cost of keeping a walk in a strip competing constraints.

## Zero side: stop high paths and confine the rest

For γ<1/3 choose η with γ<η<(1−γ)/2. For any m, use the prefix-free cylinders that first reach X_n≥n^η after time m (including n=m). Their summed gauge cost is bounded by sup_(n≥m) exp(n^γ−α n^η), since the cylinders are disjoint in μ_p. This tends to zero. Thus paths hitting the barrier arbitrarily late have zero measure.

All other survivors eventually stay below n^η. Fix the time m from which this holds. Up to a large time n, after m their heights stay in [0,n^η]. Partition the remaining time into blocks of length proportional to n^(2η). By the binomial CLT, each block has a fixed positive probability of a net displacement of magnitude greater than n^η, independently of the other blocks. Such a displacement cannot occur when both block endpoints lie in the strip. The probability of confinement is therefore at most exp(−c n^(1−2η)) for n large (c>0, m fixed). Cover by the surviving length-n cylinders. Since X_n≥0, their summed cost is at most exp(n^γ−c n^(1−2η)), tending to zero. Countable union over m finishes.

At γ=1/3 the same proof with strip width n^(1/3) works for a sufficiently small coefficient A: the hit-cover exponent is (A−α)n^(1/3), and the confinement exponent is (A−c)n^(1/3).

## Infinity side: glue literal blocks in a widening strip

Choose a sufficiently small constant ε>0. At stage j use a block of length floor(ε j²); require that the height starts in [j,2j], stays within j/2 of its starting height, and ends in [j+1,2(j+1)]. Begin at some large j₀ using a fixed prefix of ones with height in [j₀,2j₀].

Uniformly for any starting height in [j,2j], the permitted endpoint displacements contain either [2,j/4] or [−j/4,−2] for large j (use the positive interval in the lower half of the starting range). The binomial CLT gives probability bounded below for landing in the selected interval. Choose ε small enough that Kolmogorov's maximal inequality makes the probability of leaving [−j/2,j/2] smaller than half this bound. Consequently each block condition has conditional probability at least a fixed ε₀>0 under the unconditioned Bernoulli increments. These conditions define a probability measure ν by conditionally sampling each block. Every path it supports remains above zero.

The resulting time is proportional to j³, the height within a block is O(j), and conditioning up through that block multiplies a prefix's density relative to μ_p by at most ε₀^(−j) times a fixed constant. This is true for an incomplete last block too, by bounding its conditional probability of later success by one. Thus

    ν([w]) ≤ C·2^(−hn) exp(C' n^(1/3))

uniformly in length-n cylinders. When γ>1/3, the ratio of this bound to g's cost tends uniformly to zero. The mass distribution argument yields infinite g-Hausdorff measure; the same holds at γ=1/3 if A>C'. For the real embedding any comparable nondyadic interval meets at most two length-n dyadic intervals, up to endpoints, which carry no atoms of ν. This preserves the zero/infinity conclusions.

The proof is elementary at the level of the power 1/3: confinement costs n/width², while the tilted cover prices height itself. It gives no assertion about ordinary Collatz convergence, integer survivors, or an exact transition amplitude.

## Archive splices

* [Complement-class Gram charges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): two ways of pricing survival need not sum. Here a path either admits a cheap stopping cylinder or must pay confinement; using only one fixed level loses that separation.
* [Negative excursions at the rightmost Bring zeros](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-wheel-negative-excursion-exponent.md): the one-sided threshold is essential; no absolute-value excursion bound is substituted for the actual direction of the barrier.
* [Physical survival's critical boundary layer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-prior-signed-physical-boundary-layer.md): balancing two distinct costs produces a nontrivial scale. Here the two scales meet at width n^(1/3), not at a log power.
* Random Plasma read [odd_first_visits L238–302](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex#L238-L302): the support of first visits remains bounded away from zero while repeated laps make another minimum vanish. This is a different first-hit versus fixed-depth separation and does not identify those marks with the binary gauge.
