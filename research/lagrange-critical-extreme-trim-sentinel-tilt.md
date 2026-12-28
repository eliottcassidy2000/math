# At the critical trim scale a sentinel tilt changes the leading correction

Use the [batch likelihood notation](https://github.com/eliottcassidy2000/math/blob/2eaf22b8b22b2f65d56be7a9f92fc79f6c3e502e/research/lagrange-growing-extreme-trim-rejection-tariff.md): Q is the uniform n-vertex law, L is the trimmed-to-uniform likelihood, U,V are the upper/lower extreme binomial tail quantiles multiplied by n. Remove r high outdegree and s high indegree vertices, with b=r+s and b sqrt(log n/n)→β∈(0,∞).

**Critical-scale obstruction to extrapolation.** For every η>0 there exists an explicit positive c=c(β,η) such that on a set of uniform children of probability at least 1−η−o(1),
```
log L + log(r!s!) − r log U − s log V ≥ cb.
```
Thus one cannot simply continue the subcritical log-likelihood expression with an o(b) error at the critical scale. The proof is a lower bound, not a complete critical likelihood or acceptance law.

## The balanced contact shift and its cost

Write M_+ and M_- for the greatest outdegree and indegree in the child. Fix 0<δ<1/4. Call a child vertex an upper sentinel if its outdegree exceeds M_+−(1/2+δ)b; similarly call it a lower sentinel using indegree. On U,V in a compact positive range the two groups are disjoint for large n: M_++M_-−(n−1) is of order sqrt(n log n), much greater than b. Let K be their combined size. Under Q, K is tight. Indeed first bound U,V above by a fixed A, then compare the two resulting deterministic compact-intensity extreme thresholds after the O(b) backward shift. Each expected count remains O_{A,β}(1), so Markov bounds K uniformly.

The binomial tail shift used here has a sharp constant. Uniformly when the original threshold t has compact positive scaled tail intensity and h/b stays bounded,
```
Pr(Bin(n−1,1/2)≥t+h)/Pr(Bin(n−1,1/2)≥t)
  = exp(−2√2 β h/b + o(1)).
```
For completeness, Stirling's formula and the binomial atom ratios give t−(n−1)/2∼sqrt(n log n/2). In that range the ratio of consecutive masses at t+j is 1−a_n(1+o(1)), with a_n=4(t−(n−1)/2)/n, uniformly for |j|≤C/a_n for any fixed C. Monotonicity of the ratios then bounds the remaining tail geometrically and gives tail/atom∼1/a_n by a Riemann sum. Applying these facts along the bounded normalized shift proves the ratio, with a_n b→2√2β. A bounded change in dimension gives the same limit by Bernoulli coupling.

Fix the sets of fresh labels. Require each upper sentinel to win at most floor((1/2−δ)b) new contacts and each lower sentinel to gain at most that many new incoming arcs. Every sentinel costs an independent row constraint; taking the extreme count on each row gives probability at least exp(−b K I(δ)−o(b)) for bounded K, where
```
I(δ) = (1/2−δ)log(1−2δ) + (1/2+δ)log(1+2δ).
```
After this, all child outdegrees are at most M_++(1/2−δ)b and all child indegrees are at most M_-+(1/2−δ)b, by the definition of the two sentinel sets. Expose also the independent internal fresh tournament and require every fresh degree in either direction to be at least b/2−b^(2/3)−1. This has probability 1−o(1) by a binomial union bound.

Ignore fresh contacts to sentinels entirely when testing a fresh candidate's own score: the remaining external degree components are independent Bin(n−K,1/2) over the fresh vertices, independent of both previous events. It suffices to require each high mark's relevant external degree to exceed M_±−δb+b^(2/3)+2. The high outdegree and high indegree marks are guaranteed to be the designated sets: they beat all child vertices in their relevant directions, and cannot interfere with the opposite set because M_++M_-−(n−1)≫b. Uniformly on compact quantile ranges and bounded K, the last independent product is
```
(U/n)^r (V/n)^s exp(b·2√2β δ + o(b)).
```
Multiply by the row cost and by the exact combinatorial factor (n+b)_b/(r!s!). The last factor's numerator is n^b exp(o(b)). This gives a log-likelihood surplus per b of at least 2√2β δ−K I(δ)+o(1). For the chosen probability level take a deterministic K₀ bounding K there, and then choose a small fixed δ with 2√2β δ>K₀ I(δ), possible because I(δ)=2δ²+O(δ⁴). Half the resulting strict gap gives the claimed c.

The distinguishing data are the rows close to the *two named cutoffs*, not all child rows. The old [all-bad deletion bank](https://github.com/eliottcassidy2000/math/commit/93373ec23f27eeed7aee592b05b03947e73443b8) cautions that the number of critical marks needs a hypothesis, here probabilistic tightness. The [tile-diagonal classification](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) distinguishes named contacts from a bulk position statistic. The [adaptive scanline experiment](https://github.com/eliottcassidy2000/math/commit/dc1ccb6716a2e28b2be2dc850d78404b0c02d3ff) is only an analogy for treating selected rows separately. The remaining upper-bound question is whether optimizing the sentinel row shifts with their actual score offsets captures the full critical exponent.
