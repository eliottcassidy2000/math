# A pooled full-block Chowla input for the twin-prime triangle bound

The [complementary-divisor reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) does not need cancellation on each individual root, or a maximum over subintervals. The following full-block input suffices at the same exponent. This is a weakening of the sufficient hypothesis, not a proof of it.

For odd q, set (f_q(n)=1_{n\text{ odd}}1_{q\mid n(n+2)}\lambda(n)\lambda(n+2)), and let (V_q(y)=\sum_{y<n\le 2y}f_q(n)). Let s(q) be the largest integer with s(q)² dividing q.

**Criterion.** Assume Dirichlet GRH. Fix 37/38<θ<1 and any sufficiently large fixed K. It suffices that for every A>0, uniformly as real y grows,
    
    sum_(odd q≤y^θ, s(q)≤(log y)^K) |V_q(y)| ≪_A y/(log y)^A.
    
This still conditions on the polynomial root *union*, and it still asks for a power level and zero-centered cancellation. No estimate is needed for any separate root or for longer square parts.

## Why the root union is exact

In the cited reduction write P(n)=n(n+2) and use l=P/d for the large divisors d>X^r. Choose r<39/38 with 2−r<θ and fixed positive slack. On expanding μ²(P/l), the inner coefficient for fixed (l,e) is signed by λ(l)μ(e), weighted by log²l, and the interval is cut below by P(n)>lX^r. **All** roots of q=l e² divide P(n) with the same coefficient and the same lower cutoff. Thus the actual observable is the sum of their contributions *before* taking the absolute value, not a maximum over roots. For example on (1000,2000] the two signed sums at q=47 are −2 and +2 in the classes 0 and 45: the pooled sum vanishes while neither root does.

Discard terms with s(q)>(log X)^(K/2). Since q|P(n) and the two odd factors of P are coprime, one of the two has a square divisor with square root above (log X)^(K/4). There are O(X/log^(K/4)X+√X) such n, by summing X/f²+1 over roots f. Their total weight is at most O(τ(P(n))² log²X) per exceptional n. Fixed divisor moments and Cauchy–Schwarz make the total o(X) for sufficiently large K. In the retained terms e≤s(q), so q≪X^(2−r) log^K X. This retains the exact squarefree gate; it does not replace μ by λ.

## Recovering arbitrary lower cuts from full blocks

Let Q=X^(2−r+ε) with fixed 0<ε<θ−(2−r), absorbing the logarithms. Use a mesh of spacing at most H=X/log^D X for t in [X,2X]. For each mesh point t, reconstruct the sum up to t from the disjoint full blocks (t/2^j,t/2^(j−1)] with j≥1, ending at t and stopping when the next lower endpoint would go below X/log^D X. This leaves an initial interval of length O(H). Do the same for X and subtract. For all selected block endpoints y, Q≤y^θ and s(q)≤(log X)^(K/2)≤(log y)^K for large X. There are O(log^D X log log X) full-block calls, so arbitrary log savings absorb the cost of summing over the mesh. Errors from the omitted initial interval and rounding t to the mesh are each at most τ(q)(O(H)/q+1), using the number of polynomial roots modulo odd q. This bound holds uniformly over t for each q, so it is charged once, not once per mesh point. Summing with any fixed divisor-power weights makes these errors O(H log^C X+Q log^C X), by standard fixed divisor moments. Pick D large enough.

Thus the sum over retained q of the maximal pooled discrepancy, with the weights τ(q) log²X needed to pay for the (l,e) multiplicity, is o(X). For the weighted full-block calls one can either use Cauchy–Schwarz with the assumed arbitrary log savings and trivial occupancy τ(q) O(X/q), or directly repeat the moment argument. The complementary divisor sum is therefore o(X); combined with the established small-product cutoff under GRH it gives Hardy–Littlewood, hence the subquadratic triangle deficit. The same argument replaces rootwise maximal input above 26/27 in the alternative cutoff conditional on unshifted Möbius levels approaching one.

## Where pooling cannot be applied directly

[Euler's refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) instead restricts to balanced named factors. Its additional lower cut depends on the split, so the root union cannot simply be substituted into that proof. The full-block reconstruction and square-part thinning work rootwise there too (use fixed slack in the factor ceiling to cover y≥X/log^D X). These are two ways to remove requirements, not a claim that the restricted union obeys the same cutoff.

## Archive transfers

- [Fixed-short ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md): preserve the object that controls the weight before gluing. Here a common interval and coefficient allow pooling; split-dependent intervals do not.
- [Clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): identical scalar reads can conceal different marked contributions. The explicit q=47 replay shows why pooled cancellation does not imply cancellation separately.
- [Sparse exception charging](https://github.com/eliottcassidy2000/math/commit/50539f3c09859efc552ff8f149eee5f6bb131afd): bound a thin exceptional set separately from the collision bulk. Here a divisor moment, not an independence assertion, pays for the square-part tail.

The shifted input remains open; this note changes the requested observables, not the exponent or the unconditional status.
