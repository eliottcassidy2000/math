# The reciprocal Collatz height can be arbitrarily close to analytic, but never tame

This refines [Hardy's reciprocal smooth-height criterion](https://github.com/eliottcassidy2000/math/blob/724457cb0a58175118f280e70b1638fff40e18fc/research/collatz-reciprocal-flat-certificate-and-topological-boundaries.md) and the [two-height compactification](https://github.com/eliottcassidy2000/math/blob/3e797b779d16eb40e80ad01ccb222ab109137e1e/research/collatz-two-height-compactification-lyapunov-equivalence.md). It establishes a regularity threshold, not Collatz.

A reciprocal certificate is a function F continuous at zero with F(0)=0, F(1/n)>0 for every positive integer, and F(1/T(n))>F(1/n) for every n>2. As in Hardy's criterion, any such certificate implies Collatz: a hypothetical orbit avoiding {1,2} would have strictly increasing positive values, so it cannot cycle, or contain an unbounded subsequence whose values converge to 0. The remaining bounded orbit would repeat and cycle.

**Conversely, if Collatz holds, one certificate has a germ at 0 in every Gevrey order s>1, even in the Beurling convention.** Here the latter means that on some neighborhood of 0, for every A>0 there is C_A with |F^(k)|≤C_A A^k(k!)^s for every k. The neighborhood may depend on s, not A. No analytic germ and no germ definable in an o-minimal expansion of the real field can satisfy the inequalities.

## Explicit fixed-order construction

Assume all hitting times h(n)=min{j:T^j(n)≤2} are finite. Then h(T(n))=h(n)−1 at n>2, and n≤2^(h(n)+1) since T(n)≥n/2. For s>1 choose 1<s₀<s. Take a nonnegative Gevrey-s₀ bump ψ on (−1,1) of value one at 0. The standard choice is a normalized exp(−(1−x²)^(−1/(s₀−1))) inside the interval and zero outside. Its derivative estimate follows by Cauchy's formula on a disk of radius a fixed small multiple of 1−|x|, followed by maximizing t^(−k)exp(−c t^(−1/(s₀−1))). Put r_n=1/(10n²), so the bumps around 1/n are disjoint. Pick b>2/(s−s₀) and put
```
w_h = exp(−2^(b h)),
F(x) = Σ_(n≥1) w_(h(n)) ψ((x−1/n)/r_n).
```
At the marked reciprocal the value increases at each shortcut step until the root cycle. Every derivative extends flatly at zero. Indeed w_(h(n))≤exp(−(n/2)^b), which is bounded above by exp(−c r_n^(−1/(s−s₀))) for some c>0. A k-th derivative is therefore bounded by C^(k+1)(k!)^s: optimize r^(−k) exp(−c r^(−1/(s−s₀))) and multiply by the Gevrey-s₀ estimate. This gives one actual height, conditional on finiteness of all hitting times, at any prescribed order s>1.

## One certificate for the entire sequence of Gevrey orders

For each n≥2 choose its normalized bump ψ_n at the same reciprocal and radius, of order 1+1/n. For every integer j<n, its norm using denominator n^(−k)(k!)^(1+1/j) is finite (the strictly larger factorial exponent wins against any geometric constant). Let M_n≥1 be the maximum of these finitely many norms. Let M_1=1 since the support at 1 is immaterial to a germ at 0. For each h, the set of n with h(n)=h is finite by n≤2^(h+1). Starting with positive w_0 and proceeding in increasing h, choose w_h small enough that w_h ≤2^(−n)/M_n for every n of that level, and w_h < w_(h−1) for h≥1. The same display, now with ψ_n, gives the marked inequalities.

Fix j. On a single neighborhood of zero missing the finitely many supports with n≤j the derivatives are bounded at Gevrey order 1+1/j. For any A>0, bumps with n≥1/A obey the A-bound uniformly, and the remaining finitely many n>j obey it with finite constants because their orders are strictly smaller. The same estimates extend derivatives by zero at the boundary point. This proves the claimed simultaneous Beurling-germ statement for all s>1.

## Definability forces the wrong monotonicity

By the [o-minimal monotonicity theorem](https://archive.intlpress.com/site/pub/files/_fulltext/journals/cdm/1998/1998-0001/CDM-1998-1998-0001-a004.pdf#page=12), a one-variable definable function is eventually monotone or constant on an interval approaching 0 from the right. Along large even inputs, 1/T(n)>1/n, so the strict inequality requires an increase in that direction. Along large odd inputs, 1/T(n)<1/n, so it requires the opposite. No ultimately monotone or constant germ works. A nonzero analytic germ with F(0)=0 is likewise ultimately strictly monotone by its leading coefficient, and the zero germ also fails. This rules out analytic or tame geometric formulas on the marked reciprocal ray, not analytic descriptions involving auxiliary variables that cannot be eliminated to a tame one-variable height.

The remaining hard step is a certificate independent of already knowing the h(n) are finite. The construction only shows that Gevrey regularity, even arbitrarily near the analytic class, is not that step.
