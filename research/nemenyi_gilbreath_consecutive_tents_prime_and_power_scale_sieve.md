# Prime and perfect-power scales sharpen the actual-prime tent count

The [thin-translation sieve](https://github.com/eliottcassidy2000/math/blob/4ab13c2e0811c127d870c6cf7954d76513ec8467/research/gilbreath-thin-translation-consecutive-prime-density.md) bounds sharp-width tents while keeping the minimum half-gap m in a thinner range than scale s. One can also thin **the scale itself**, without losing a power to Hölder or assuming singular-series independence.

Fix a finite dictionary of length-n shapes z, with nonnegative entries and positive sum. Count actual consecutive-prime packets ending by X whose half-gaps are m+s z_i, with 1≤m≤C(1+s)^β, 0≤β≤1. Require s=t^d for a fixed positive integer d, and let δ=0 if t ranges over positive integers or δ=1 if t must be prime. Put a=1+β+1/d. Then the count is
```
O( X / [ (log X)^((n+1)/a) (log log X)^(δ/a) ] ).
```
All constants can depend on the fixed dictionary,C,β,d. A restriction to further fixed entrance or scale residues only decreases the count. For the sharp-width mod-five tent within bounded additive excess of the optimum, this gives exponent 28/3 for square scales, and exponent 28/3 with an additional (log log X)^(2/3) in the denominator for prime-square scales. Mod-seven analogues have exponent 12. For prime scales (d=1), the existing exponents 7 and 9 gain a square-root log-log factor. This is unconditional counting, not an existence result.

## Uniform pair moments on the thinned axis

Let f(u)=u/φ(u), and fix positive c,e and an exponent A. For 1≤m≤M≤CT^d, consider L(t)=cm+e t^d on 1≤t≤T. Then
```
Σ_t f(L(t))^A ≪ T/(log T)^δ
```
uniformly in m, with the sum restricted to prime t when δ=1. Expand f(u)^A=Σ_(q|u) g_A(q); g_A is nonnegative multiplicative, supported on squarefree integers, with g_A(ℓ)=(1−1/ℓ)^(-A)−1=O_A(1/ℓ) for primes ℓ. Strip the finitely many primes dividing e from the divisors; their factors change the upper bound by at most a constant. For the remaining q the polynomial has at most d^ω(q) roots modulo q, independently of m, by the finite-field root bound and CRT.

Split at q≤√T. For larger q, use L(t)≪T^d, g_A(q)≪_ε q^(−1+ε) and the divisor bound τ(L)≪_ε L^ε. Taking ε small enough in terms of d shows the entire large-divisor contribution is O(T^(-1/4)) per t. For smaller q and unrestricted t, count each residue by T/q+1≪T/q. For prime t, use [Montgomery–Vaughan's Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) on reduced classes, giving O(T/(φ(q) log T)) since q≤√T. Each non-reduced root class contains at most one prime, since any such prime divides q. The main Euler sum Σ_q g_A(q)d^ω(q)/φ(q) converges (also with q instead of φ(q)); the total non-reduced error is at most Σ_(q≤√T) g_A(q)d^ω(q)≪_ε T^ε, negligible. This proves the uniform pair moment without using equidistribution for large moduli.

## From moments to a consecutive-packet bound

For a shape z let B_i be its partial sums and P_i=2im+2B_i t^d its raw offsets. As in the thin-translation argument, its singular series is bounded by a fixed constant times a product of fixed powers of f(P_j−P_i). For pairs with B_j>B_i use the previous moment along t, uniformly in m; for B_j=B_i, use the elementary initial-interval moment along m and the count of t. Hölder across pairs then gives O(MT/(log T)^δ) for the singular-series sum over 1≤m≤M and t≤T. No coprimality of different pair differences is assumed.

If the span is ≤Y, positivity gives m≪Y^β and t≪Y^(1/d). Apply the [uniform upper-bound tuple sieve, Chojecki Lemma 2](https://www.ulam.ai/research/erdos852.pdf#page=2) to each shape and integer pair. The short-packet count is bounded by
```
O( Y^(β+1/d) + X Y^(β+1/d) / [ (log X)^(n+1) (log Y)^δ ] ).
```
The first term also absorbs inadmissible tuples with exceptionally small marked primes. For the long packets, each actual prime gap is counted at most n times in the summed spans, giving O(X/Y) unconditionally. Set Y=(log X)^((n+1)/a)(log log X)^(δ/a). The two main bounds balance, and the shape-count term is negligible.

This argument keeps the arithmetic mark defining the scale instead of replacing the sparse scale set by a full integer interval. As a consequence, PNT and pigeonholing give a run of Ω((log X)^((n+1)/a−1)(log log X)^(δ/a)) consecutive prime-window starts avoiding this specified subclass somewhere below X whenever the exponent is positive. It says nothing about arbitrary scales in the same tent family or the full leading-one wall.
