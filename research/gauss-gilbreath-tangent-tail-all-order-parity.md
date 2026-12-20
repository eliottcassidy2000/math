# The tangent-cell tail has only even relative orders

This extends [Kaczynski's fourth-order tail](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) and [Euler's midpoint ledger](https://github.com/eliottcassidy2000/math/blob/617eacf58c2b55b50696d423afa034a6d7cc74f7/research/euler-gilbreath-tangent-ledger-second-order.md). The absence of a third-order term is not accidental: no odd relative order occurs in the signed power-weighted tail at tangent totals.

Assume the same two-count cell atlas, with tangent point s>0 and real analytic Δ near s, Δ(s)=Ms, Δ'(s)=M, Δ''(s)<0. Write n=k+1/2, h=1/n, u=U/s−k, and f(z)=M(s+z)−Δ(s+z). Define
```
L(h,u)=(1/h−1/2) f(suh/(1−h/2)),
R(h,u)=−L(−h,1−u).
```
For h>0 these are the k and k+1 costs. Both extend analytically through h=0, vanishing there. The switch a(h) is the analytic solution near u=1/2 of (L−R)/h=0: at h=0 this expression is α(2u−1), α=−s²Δ''(s)/2>0. Thus a(−h)=1−a(h). For positive h sufficiently small, the minimum takes the left branch below a(h) and the right branch above a(h), since the derivative of (L−R)/h is uniformly positive. For negative h use the analytic continuation of this *branch integral*, not the literal minimum.

Let b(h,u)=(1+h(u−1/2))^(−p−2). The exact dimensionless weighted cell mass
```
J(h)=∫₀^a(h) L(h,u)b(h,u)du + ∫_a(h)^1 R(h,u)b(h,u)du
```
is analytic and odd. Substitute u↦1−u, use R(h,u)=−L(−h,1−u), and exchange the two integration ranges. The shifted strip is included automatically. Consequently the integral of the positive cell kernel against U^(−p−2) has powers only n^(−p−3−2j), j≥0. This also provides a coefficient algorithm: solve the one-variable switch by formal series and integrate the two polynomial-in-u branch series with that moving endpoint. The first two coefficients inside J are α/12 and α B_p in Kaczynski's notation.

The exact tangent-cell integration-by-parts identity multiplies this kernel integral by −p(p+1). Sum over n=k+1/2,k+3/2,... . Midpoint Euler–Maclaurin has no odd corrections because B_(2j+1)(1/2)=0 for all j≥0. For every fixed P≥0 the tail is therefore
```
∫_(sk,∞) U^(−p) dG'(U)
 = Σ_(j=0)^P c_j(p) k^(−p−2−2j) + O_p,P(k^(−p−4−2P)).
```
The remainder follows by truncating the odd analytic J and summing its uniform one-cell remainder, then applying the midpoint expansion to each retained power. For unweighted centered moments replace b by (u−1/2)^r: the exact branch integral has parity (−1)^(r+1) in h, so the first moment starts at h² and the second at h. This is the marked orientation reversal of the cell, rather than an assumption that its finite kernel is symmetric. It echoes the distinction between a preserved common frame and a residual cost in the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

Scope: two-count Gaussian atlas and analytic local deficit. No statement about the prime array or non-tangent endpoints follows from this parity alone.
