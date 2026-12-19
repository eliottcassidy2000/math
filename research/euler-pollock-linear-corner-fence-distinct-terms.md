# The exact integer fence at the outer Pollock corner

The [split-depth angular repair](euler-pollock-approach-outer-radius-with-split-depth.md) reaches (28−ε)a² for each fixed ε>0. The last linear-sized region below 28a² obeys a different, discrete restriction. For all a≥5, the largest norm of a quartet with four distinct nonzero tetrahedral terms in the split-center chart is exactly

    Q_max(a) = 28a² − 44a + 28,

attained by the shifted indices (4, 2a−4, 2, 6a−2). In particular, no factor-transfer argument, however many split factors are available, can enter the interval above this value.

Take absolute values of x,y and define missing wall distances u=a−|x|, v=3a−|y|. Nonzero tetrahedral terms require u,v≥2. Same parity means u≡v modulo 2. Distinctness requires u≠v, since u and v are themselves two shifted indices. The norm decreases separately as either u or v increases over 2≤u≤a and 2≤v≤3a. Any unequal same-parity even pair dominates one of (4,2),(2,4) coordinatewise; an odd pair does as well (in fact it dominates (5,3) or (3,5)). The two even extremal norm losses are
```
28a²−Q(4,2) = 44a−28,
28a²−Q(2,4) = 76a−52.
```
The former is smaller for a≥5, and all four resulting indices are distinct there. This proves the maximum without assuming a norm factorization.

More generally, fix C>0 and restrict to 28a²−Q≤Ca. Then
```
28a²−Q = (2a−u)u + 3(6a−v)v ≥ a(u+9v).
```
Thus only a *finite list* of fixed pairs (u,v) can occur, independent of a. For a large enough depending on C, the two large indices 2a−u and 6a−v are distinct from one another and from u,v. The exact fence is then the union of the affine loss laws
```
(2u+18v)a − (u²+3v²)
```
for u,v≥2 with same parity, u≠v and u+9v≤C, retaining only laws whose actual loss is at most Ca. In each ordering of a fixed finite list, different slopes stabilize in order, and equal slopes are distinguished by their constant terms unless the two laws coincide.

This is a condition on the actual height gap, not on angular density. It complements the [five split factors at the 27 shell](gauss-pollock-sharp-five-split-factors.md). None of these single-chart bounds proves general Pollock coverage.
