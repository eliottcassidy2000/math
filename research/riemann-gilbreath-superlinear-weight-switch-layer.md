# Superlinear weights pin the tail zero to the actual switch

For [Lagrange's compact p/k regime](https://github.com/eliottcassidy2000/math/blob/0e05b7a1684480452c1287d935b43891898b0df9/research/lagrange-gilbreath-tangent-reflection-all-orders.md), the Gaussian zero is asymptotic to a fixed fraction of the cell. Here let p/k→∞ with no upper growth restriction, and write a_k for the true switch fraction. Then the unique smooth zero u_k satisfies

    (p−1) log((k+a_k)/(k+u_k))
     = log((p−1)/(k+a_k)) + O(1/k + exp(−c p/k))

with an absolute c>0 for sufficiently late cells. In particular a_k−u_k ∼ (k/p) log(p/k).

To prove this, in x=U/s−k use the normalization of the curvature measure in the linked note. The first atom at a_k has mass 1+O(1/k), and the negative smooth density on [0,1] is 1+O(1/k), uniformly on both branches. The future density and each future unit-cell atom mass remain bounded. For W(x)=(1+x/k)^−p and 0≤u≤a_k, the negative continuous mass from u is therefore

    (1+O(1/k + exp(−c p/k))) · (k+u)W(u)/(p−1).

Indeed the exact power integral beyond 1 relative to that beyond u is ((k+1)/(k+u))^(1−p); the separation 1−a_k stays bounded below. Similarly all atom masses beyond the first give a relative O(exp(−c p/k)) error against W(a_k). Bound their monotonically decreasing weights by the first future weight plus its power integral, since the switches in successive cells stay a distance bounded below from a_k. The positive atomic contribution before the switch is thus (1+O(1/k+exp(−c p/k)))W(a_k). At u=0 the continuous contribution dominates exponentially; as u approaches a_k from below it is smaller by a factor asymptotic to k/p. Strict monotonicity before the first jump gives unique equality. Equating the estimates and taking logs proves the displayed formula.

The archive [rounding boundary](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) gives a_k=1/2+C/k+O(k^−2), C≈−0.302825. On the scale p∼β k² log k for fixed β>0, this means

    k(u_k−1/2) → C−1/β.

For p≫k² log k that limit is C instead: the finite switching strip, not the exponential profile at a centered jump, determines the first correction. As in the [off-grid midpoint comparison](https://github.com/eliottcassidy2000/math/blob/34c7601c07cf7c6c244b5ad7a8407209520e4595/research/erdos-gilbreath-tangent-tail-all-order-reflection.md), replacing the actual switch by its midpoint discards a term at the very scale being measured. None of this estimates actual consecutive-prime gaps.
