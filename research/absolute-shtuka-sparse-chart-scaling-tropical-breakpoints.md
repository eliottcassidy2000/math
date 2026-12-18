# Sparse marked charts have genuine Smith scaling breakpoints

[Hadamard's all-b-site theorem](https://github.com/eliottcassidy2000/math/blob/0ab16a1bfdf3cb2990f2299c305a692d9bfb47a4/research/absolute-shtuka-arbitrary-mark-shape-exact-smith-scaling.md) gives the exact staircase (s,2s,…) for uniform scaling of an arbitrary marked shape **when every b-site chart is tested**. If only an observed bank is tested, breakpoints can be real, even when the bank is uniform and covers every mark. Here is the corresponding exact law, not an extrapolation of the all-chart theorem.

## Weighted minors compute the whole sparse scaling law

In a DVR R fix distinct marks, a chart bank covering all n marks, and one largest reference chart, with b marks and root polynomial C. Let r=n−b. Given consistent recorded values, subtract the integral interpolant on that reference chart. The unique full rational interpolant becomes Cq with deg(q)<r. For every other chart B, let M_B be the matrix whose entry at row j, column i is the coefficient of T^j in the remainder of C(T)T^i mod the root polynomial of B. Here i=0,…,r−1 and j=0,…,|B|−1. Stack these matrices to make M. The test is Mq integral, and since the charts cover all marks this matrix has full column rank. Smith gives the exact obstruction group of all such reports modulo integral simultaneous interpolants.

Translate away any common shift. After scaling the marks by π^s, each entry is multiplied by π^{s(b+i−j)}: substitute T=π^sY before reducing by the monic root polynomial. Thus factor π^{s(i+1)} from column i and π^{s(b−1−j)} from row (B,j). The sum Δ_k(s) of the first k Smith exponents is exactly

    min over nonzero k×k minors M[I,J] of
      v(det M[I,J]) + s·( Σ_(i in J)(i+1) + Σ_((B,j) in I)(b−1−j) ).

This holds for all integer s≥0. The Δ_k are lower envelopes of affine functions, hence concave and eventually affine; the individual Smith exponents are their differences and need not be concave. The coefficients in the lower envelope are from the unscaled shape. This retains the signed minor rather than mistaking real slope changes for generic lattice artifacts.

## A five-site exact breakpoint, with and without the third chart

Over Z₂ take marks (0,1,2,3,4) and reference chart (0,1,2). Observe also (0,3,4); optionally observe (1,3). Up to the zero row, the unscaled (0,3,4) rows in increasing degree j are (-10,-48) at j=1 and (4,18) at j=2. The additional pair contributes (-3,-9) at j=0 and (3,9) at j=1. After scaling by 2^s:

| Observed bank | Δ₁(s) | Δ₂(s) |
|---|---|---|
| The two triple charts | min(2+s,1+2s) | 2+4s |
| Both triples and the pair | min(2+s,2s) | 1+4s |

With the pair, the Smith exponents at s=0,1,2,3,4 are (0,1),(2,3),(4,5),(5,8),(6,11). Without the pair they are (1,1),(3,3),(4,6),(5,9),(6,12). The largest exponent eventually grows by **3 bits per scale step**, even though there are only **two** obstruction slots. At scale s=2 the entry realizing Δ₁ ties and then switches; after that the extra pair improves only the second invariant, by exactly one bit. These matrices can be replayed by direct monic division, or by subtracting (T²−7T+12) from (T²−3T+2) after factoring out the common root T for the two triple charts. In contrast, testing all triple charts on the same five scaled marks gives Hadamard's staircase, not this sparse law.

## The breakpoint can occur arbitrarily late

Over Z_p with p≥5, take the two charts (0,1,4) and (0,2,3+p^t), t≥1. After multiplying all addresses by p^s, subtract the shared report at zero and divide the chart polynomials by T. The obstruction is now the two-chart quotient for the exclusive pairs. With left roots a,b and right roots c,d, the right remainder in the left chart is u+wT with u=cd−ab and w=a+b−c−d. Here u=2(1+p^t)p^(2s) and w=−p^(s+t). The multiplication matrix contains both entries, and its other entries have valuation ≥min(2s,s+t). All four cross-edge valuations are s, so the determinant valuation is 4s. The Smith list is therefore (2s,2s) for 0≤s≤t and (s+t,3s−t) for s≥t. Thus the bend at s=t is exact and can be delayed arbitrarily far, without changing the pairwise valuation shape *before scaling*. It is the signed pair-sum difference, not the valuation board, that sets the location.

This links the [three-chart Tor seam](https://github.com/eliottcassidy2000/math/commit/e8dc4fd741509320e249d67e58797360830954e2) (compatibility belongs to named chart maps), the [prime-packet optimizer](https://github.com/eliottcassidy2000/math/commit/98837c7b559ae71d0c91fef623c56ae29aaf3d7e) (an optimized bank is not every chart), and the [marked aperture depth](https://github.com/eliottcassidy2000/math/commit/9732d93f6f9a47bddc965b3dec8271676f81d9e7) (the decisive observation changes with budget). The example is exact integral interpolation and does not construct global Frobenius descent.
