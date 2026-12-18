# The balanced two-block repunit collision discrepancy is exactly 1/(12L) to first order

The [central two-block mixing theorem](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md) gives O(1/L) chi-square discrepancy for the residue of a uniformly chosen length-2L binary word of weight L modulo q=2^L−1. In fact
```
χ²(μ||U) = 1/(12L) + O(L^(−2)).
```
This is a sharp collision statement; it does not by itself determine the first-order total-variation constant.

Use the source's three-state collision trace. Write x=e^u,y=e^v and let λ(u,v) be its Perron root near zero, divided by e^(u+v) to center it. The simultaneous complement and interchange symmetries make log λ even in total degree and symmetric in u,v. The quadratic is (u²+v²)/4. To determine its fourth-order Taylor term, three one-parameter calculations suffice:

1. On an axis the [exact marginal eigenvalue](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md#fourier-saddle) gives log λ(u,0)=log 8+2 log cosh(u/2). The pure fourth coefficient is −1/96.
2. At v=u the symmetry on the two outer carry states reduces the centered transfer to the 2×2 matrix with rows (4 cosh u,4 cosh u) and (2,4+2 cosh 2u). Its characteristic equation gives λ(u,u)=8+4u²+u⁴+O(u⁶), so the fourth coefficient of the logarithm on this diagonal vanishes.
3. At v=−u, the full characteristic polynomial has trace 6+8 cosh u, sum of principal 2×2 minors 16+40 cosh u, and determinant 64. It again gives λ(u,−u)=8+4u²+u⁴+O(u⁶), hence zero log-quartic coefficient.

It follows that the centered logarithm is
```
log λ = log 8 + (u²+v²)/4 − (u⁴+v⁴)/96 + u²v²/48
        + O((|u|+|v|)^6).
```
The unique saddle and the spectral gap are as in the central mixing proof. On the contour u=iθ,v=iφ the quartic terms keep their signs. The leading Gaussian is exp(−L(θ²+φ²)/4); its coordinate second and fourth moments are 2/L and 12/L², and its mixed fourth moment is 4/L². The resulting *relative* correction to the collision coefficient is L(−24/(96 L²)+4/(48 L²))=−1/(6L). The sextic Taylor remainder and squared quartic terms are relative O(L^(−2)), by Gaussian moments and exponential control outside the saddle. Hence
```
Σ_a A(a)² = [8^L/(πL)](1−1/(6L)+O(L^(−2)).
```
Stirling gives binom(2L,L)²=[16^L/(πL)](1−1/(4L)+O(L^(−2))). Multiplying by q and dividing by this square yields the stated 1/(12L). The positive constant distinguishes a genuinely present collision defect from the [large pointwise run-versus-alternation gap](https://github.com/eliottcassidy2000/math/blob/f268e3efcc866ecbf454353a1e9fa070a11e6da0/research/riemann-repunit-two-block-central-mass-run-versus-alternation.md). Neither statement inserts prime indicators.
