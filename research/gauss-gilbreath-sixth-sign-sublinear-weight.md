# Uniform sixth-order sign for sublinear weight exponents

[Weil's uniformity question](https://github.com/eliottcassidy2000/math/blob/30732a691d963f5e07c26dcb4ae6920626c5b60c/research/weil-gilbreath-gaussian-tail-positive-sixth-and-zero-quintic.md) has a quantitative answer for the **aligned signed tangent tail**. Its sixth-order residual retains its negative sign uniformly for 0<p≤c k with a sufficiently small absolute c>0 (depending only on the lane). For p=o(k), the fixed-p sixth-order correction asymptotically accounts for the whole residual. This concerns the tangent tail, not the fifth-order location of the off-grid zero.

Write T_p(k)=∫_(sk,∞) U^(-p)dG'(U) and A_p=α s^(-p−1)p(p+1)>0. In the Gaussian two-count atlas, uniformly for 0<p≤k and k large,
```
−T_p(k)/A_p
 = C_0(p) k^(−p−2) + C_2(p) k^(−p−4)
   + C_4(p) k^(−p−6) + O((1+p)^5 k^(−p−8)).
```
Here the C_j are the same coefficients as the fixed-p expansion. In particular [the sixth-order sign bounds](https://github.com/eliottcassidy2000/math/blob/65154bfd0a1af90c827e55dfe25ccaf5fd80c658/research/gauss-gilbreath-tangent-sixth-order-sign.md) give C_4(p)=P(p)/(p+6)≥c_0(1+p)^3 for some c_0>0, by positivity of every coefficient of P. The relative error in the sixth-order residual is therefore O((1+p)^2/k²). The negative prefactor of the original tail gives the stated sign uniformly, including exponents near zero (strictly above zero).

## Derivative budget

Let h=1/(j+1/2). The branch integral after division by αh is F_p(h), which is even in h by the [exact moving-switch reflection](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md). Uniformly for |h|≤1/k, p≤k, its sixth derivative is O((1+p)^6). Indeed write each integral on a fixed unit interval by using its analytic moving endpoint as an affine change of the integration variable. The remaining weight is exp(−(p+2)log(1+h w(h,v))); its absolute value is bounded on this range, and each derivative up to order six costs at most a factor O(1+p). The normalized branch costs and the endpoint have bounded derivatives. Taylor through degree five thus gives remainder O((1+p)^6 h^6). Also [h^(2i)]F_p=O((1+p)^(2i)) for i=0,1,2.

The per-cell normalized contribution equals (j+1/2)^(−p−3) F_p(h). Summing Taylor remainders costs O((1+p)^6 k^(−p−8)/(p+8)), by bounding the decreasing sum by its integral plus its first term and using p≤k. For the retained three monomials apply midpoint Euler–Maclaurin respectively through B_4, B_2 and B_0. For a monomial x^(−a), stopping before B_(2r) costs O((a)_(2r−1) k^(−a−2r+1)): apply the formula through B_(2r) and bound both that term and the absolute integral of the 2r-th derivative. Put a=p+3,p+5,p+7 and r=3,2,1 respectively. Including their Taylor coefficients, each discarded piece is O((1+p)^5 k^(−p−8)). This proves the claimed uniform estimate without assuming convergence of the asymptotic series.

The factor (p/k)^2 also explains why a fixed-order ledger is not automatically informative at the [growing-weight phase scale](https://github.com/eliottcassidy2000/math/blob/0e05b7a1684480452c1287d935b43891898b0df9/research/lagrange-gilbreath-tangent-reflection-all-orders.md). This is a Gaussian-model result, with no prime-array implication.
