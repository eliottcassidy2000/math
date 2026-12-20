# Marked finite escapes repel additional exits by an exact power

Take n+1 fixed active names A and the normalized n-separator reciprocal projection law. Mark m<n distinct inactive sites F all beyond radius R, conditioning only on their inclusion. Set k=n−m and z_f=R/f. For 1≤p≤k, the probability of at least p **additional** sites beyond R has order
```
R^{−p(2m+p+2)}.
```
Uniformly for the marked tuples, there is an explicit leading constant depending on z=(z_f) below. Conditional on p additional sites, their unordered inverse coordinates have limiting symmetric density proportional to
```
V(y)^2 product_i [ y_i² product_f (y_i−z_f)² ],       |y_i|≤1.
```
For the density statement take any sequence of tuples for which z converges; repeated limiting marks and z_f=0 are allowed. Thus one additional exit after m marked ones costs R^{−(2m+3)}, not the unconditioned R^−3. The formula connects [finite marked escape transport](https://github.com/eliottcassidy2000/math/blob/caf52755998d06ed0f2f42fd9717eb8c20da6539/research/nemenyi-staircase-finite-escape-moment-horizon.md) to the [unmarked joint tail](https://github.com/eliottcassidy2000/math/blob/6c2204679e83be07278488c101edd97d6e650d11/research/cauchy-staircase-reciprocal-far-seam-repulsion.md).

## Conditional kernel and constant

Let P(x)=∏_{a∈A}(x−a), Q(x)=∏_{f∈F}(1−x/f). A basis of the remaining projection space, indexed by l=0,…,k−1, has values
```
b_l(j) = sqrt(C) Q(j) j^l/P(j)
```
on the odd lattice, including zeros at the marks. Indeed the partial fraction coefficient at a is Q(a)a^l/P'(a). These active vectors have zero sum by the degree bound and vanish against the marked reciprocal columns. Their independent count k gives the whole conditional space by the projection Palm rule. The reciprocal isometry gives Gram matrix G(R) with entries sum_A Q(a)² a^(l+h)/P'(a)². It tends uniformly to the positive definite G obtained by replacing Q(a) by 1.

Write G_d for the leading d×d submatrix of G, det G_0=1. Define H_p(z) by
```
H_uv(z) = (1/2) ∫_{−1}^1 y^(u+v) product_f (y−z_f)² dy,    1≤u,v≤p.
```
Then the leading probability is
```
R^{−p(2m+p+2)} C^p det(G_{k−p}) det(H_p(z))/det(G_k),
```
with relative error tending to zero uniformly. This constant remains strictly positive and bounded away from zero on the entire compact marked parameter cube.

## Proof of the scaling

For |j|>R use y=R/j and expand the fixed denominator P(j). In descending basis order l=k−u the value is
```
b_{k−u}(j)
 = sqrt(C) R^{−(m+u+1)} y^{u+1} product_f(y−z_f) (1+O_A(R^−1)).
```
The multiplicative remainder from P is uniform, even at zeros, since it comes only from the fixed denominator. On the odd lattice the sum over j divided by R becomes (1/2)dy/y² under this inversion. For each indicated polynomial product the sum converges uniformly in z: substitute t=j/R on the two exterior rays, use the ordinary mesh Riemann sums on compact truncations, and dominate the tails by an integrable uniform power. Therefore the far Gram entries, in descending basis order, are asymptotic in the additive sense after dividing by their natural powers to C H_uv(z). The diagonal factors in that Gram scaling are R^{−(m+u+1/2)}.

The pth factorial moment is the sum of pth principal minors of the far Gram conjugated by the inverse square root of G(R). Cauchy–Binet in the original basis shows only the first p descending indices on both sides contribute at leading order: every other index choice loses at least one power of R. The leading inverse-Gram minor is det G_{k−p}/det G_k by the complementary-minor identity. Summing twice the scale exponents for u=1,…,p gives p(2m+p+2). The next factorial moment is smaller by R^{−(2m+2p+3)}, so exactly p and at least p have the same leading law. The same wedge expansion before summing leaves the square of the determinant of y_i^(u+1) times the squared marked factors. The reciprocal Jacobian removes one y_i², giving the displayed density. Compactness and positivity of the moment matrices justify uniform normalization; collisions of limiting marks cause no singular denominators. This is a finite conditioned cofactor law, not a prime-spacing assertion.
