# Triangle-flip signals share an edge, but also hide dependence at a shared vertex

The [single-triangle limit](hardy_triangle_flip_vandermonde_limit_20261211.md) has a joint form for any fixed finite list of marked cyclic triangles in one random tournament. Form every move from the **same original tournament**, not sequentially. Normalize the Hamilton-count change by N^(5/2)/μ. The joint limit can be generated with two independent standard normals U_i,V_i at each marked vertex i. In particular:

* Disjoint triangles have independent limiting changes.
* Two distinct triangles sharing an edge have correlation exactly 1/3.
* Two triangles sharing exactly one vertex have covariance zero **but are not independent**. The covariance of the squares of their limiting changes is 135168, in this normalization.

The result describes local dependence of a score-preserving move family. It does not say the unconditioned tournament process is Gaussian or that successive moves give independent errors.

## Finite joint form

For each triangle I with skew orientation τ_I, let c be its third vertex when a,b are specified. The joint limit on I is
```
Z_I = −4 Σ_(a,b∈I, a≠b) τ_ab [U_a V_b + U_a(U_c²−1)].
```
This is the preceding Vandermonde expression in a label-free convention. To obtain the joint form, use the same exterior vertex set (remove the entire fixed marked set) for every triangle. In the leading Fourier families, learning one of the finitely many extra marked vertices in an exterior role removes an O(1/N) fraction of squared mass by counting supports; conditioning on the finitely many additional marked arcs changes that bound by only a fixed factor. Thus the leading families are the same with a common exterior. The incident signs give independent U_i limits. The outside-edge CLT for V_i conditional on all incident signs applies jointly to any fixed number of i, since its conditional covariance tends to I and maximal coefficients vanish. A finite number of negligible errors remains negligible jointly.

## Edge and vertex overlaps

Each marginal variance is 288. Two triangles sharing vertices a,b have the same τ_ab, because they are read in the same original tournament. Conditional on U_a,U_b,V_a,V_b their other variables are independent. The conditional mean of Z_I/(-4) is
```
τ_ab [U_a V_b − U_b V_a + (U_a−U_b)(1+U_a U_b)].
```
The bilinear and cubic/linear pieces are uncorrelated, with variances 2 and 4. The covariance of the full changes is therefore 16·6=96, yielding correlation 1/3.

For an overlap at just one vertex, set u=U_a and v=V_a. Conditional means are zero. The conditional variance of Z_I/(-4) is
```
K(u,v) = 2u⁴ + 2u² + 2v² + 8 + 4v(1−u²).
```
For example, orient a→b→c→a. The Gaussian bilinear part has conditional variance 2u²+2v²+2; the U-only part has conditional variance 2u⁴+6; their conditional covariance is 2v(1−u²). Reversing the orientation changes the sign of the whole expression and not this variance. The two triangles are independent conditional on u,v, so their squared changes have covariance 16² Var K. Using independent standard normals, Var K=488+8+32=528: the first term is the variance of 2u⁴+2u², the second of 2v², and the third of 4v(1−u²). These terms are pairwise uncorrelated. This proves the stated strictly positive covariance. It is a covariance of the **limiting** squares; no finite-N fourth-moment convergence is required here.
