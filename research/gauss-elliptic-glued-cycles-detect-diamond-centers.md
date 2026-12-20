# Glued comparison cycles distinguish the middle interval at every order

[Euler's glued-cycle identity](https://github.com/eliottcassidy2000/math/blob/55d4cb0e281c12c7ec4baa2cd142a290c7de4246/research/euler-elliptic-distance-cycle-trace-law.md) measures the variance of a rooted quadratic form. On the interval/corner code this variance is strictly positive at every order. There is an all-size proof.

Take the uniform sign word Y from the 6m cyclic intervals of lengths m−1,m,m+1 on a 2m-cycle (m≥2), with ±1 on each coordinate and unit weights. Write M=E YY^T and A for the antipodal shift. Rotation implies M commutes with A. Set M_± to be its restrictions to the symmetric and antisymmetric subspaces of A. For a length-m word U, AU=−U. For a shorter interval V, its symmetric part is supported on one antipodal pair, has squared norm 2, and its antisymmetric part is (U+U')/2 where U,U' are the two length-m extensions. The longer intervals follow by complement. The symmetric parts are uniformly distributed over the m pair axes when present, hence M_+=λI with λ=4/(3m).

By rotation all length-m words have one value of Y^T M^k Y, and by rotation and complement all other words have another. Put Δ_k=middle value minus other value and w=U−U'. Since the two middle extensions have equal energies, the parallelogram identity yields

    Δ_k = (w^T M_-^k w)/4 − 2 λ^k.

Here w is supported on one antipodal pair, with entries ±2 and squared norm 8. Its spectral mean is (w^T M_- w)/8 = 1−M_{j,j+m}=2−λ: indeed the two coordinates have the same sign with probability 2/(3m). Jensen on the spectral measure of w now gives

    Δ_k ≥ 2[(2−λ)^k−λ^k] > 0   (k≥1).

Thus every rooted closed comparison cycle of length k+1 distinguishes the middle-length class in conditional expectation; it does not distinguish the two outer lengths. Two cycles of lengths a,b sharing exactly their root have joint centered moment minus the product of their two centered moments

    (−1/2)^(a+b) (2/9) Δ_(a−1) Δ_(b−1).

Each separate path contraction gives the corresponding rooted quadratic form; the root has probability 1/3 of being a middle interval, so their covariance is the displayed product times 2/9. This also handles unequal loop lengths. On the 20-cycle, Δ_1=52/15 and Δ_2=392/15; the latter may be checked by multiplying the 20-by-20 covariance from the 60 explicit interval words twice. Two triangles therefore have excess 2401/10125. This is unit-weight; multiplying every bit weight by 3 multiplies the triangle-pair excess by 3^6.

By the [signed sector isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) the result transfers to the elliptic corner, identifying the same twenty diamond-center words. The statistic separates root types inside a sector, not the two sectors or their native arithmetic moves.
