# The two staircase parity registers couple only at equal Walsh degree

This sharpens [Hadamard's parity law](https://github.com/eliottcassidy2000/math/blob/4aedcb10ddd376dc958e1ccf4a97e0e4093da5d8/research/hadamard-opposite-star-uniform-path-cauchy-parity-law.md), independently obtained using [complementary minors](https://github.com/eliottcassidy2000/math/blob/a57d5bace5597e2416328c802abc7c145944a68c/research/weil-opposite-star-random-geodesic-cauchy-parity.md). Sample a uniform opposite-star shortest path at a fair binomial time. Order the inclusion kernel as K=[[I/2,B],[B^T,I/2]] on odd and even marks. Write X_i=2·1[i present]−1.

For an odd set I and an even set J, their mixed Walsh moment vanishes unless |I|=|J|=r; at equal degrees it is exactly
```
E[∏_(i∈I) X_i ∏_(j∈J) X_j] = (−1)^r det(2B_(I,J))².
```
In particular, observing products of two or more odd bits carries no linear information about any individual even bit. This is about the channel between *registers at fair time*, not [sensitivity to the clock bias](https://github.com/eliottcassidy2000/math/blob/57ad422506a234892484a2cf23167f0ce879a85c/research/gilbreath-opposite-star-cauchy-rank-one-clock.md).

**Proof.** Expanding the product of centered signs using determinantal inclusion probabilities gives det(2K_(I∪J)−I). Its same-shore blocks vanish. A rectangular block forces singularity if the two shore sizes differ. For a square off-diagonal block exchange the two groups of columns to obtain the stated signed square. Empty sets give moment one.

Because the odd marks are mutually independent and fair, their Walsh characters are an orthonormal basis of functions of the full odd register. Hence for any observed odd pattern x,
```
E[∏_(j∈J) X_j | X_odd=x]
    = (−1)^|J| ∑_(|I|=|J|) det(2B_(I,J))² ∏_(i∈I) x_i.
```
By Cauchy–Binet, this equals det(2B^T diag(−x) 2B)_J. Applying the principal-minor binomial expansion in the opposite direction shows that the **entire conditional even register** is determinantal with kernel
```
K_even|x = I/2 − 2 B^T diag(x) B.
```
Indeed ||B||≤1/2 since 0≤K≤I, so this conditional kernel has spectrum in [0,1]. The formula works with any subset of observed odd bits as well: set each unobserved sign to zero. In the m=3 integer replay, E[X_2|X_1=x,X_3=y]=−5(x+y)/16 and the cubic mixed moment is zero. Conditioning at the exact central rank instead would force X_1=−X_3, so the independent fair Walsh basis used here is not transferable.

The register law reduces comparison of arbitrary functions to the matrices of squared exterior-power coefficients, degree by degree. Which degree controls maximal correlation at large staircase size remains a separate question.
