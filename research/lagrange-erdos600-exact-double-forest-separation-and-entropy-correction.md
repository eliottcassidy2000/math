# Equal-size retirement cores separate by rooted-forest counts

Use [Shannon's pointwise Laplacian dominance](https://github.com/eliottcassidy2000/math/blob/4ead7ddf42a56a5f5f2cda96dba2005ef51c128e/research/shannon-erdos600-exact-double-laplacian-dominance.md) on the exact-double sparse ternary host. Let G be the square-minus-cell type padded to dimension d, H the 16-cell cubic type with the same final dimension, and N=2^(d+1) their common size. Neither result below addresses unrestricted Erdős #600.

1. In the rooted spanning-forest model, giving each component weight t>0, H has a stochastically larger root count, at every dimension and every t. For a fixed θ>0 and t=θd, the difference between their expected root counts is
```
  E_H K − E_G K = [3θ/(2(1+θ)^2) + O(1/d)] N/d.
```
Despite the vanishing difference per vertex, a single observation of the root count distinguishes these two laws with error exp(−Ω(N/d²)).
2. The tree advantage has the expansion
```
  (1/N) log(τ(G)/τ(H)) = 3/(2d) − 1/(2d²) + 3/(2d³) + O(d⁻⁴).
```

## Root count and its concentration

For a graph Laplacian L with eigenvalues λ_i, the forest generating function is det(L+tI). Indeed, apply Cauchy–Binet to the incidence columns together with the columns of sqrt(t)I. A nonzero square minor must choose a forest and one vertex column in every component, has determinant of absolute value t^(number of components/2), and corresponds to one choice of roots. The root-count probability generating function at fugacity t is therefore det(L+tzI)/det(L+tI). It is the distribution of a sum of independent Bernoulli variables with parameters t/(t+λ_i).

Share a uniform random variable for each corresponding eigenvalue. The ordered domination λ_i(G)≥λ_i(H) then gives root count of G at most root count of H in this coupling. This is a statement about the number of roots, not a coupling of individual trees or rooted edges.

For the mean, let a_i,b_i be the equal-size 16-eigenvalue rows in Shannon's note, m=d−3 and J∼Bin(m,1/2). The difference per vertex is 1/16 times the sum over i of the expected difference of the parameters at 2J+b_i and 2J+a_i. On the central event |2J−m|≤m/2,
```
  t/(t+2J+b_i) − t/(t+2J+a_i)
   = ∫_(b_i)^(a_i) t/(t+2J+u)^2 du.
```
Expand around mean 2J=m; the linear centered term has zero expectation on this symmetric central range, and the quadratic remainder is O(d⁻²) uniformly for fixed θ. The tail is exponentially small. Since Σ(a_i−b_i)=24, the expectation gives the coefficient above. Hoeffding's inequality on each independent Bernoulli sum now gives the stated error bound using the midpoint of the two means as a decision threshold. Thus the rooted-forest laws are almost disjoint by a scalar observer, even though the per-vertex difference tends to zero.

## Tree entropy through cubic order

Set Z=2J−m, and define Δ_r=Σ_i[(a_i−3)^r−(b_i−3)^r]. In particular Δ₁=24, Δ₂=64, Δ₃=360. These can be recovered without ordering eigenvalues: the raw power-sum differences of orders 1, 2, 3 from the core characteristic factors are 24, 208, 1584, then translate all roots by −3. The central-event entropy difference is 1/16 times the expectation of
```
  Σ_i ∫_(b_i−3)^(a_i−3) (d+Z+u)^−1 du.
```
The excluded binomial tail, treating the shared zero eigenvalue separately, contributes exponentially little. Expand the reciprocal on the central event. The centered moments used are E Z=E Z³=0, E Z²=m and E Z⁴=3m²−2m. Taylor terms of degree six or higher contribute O(d⁻⁴): the degree-six moment is O(d³), and expanding to degree six leaves expected absolute seventh-order remainder O(d^(-9/2)). Keeping only contributions through d⁻³, the unnormalized sum is
```
  Δ₁/d − Δ₂/(2d²) + (mΔ₁+Δ₃/3)/d³
       − (3mΔ₂/2)/d⁴ + (3m²Δ₁)/d⁵ + O(d⁻⁴)
    = 24/d − 8/d² + 24/d³ + O(d⁻⁴).
```
Divide by 16 for the claimed per-vertex correction.

The [Petersen marked-port summary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) distinguishes a marked connection from a degree statistic. In this setting the scalar forest count happens to be decisive after padding because it averages the entire Laplacian response; it does not recover which port or which edge contributes.
