# Fair Pascal pair extremes under a Walsh partner contrast

**Proved for one fair dyadic endpoint.** The simultaneous [Gaussian–Gumbel law](https://github.com/eliottcassidy2000/math/blob/a0de3a4caf75cc264c4766b004204867c7aaa283/research/gilbreath-fair-pascal-one-edit-gaussian-gumbel.md) separates the common signed count from the centered maximum. A finer comparison asks what happens when two optimizers share all scores but the second receives a small *named partner contrast*. At the Gumbel scale, the two outcomes are in general neither equal nor independent.

Let n=2^k and use normalized Walsh coefficients W_I with characters 2x_i−1 and their products, formed from the fair output signs. For each pair i<j put H_ij=−(W_i+W_j+W_ij)/sqrt(3), D_ij=(W_i−W_j)/sqrt(2). With M=binom(k,2), take b satisfying M Pr(Z>b)=1 for a standard normal Z. For a fixed real t let

    V_t = max_(i<j) { b(H_ij−b) + t D_ij }.

For any fixed finite real list t_1,...,t_l and cutoffs x_1,...,x_l,

    Pr(V_(t_a) <= x_a for every a)
       -> exp( − E max_a exp(t_a Z−x_a) ).

The limiting vector is independent of W_empty, the standardized unedited signed count. In particular V_t has a standard Gumbel limit shifted by t²/2. Between t=0 and t ≠0, write h=(y−x)/|t|. Their joint CDF exponent is explicitly

    exp(−x) Phi(h) + exp(−y+t²/2) Phi(|t|−h).

Here “exponent” means the positive quantity preceded by a minus sign in the exponential CDF. The perturbation is a diagnostic of the same optimization state, not a second raw edit.

## Proof

As in the pinned Gaussian–Gumbel proof, Bentkus's convex-set comparison transfers the degree-at-most-2 Walsh vector to independent normal coordinates with error O((1+k+M)^(7/4)/sqrt(n)). All joint CDF inequalities above, and an additional upper bound on W_empty, are linear in that vector, so they form exactly one convex polyhedron. In the Gaussian comparison H and D for one pair are independent standard normals because their Walsh coefficient vectors are unit and orthogonal. The zero mode is independent.

For an edge with mark D=z, write m(z)=min_a (x_a−t_a z). The paired exceedance condition is H>b+m(z)/b. First count only marks with |z|<=L. The normal tail ratio, uniformly for bounded m, gives expected count tending to E[1_(|Z|<=L) exp(−m(Z))]. Disjoint edges have disjoint Gaussian variable sets. For overlapping edges, bounded marks force both original scores above b−C_L/b, irrespective of how their marks correlate. Their score correlation is 1/3. The bivariate density bound from the pinned proof gives total joint probability O_L((log k)^(-1/4)); the product-of-means term is O_L(k^-1). The [local-dependence Poisson bound](https://doi.org/10.1214/aop/1176991491) therefore gives the limiting probability of no bounded-mark exceedances.

To remove the truncation, use the union bound over the finite list of tilts. For one tilt t, normalize score H+tD/b by its standard deviation sqrt(1+t²/b²), obtaining a standard normal W. The threshold is b+(x−t²/2+o(1))/b, so its expected number of exceedances tends to exp(−x+t²/2). Conditional on exceeding, W/b tends in probability to 1, by the normal tail ratio. The conditional mark is (t/b)/sqrt(1+t²/b²) times W plus an independent normal with variance tending to 1. Thus its conditional distribution tends to N(t,1), and the expected number of discarded exceedances tends to exp(−x+t²/2) Pr(|N(t,1)|>L). This vanishes as L grows. The limiting probability of no exceedances is the formula, and splitting the normal integral at h gives the explicit pair expression. This transfer requires full named Walsh control, not fair frequencies in short raw gap blocks.

For the unperturbed signed extremes and their absolute-value limit see the pinned simultaneous result; they are not asserted as new here. The present law is a fixed-endpoint fair model, not an arithmetic claim about prime gaps.
