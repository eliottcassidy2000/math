# Universal occupancy moments in the periodic Gilbreath zero buckets

In the [periodic-defect bucket model](https://github.com/eliottcassidy2000/math/blob/7b0ea4a6c94be676545b38544ba3fb9dfda6fa3a/research/gilbreath-two-periodic-defects-exact-and-analytic.md), fix a sign word of nonzero drift over a prime field of size q. With the initial slope eliminated, each nonexceptional phase j gives one line k_j(x)=u_j x+v_j; the q−1 slopes u_j are distinct, being negative reciprocals of the distinct nonzero phase drifts.  let n_(x,k) be the number of nonexceptional zero phases at seed x and block k; include all seeds here, even a seed whose exceptional phase happens to vanish. Then
```
Σ_(x,k) n_(x,k) = q(q−1),
Σ_(x,k) binom(n_(x,k),2) = binom(q−1,2).
```
The first identity counts one zero per nonexceptional phase and seed. The second uses distinct slopes: each two phase lines cross at exactly one seed, hence share one block exactly once. Consequently the exact empirical variance over the q² normalized cells is (q−1)²/q²: indeed E[n²]=2(q−1)²/q² and E[n]=(q−1)/q, so subtracting the squared mean gives (q−1)²/q². The latter is the variance. This scalar value is not the clean-interval statistic. More concretely, the collision cells have at most binom(q−1,2) unordered phase pairs total, whatever the defects; *where* those collisions occur determines the empty run.

For three phases, sharing a zero block is precisely collinearity of their points (u_j,v_j) in the dual seed plot. Thus higher factorial moments read exactly line incidences among the phase records; phase-resolved gap lengths need more than those moments. For any ℓ≥2, one can equivalently count all ℓ-element subsets of phase points lying on a nonvertical line. Vertical lines cannot contain two points because the u_j are distinct. This yields an exact bridge between the residue ceiling and affine-plane incidence without assuming random seeds or prime signs.

The original bucket algorithm, its scalar cost, and the conditional scope of the prime model are unchanged.
