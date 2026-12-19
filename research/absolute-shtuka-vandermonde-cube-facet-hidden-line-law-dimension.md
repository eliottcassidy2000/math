# The top Vandermonde cube facet has an explicit hidden space

The [first-layer gap](https://github.com/eliottcassidy2000/math/blob/620a2743542531c03dc58aa0b480bdd70ad6d0d7/research/absolute-shtuka-vandermonde-cube-facet-sharp-nonline-layer-gap.md) shows that every optimizing law on the top facet is supported on complete coordinate lines. Such a law is not generally fixed by the prime reports and the equal missing masses.

On the k-ary cube X with m coordinates, write w_i(x_{−i}) for the probability of the line in direction i through x. The equal marginal equation is exactly
```
Σ_i w_i(x_{−i}) = k / k^m     for all x,
```
with nonnegative line weights. Summing over x counts each line k times and forces total probability one. The prime report at i is D times one minus the total probability in direction i, with D=binom(k,2). So reports identify exactly the m direction totals.

Split real functions on each coordinate into constants and mean-zero functions. The resulting tensor summands are indexed by support J⊆{1,…,m}; their dimensions are (k−1)^|J|. In the J summand, only directions i outside J have a component, since w_i does not depend on its own coordinate. Line-law perturbations in this summand therefore satisfy one vector sum-zero relation among m−|J| copies. For the full support J there are no copies. The affine dimension of the uniform-marginal facet law space is
```
Σ_(J proper) (m−|J|−1)(k−1)^|J|
 = m k^(m−1) − k^m + (k−1)^m.
```
The constant positive line law is an interior witness in that affine space. At fixed strictly positive direction totals the dimension drops by m−1 (remove J empty), because setting w_i constant within each direction gives an interior witness. The explicit undetectable mechanism for nonempty J is to add the same zero-mean J-interaction to one transverse direction and subtract it from another. No prime valuation or one-point marginal changes.

For m=2, fixing direction totals determines the entire line law. For m=3, exactly 3(k−1) independent degrees survive the prime reports and the vertex marginals. The next extra reads can therefore be restricted to the relevant tensor components, rather than reopening the whole distribution. This is a classification of the marked minimal CRT cube's top facet only.
