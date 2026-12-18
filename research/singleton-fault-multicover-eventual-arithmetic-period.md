# Eventual periodicity of all fault budgets for a singleton verifier

The [exact adaptive and fixed multicover budgets](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/research/singleton-target-adaptive-multicover-errors-erasures.md) reduce arbitrary lie budgets to B(k): the minimum number of probes, with repeats, that hit every rival failure support at least k times. For any finite family of nonempty failure supports, B(k) is eventually affine on finitely many residue classes, with a slope given by a single fractional optimization.

Let τ be the fractional hitting number, i.e. minimize Σ_i x_i with x_i≥0 and Σ_(i∈F)x_i≥1 for each failure support F. Choose a rational optimal vertex x and let q clear all its denominators. At depth q the vector qx is an integer cover of cost qτ, so B(q)=qτ. For every k the real relaxation gives B(k)≥kτ; adding qx to an integral optimum gives B(k+q)≤B(k)+qτ. Consequently q[B(k)−kτ] is a nonnegative integer and nonincreasing in k along each residue class modulo q. It stabilizes on every class. In particular
```
B(k+q)=B(k)+qτ    for all sufficiently large k.
```
A priori B(k)−kτ is bounded by the number of predicates, simply by rounding up kx coordinatewise. The argument does not give a uniform stabilization time from the number of strict drops alone. If the fractional optimum has integral coordinates, q=1 and B(k)=kτ from the start, by repeating that optimum.

With t lies and e flagged erasures this gives, at fixed e and sufficiently large t, exact periods
```
adaptive(t+q,e)−adaptive(t,e) = q(τ+1);
fixed(t+q,e)−fixed(t,e)       = 2qτ.
```
Thus the asymptotic adaptive/fixed size ratio is (τ+1)/(2τ). In the [Rule 30 repair certificate](https://github.com/eliottcassidy2000/math/blob/da2102a694c8d3105f9530b76f09bcac36559e00/research/rule30-unique-offgrid-repair-certificate-seven-plus-triangle.md), seven mandatory tests and three half-weight triangle vertices give τ=17/2, q=2, hence the limiting ratio 19/34. This is the verification hierarchy for a single proposed repair, not fixed or adaptive decoding of all Rule 30 phases.
