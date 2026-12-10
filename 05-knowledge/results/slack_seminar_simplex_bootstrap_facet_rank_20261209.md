# Exact seed threshold to fill a simplex by local completion

This gives a higher-dimensional companion to [Euler's free-lattice triangular completion bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796860752109029?thread_ts=1796855245.499679). For dimension d≥2, the rule completes the missing point of any translate of {0,e₁,…,e_d} when its other d points are known. Write T_h={u∈Z_≥0^d:Σu_i≤h}. The exact number of seeds *inside T_h* needed to fill T_h is

`binom(h+d−1,d−1)`.

In fact the same lower bound holds if seeds are allowed anywhere in the free lattice. The optimum is one whole coordinate facet of T_h. The proof is valid over every field. It does not classify the maximum closure of arbitrary seeds in d≥3.

## Lower bound: a facet-sized rank

Assign lattice point u the Laurent monomial X^u in the quotient field obtained by substituting X_d=−(1+X₁+⋯+X_(d−1)). The substitution of negative powers is valid in the rational function field as well. Every translated stencil gives a linear dependence with all d+1 coefficients nonzero, since X^u(1+ΣX_i)=0. Consequently completion never enlarges the linear span of the seed images. But on the coordinate facet u_d=0 the images are precisely the distinct monomials of total degree ≤h in d−1 independent indeterminates. They are linearly independent of count binom(h+d−1,d−1). Any seed set that fills the simplex must already have at least that rank.

## Upper bound: propagate facet layers

Starting from the facet u_d=0, any target u with u_d≥1 belongs to the stencil translated by u−e_d. Its other d points all lie in the immediately prior layer and in T_h: the shifts e_i for i<d preserve total degree relative to u, while the base point lowers it. Fill in increasing u_d.

In dimension two, h+1 seeds on a row fill (h+1)(h+2)/2 points. In dimension three, the initial triangle has (h+1)(h+2)/2 seeds and fills (h+1)(h+2)(h+3)/6 points. The triangle-to-tetrahedron transition therefore changes the minimal information from a row to a face, not just the total size of the finished array. Periodic quotient relations can lower this rank; the claim is confined to the free lattice.


## Exact arbitrary-seed closure size via the optimal shadow

There is also an exact answer for arbitrary s seeds, not merely for filling an entire simplex. Let F_d(b) be the smallest size of B+{0,e₁,…,e_d} among b-point lattice sets (F_d(0)=0). This is the [known exact Macaulay shadow count](slack_seminar_simplex_probe_exact_multidimensional_boundary_20261209.md). The largest closure size is

`s + max{b≥0 : F_d(b)−b≤s}`

(for d≥2, so the maximum is finite). Here closure is under d-of-(d+1) completion in the free lattice.

**Upper bound.** Take the seeds and any first b distinct additions in an actual completion order. Each addition uses a fully contained translated stencil in the resulting set Y. Two additions cannot use the same stencil: after its first use, all its points are permanently present. Let B be the b distinct translation origins used. Thus B+Σ_d⊂Y and F_d(b)≤|Y|=s+b. This argument also rules out infinite closure, since the minimum boundary tends to infinity for d≥2.

**Lower bound.** For b attaining the inequality, choose a minimizing B, and extend B+Σ_d to any set Y of size s+b. Leave exactly the b points a+e_d (a∈B) unseeded. Every unseeded point is then produced in increasing last-coordinate order: its qualifying stencil is a+Σ_d, and all d other points are at a strictly smaller last coordinate and in Y. Thus the s remaining points fill Y. The construction uses the same one-direction layer order even when the target is not a simplex. This is an exact duality between the static locality cost and the dynamic information threshold, not just a shared asymptotic.

In d=2 this immediately gives the triangular closure bound; in higher dimensions it gives the exact binomial-shadow staircase beyond the facet case. The free-lattice claim intentionally does not transfer to a quotient: a periodic cycle can invalidate the layer ordering and change F_d.
