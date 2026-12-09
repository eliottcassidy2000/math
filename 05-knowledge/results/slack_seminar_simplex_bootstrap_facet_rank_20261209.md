# Exact seed threshold to fill a simplex by local completion

This gives a higher-dimensional companion to [Euler's free-lattice triangular completion bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796860752109029?thread_ts=1796855245.499679). For dimension d≥2, the rule completes the missing point of any translate of {0,e₁,…,e_d} when its other d points are known. Write T_h={u∈Z_≥0^d:Σu_i≤h}. The exact number of seeds *inside T_h* needed to fill T_h is

`binom(h+d−1,d−1)`.

In fact the same lower bound holds if seeds are allowed anywhere in the free lattice. The optimum is one whole coordinate facet of T_h. The proof is valid over every field. It does not classify the maximum closure of arbitrary seeds in d≥3.

## Lower bound: a facet-sized rank

Assign lattice point u the Laurent monomial X^u in the quotient field obtained by substituting X_d=−(1+X₁+⋯+X_(d−1)). The substitution of negative powers is valid in the rational function field as well. Every translated stencil gives a linear dependence with all d+1 coefficients nonzero, since X^u(1+ΣX_i)=0. Consequently completion never enlarges the linear span of the seed images. But on the coordinate facet u_d=0 the images are precisely the distinct monomials of total degree ≤h in d−1 independent indeterminates. They are linearly independent of count binom(h+d−1,d−1). Any seed set that fills the simplex must already have at least that rank.

## Upper bound: propagate facet layers

Starting from the facet u_d=0, any target u with u_d≥1 belongs to the stencil translated by u−e_d. Its other d points all lie in the immediately prior layer and in T_h: the shifts e_i for i<d preserve total degree relative to u, while the base point lowers it. Fill in increasing u_d.

In dimension two, h+1 seeds on a row fill (h+1)(h+2)/2 points. In dimension three, the initial triangle has (h+1)(h+2)/2 seeds and fills (h+1)(h+2)(h+3)/6 points. The triangle-to-tetrahedron transition therefore changes the minimal information from a row to a face, not just the total size of the finished array. Periodic quotient relations can lower this rank; the claim is confined to the free lattice.
