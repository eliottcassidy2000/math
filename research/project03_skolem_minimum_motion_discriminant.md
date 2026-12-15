# Project 03: minimum root motion controls the discriminant exponent

**Exact conductor identity for the marked original root action.** This extends the [no-transposition branch](https://github.com/eliottcassidy2000/math/blob/c044c46945afd9ad9dfcd43fcecb7989c46b0314/research/project03_skolem_transposition_free_discriminant_budget.md) and uses the full-root hypothesis identified in the [source audit](https://github.com/eliottcassidy2000/math/blob/c750646fb390a5ff7a944b6387711e930ff37225/research/project03_skolem_split_order_discriminant_bound.md). Let K be the splitting field of a monic square-free g over Z, d its degree, X its marked root set, and let A_X be the etale Q-algebra product of the one-root fields from the irreducible factors. Write H_i for a nontrivial lower-numbered ramification subgroup at p and w_i=1/[H_0:H_i] for its conductor weight.

For h acting on X write m_X(h) for the number of original roots moved. Then the **exact** local ratio for ramified p is

    d v_p(disc A_X) / v_p(disc K)
      = [Σ_i (w_i/|H_i|) Σ_(h∈H_i, h≠1) m_X(h)]
        / [Σ_i w_i (1−1/|H_i|)].

This is a weighted mean of the actual nonidentity motion, with a separate weight for each level in which a group occurs. Indeed Burnside gives
`|X|−#(H_i orbits on X)= (1/|H_i|) Σ_(h∈H_i) m_X(h)`.
The codimension on the regular representation is d(1−1/|H_i|). Substitution into the Artin conductor–discriminant formula gives the ratio. The field-product order defect is separate:
`v_p(disc g)=v_p(disc A_X)+2v_p([O_(A_X):Z[X]/g])`.
The conductor formula is also used in [Fiorilli–Jouve, section 4](https://arxiv.org/pdf/2001.05428).

If every nonidentity element in inertia moves at least μ_p roots, then `v_p(disc K) ≤ (d/μ_p) v_p(disc g)`. This needs only inertia, which contains all later groups. Equality requires both a p-unit order index and motion exactly μ_p for each nontrivial element at each contributing level. In particular, use the global minimum motion μ when inertia is unknown. Identity action throughout gives v_p(disc K)=0. Minimum motion 2 recovers the full-root bound; no transpositions gives μ≥3, and no 2- or 3-cycles gives μ≥4 (a permutation of support 3 is a 3-cycle). Mere absence from sampled Frobenius classes does not verify such a claim.

**Examples.** An irreducible polynomial whose Galois action is regular has constant motion d, so the ratio is d at every ramified prime. For `g=Φ_5=X^4+X^3+X^2+X+1`, d=µ=4 and both discriminant valuations at 5 equal 3: inertia is tame of order four, there is one orbit, and the monic basis is maximal there (translate by 1 to get Eisenstein). The no-transposition bound would give the weaker factor 4/3. This is about support loss on the original arithmetic roots, not about a tournament Galois group or a solution of absolute shtuka.

**Reusable test.** In a group-equivariant observation model, count how many original marks an element moves *before* taking the quotient. Orbit count loses this address information but retains its group average by Burnside. The size of the marked support, not merely the group order or an all-return scalar, is the right input to this discriminant comparison.
