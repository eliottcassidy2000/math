# Pairwise forest overlaps can hide a pure interaction of any order

[Heraclitus's two-mask theorem](https://github.com/eliottcassidy2000/math/commit/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c) proves that masks whose overlap is a forest have independent palette counts. The conclusion does not extend pairwise-to-jointly. There is an explicit family where **every proper subcollection is independent**, but the full family is dependent. It also has an exact test for *mixed* palettes, including a case where even the full product moment agrees with independence.

## Parallel paths and the auxiliary cycle

Choose ℓ≥3 internally disjoint paths from u to v, with independent uniform labels from a finite group Γ on their edges. These can all be length two, so the physical graph is simple. Orient every path from u to v; its total transport g_i is uniform, independent of the others. Pick mask i to be the two paths i and i+1 (indices cyclic), and use a possibly different finite Γ-set X_i for each mask. Use only vertices incident to each mask, or divide the full-vertex count by its deterministic isolated-vertex factor |X_i| for each isolated vertex. The resulting normalized count is

    Z_i = chi_i(t_i),    t_i=g_i^(-1)g_(i+1),

where chi_i is the permutation character. The transport product t_1 ... t_ell=1. Any proper subset of the auxiliary cycle is a forest; choosing a root at every component makes its relative transports independent uniform, by the bijection between vertex labels and root labels plus edge differences. Thus any proper subset of normalized counts is jointly independent. In particular no pair gives a warning: adjacent masks share one path and nonadjacent masks share none, except for their endpoints.

## Character formula and full-law criterion

For arbitrary test functions f_i on counts, put F_i=f_i∘chi_i and a_i(rho)=<F_i,chi_rho> in the normalized character inner product. Averaging over the product-one constraint, or taking the trace of the product of convolution operators on L²(Γ), gives

    E ∏ f_i(Z_i) = Σ_(rho irreducible) d_rho^(2−ℓ) ∏_i a_i(rho).

Indeed convolution by a class function acts by scalar a_i(rho)/d_rho on the corresponding block (or its dual block under the opposite convention), of dimension d_rho². The trivial term is the product of the marginal means. For the raw counts a_i(rho) is the multiplicity in the permutation representation. For identical nontrivial actions the full centered product is strictly positive: all proper subcollections are independent and a common nontrivial irreducible has positive multiplicity. This works at every ℓ.

More generally let K_i be the kernel of the action on X_i, and K=K_1...K_ell, a normal subgroup. The normalized counts are **jointly independent if and only if K=Γ**. Every test function factors through Γ/K_i, so only irreducibles factoring through all of these quotients can contribute to the excess. If K=Γ there is none besides the trivial representation. If K is proper, choose f_i to be the indicator that all colors are fixed, which is the indicator of K_i on Γ. For an irreducible trivial on K_i its coefficient is d_rho·|K_i|/|Γ|; all other coefficients vanish. At least one nontrivial irreducible of Γ/K then gives a strictly positive excess. Equivalently, the joint probability that all counts are maximal is |Γ/K| times the independent prediction.

## An S3 example the raw product misses

Take the natural three-point action on the first mask and the two-point sign action on the other two. The natural character is 1+standard, the sign action character is 1+sign, so the raw three-count product has expectation 1, exactly the independent prediction. But the two sign counts are positive precisely when the two relative permutations are even; their product forces the first relative permutation to be even too. The first natural count detects parity (fixed-point counts 3,1,0 for identity, transpositions, 3-cycles). Asking for even parity in all three masks has probability 1/4, not 1/8. This is a genuine third-order dependence invisible to raw product moments. Exhaustive replay over the 216 assignments of the three path products gives mixed raw expectation 1, product expectation 2 for the recoded even variables of value 2, and three-natural-count expectation 3/2.

## Archive crosswalk

- [The wired tensor hexagon](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) separates per-level realizability from going around a whole cycle. Here the product-one constraint appears only in the full mask cycle.
- [The cycle/cut/sandpile observer](https://github.com/eliottcassidy2000/math/blob/f73d0675ee86ddae5e1a7979cb22f0d2486fc0af/07-reflections/three-avenues-even-graph-cycle-sandpile-cut-zeta-spectrum-through-the-observer-opus-20260630.md) suggests retaining root and cycle data separately. The forest bijection here removes root gauges without removing the cycle relation.
- [Colored odd-cycle packing](https://github.com/eliottcassidy2000/math/blob/6e85ac32e58e41d8a84f62121d03547ebc7e4981/05-knowledge/results/chanpak_h9_cycle_metagraph_20261114/PACKING_BURNSIDE.md) distinguishes raw counts from orbit-level observables. In the wheel model, changing which function of the same raw count is read can reveal dependence that the raw moment misses.

These are finite random-label identities. They do not transfer independence or a prime adjacency conclusion to Gilbreath's actual leading wall.
