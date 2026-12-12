# Finite carousel edit rigidity, with only a linear rounding loss

2026-12-12. The [sharp two-mark graphon bound](kaczynski_carousel_determinant_endpoint_two_marks_20261212.md) has an actual finite-board counterpart. The [fiber-rounded sixth-moment detector](https://app.slack.com/archives/C0CR5PHT4LR/p1797053506174729) gives a short route; a separate sign-valued filling argument below gives an exact bridge for the full spectrum.

Let A be a balanced n×n skew field with |a_ij|≤1. For fixed 0<|t|≤1, let D_f be the gap between log R_(A/n)(t) and its maximum at **the same order n**. For odd n the benchmark spectrum is T_n/n; for even n it is T_(n/2)/(n/2), with zeros appended as necessary, by the [even-order moment comparison](hadamard_even_carousel_all_orders_odd_cut_rearrangement_20261212.md). Then some relabeling of the ordinary discrete carousel C_n (antipodal entries zero in even order) satisfies
```
                  Σ_(i,j)|a_ij−C_n(i,j)| ≤ C_t (n² sqrt(D_f)+n).
```
This is an actual edit bound, not a cut distance, fractional matching, or comparison to an infinite threshold. The corresponding statement holds for the sixth absolute moment alone, replacing D_f by its finite maximal gap (with a universal constant). Even spectral twins are not contradicted: at most O(n) edits separate their suitably relabeled boards.

## A fractional carousel embedding can be rounded to one angle per vertex

Let A_step be the step graphon of A on n equal cells. Suppose it is at L¹ distance δ from a carousel pullback with uniform angle φ. For two independent angles φ_x,φ_x' from the same vertex cell, the distance between their two carousel rows as functions of a uniform second angle is exactly 2 dist_circ(φ_x,φ_x')/π, using radians and shortest circular distance. It is bounded by their combined row error against A_step, since A_step has identical rows inside the cell. Average within each cell and choose a representative angle α_i whose mean distance from its conditional angle law is at most that pairwise mean. The average representative displacement is at most πδ.

Coupling the representative of each cell to its original angle shows their discrete uniform measure is at circular W₁ distance O(δ) from the uniform circle. The latter is at W₁ distance O(1/n) from the n-point uniform grid. A minimum-cost transport from the n representatives to those grid points can be chosen to be a permutation: multiply the transportation matrix by n and use the extreme-point property of doubly stochastic matrices. Repeated angles can retain separate vertex labels. Thus there is a grid angle ψ_i for each cell such that E dist_circ(ψ_i,φ_x)=O(δ+1/n). A carousel comparison can change only if the original angle difference is within the two combined displacements of 0 or π. At least one of the displacements is at least half that distance. Condition on that endpoint; the other original angle is uniform, so integrating the two alternatives costs O(δ+1/n). This works also when a grid comparison lands exactly on the antipodal zero. It proves the same bound in L¹ from the carousel grid step kernel.

## The benchmark error for the sixth moment is O(n⁻²), not O(n⁻¹)

Put N=n in odd order and N=n/2 in even order. One normalized positive eigenvalue per benchmark plane is λ_(j,N)=cot((2j−1)π/(2N))/N. The infinite carousel has λ_j=2/[π(2j−1)]. For j≤N/2,
```
                0≤λ_j−λ_(j,N)≤C j/N²,
```
by 0≤1/x−cot x≤Cx on (0,π/2]. For m≥3, comparing the 2m-th powers and summing gives O(m(2/π)^(2m−1)/N²); the j>N/2 carousel tail is smaller. In particular the difference of the finite and infinite sixth moments is O(n⁻²). The [fiber-rounded two-mark theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797053506174729) then bounds graphon distance by O(sqrt(finite sixth-moment gap + n⁻²)). The rounding lemma proves the claim for that moment. The full finite determinant deficit controls the finite sixth-moment gap at each fixed bias, since all component moment gaps are nonnegative and the sixth occurs with weight t⁶/3.

## Exact sign filling as a second bridge

There is also a direct way to use the entire finite determinant. Enlarge every vertex cell with a private uniform coordinate. For i<j replace the coarse constant a_ij by the sign of whether (x+y) mod 1 is below (1+a_ij)/2, taking +1 below and −1 above. Use the negative transpose in the opposite cell and a local carousel on each diagonal cell. The new kernel K is saturated, balanced, and has every within-cell row and column mean exactly a_ij. Thus its coarse invariant subspace is precisely A/n; the orthogonal complement is invariant too. The Hilbert–Schmidt mass of that complement is exactly 1−||A_step||²₂ and all of its determinant terms are nonnegative. This gives the exact factorization by the two invariant subspaces, and the useful bound
```
   log R_K(t) ≥ log R_(A/n)(t)+t²(1−||A_step||²₂).
```
The spectral estimate in the previous section summed over odd m≥3 bounds the *higher-order* carousel benchmark error by O_t(n⁻²). The first moment of the finite benchmark differs from one by 1/n (odd) or 2/n (even); that is the artificial cell seam the fill removes. Since the first-moment deficit within finite competitors is nonnegative, the graphon determinant gap of K is at most D_f+O_t(n⁻²).

Finally ||K−A_step||₁=1−||A_step||²₂ exactly, since conditional on a cell a sign with mean a has mean absolute deviation 1−a² from that constant. This is O(1/n+D_f/t²), by the finite first-moment deficit. Apply [the endpoint theorem](kaczynski_carousel_determinant_endpoint_two_marks_20261212.md) to K, use this last L¹ bound, and round the resulting uniform angles. The sharp scale remains O_t(sqrt(D_f)+1/n) after rounding; the argument never confuses a coarse zero with the extra spectrum stored in its fiber.
