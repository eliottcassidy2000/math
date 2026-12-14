# Rank-one Hall boundary components reduce to scalar traces

The [pinned orthant decoder](https://github.com/eliottcassidy2000/math/blob/3420eec97fcb08d343edffeaa353a9d90aa16961/research/erdos600_hall_affine_pinned_decoder_submodular_orthants_no_alphabet_20261214.md) evaluates arbitrary rational terminal assignments, and [mixed affine anchors](https://github.com/eliottcassidy2000/math/blob/1f087da5d277609ad71091be6a36e2b4820008c4/research/erdos600_hall_mixed_affine_holonomy_fixed_point_anchors_20261214.md) give particular menus for optimizing unpinned terminals. A different tractable regime depends on **rank of the boundary**, not on row defects or on how many terminals occur in a component.

Let z have h terminal coordinates. Suppose the exterior/exterior pair graph can be switched to differences with positive (not necessarily equal) coefficients. Rows involve at most two exterior variables, but may depend linearly on any number of terminal variables. For each connected exterior component C assume the linear forms in z on all rows touching C span dimension at most one (the direction may differ across components). Unary masses and terminal-only rows are arbitrary as in the finite model. Then exact free-terminal optimization is polynomial for fixed h, with no bound on additive offsets, magnitude-loop defects, or the primes in the gains.

## Evaluate one physical direction per component

At trial price λ, first test a negative direction with all terminals zero. Components separate, and the sign switch permits each recession check by the homogeneous magnitude LP. If any test succeeds the trial wins. Otherwise all component pinned traces are finite, since replacing the pin shifts by zero changes the component energy by a bounded amount.

For a rank-one component write every boundary form as a rational multiple of one common form L_C(z). Thus its minimized trial cost depends only on s=L_C(z). Homogeneity and simultaneous global sign reversal imply that the exact response is γ_C(λ)|s|, where γ_C is the component minimum at s=1. Evaluate it with the pinned orthant decoder; the s=1 convention can be implemented directly by substituting the proportionality coefficients into every touching row. A minimizing exterior input at any s is s times an optimizer at one, or zero at s=0. A rank-zero component has minimum zero once the zero-terminal check passes. No fixed-point anchor list is needed: arbitrary nonunit active loops are handled inside the pinned LP oracle.

## The only remaining directions are terminal sign cells

After replacing the components by their scalar traces the reduced homogeneous objective is
```
sum_(terminal-only rows e) |r_e(z)|
+ sum_C γ_C(λ)|L_C(z)| − λ sum_(terminal v) m_v |z_v|.
```
The coefficients γ_C can be negative, but all sign-break hyperplanes are now explicit and independent of λ. For nonzero z normalize its terminal mass to one. In each terminal sign orthant this is a compact simplex. Refine by the terminal row and boundary-form hyperplanes. The objective is affine on each resulting polytope, so some minimizer is a vertex determined by the normalization and h−1 independent homogeneous hyperplanes (including coordinate zero forms). Enumerate those intersections and the terminal sign orthants; the list is polynomial for fixed h and has polynomial rational bit length. It handles zero-valued terminal coordinates and degeneracies since the simplex constraints include the coordinate hyperplanes. Evaluate the reduced energy there and recover an explicit exterior input by scaling the separate pinned optimizers. Exact ratio bisection uses the original active-row rational bound, or the rational bounds on these finite pinned traces.

In particular many different multi-terminal components may be glued even though the **total** boundary rank is h; only each component's individual rank needs to be one. The terminals need not form a sparse graph. This is not a tractability theorem for a component with rank at least two, nor a solution of Erdős #600.
