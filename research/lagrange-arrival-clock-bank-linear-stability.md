# The full incommensurable arrival-clock bank has a Lipschitz inverse below joint width

This promotes [the two-clock gap estimate](https://github.com/eliottcassidy2000/math/commit/75ec874c59c1a93b7f113b0ca21ec9babc3138e4) to **any number of pairwise incommensurable clocks**. It needs no uniform Diophantine hypothesis: the inverse constant is allowed to depend explicitly on finite integer approximations between pairs and on the strict support margin. Unlike the exact identification proof, no derivative is taken of the noisy data.

Let n>=2, P_1,...,P_n>0 have pairwise irrational ratios, and L<sum P_i. For two atomless probability laws on [0,L], let σ be their difference. If ε_j is the arc discrepancy of its j-th fold, then the line interval discrepancy satisfies a finite inequality of the form
```
    Δ_line(σ) <= C(L;P_1,...,P_n) max_j ε_j.
```
An explicit recursion for C follows below. The phase-profile formulation follows by [Heraclitus's circle arc inverse](https://github.com/eliottcassidy2000/each-problem/commit/aba25723567795c8b8b4f1371e073d4fa75e4026) since each ε_j is at most (1+2/(P_j ln 2)) times the corresponding uniform profile error. The earlier impossibility of a uniform inverse at the critical width on all singular atomless laws still applies.

## Replace distributional derivatives by short finite differences

Write Δ_d=I−τ_d for a right translation difference, and use arc/interval norms including the full domain. At stage i let U_i be an atomless signed measure supported on [0,L_i] with folded discrepancy bounds E_j for j>=i. Initially U_1=σ, L_1=L, E_j=ε_j. If L_i<P_i, stop: Δ_line(U_i)<=E_i by a direct lift. Otherwise subtract the canonical lift λ_i of its P_i fold into [0,P_i). This costs at most E_i in interval norm and leaves an exactly P_i-null measure. By compact right-translate division,
```
   U_i = λ_i + Δ_(P_i) V_i,     supp V_i subset [0,L_i−P_i].
```
On each remaining circle P_j, the fold of Δ_(P_i)V_i has arc discrepancy <=E_j+J_ij E_i, where J_ij=ceil(P_i/P_j)+1 counts lifts of a P_j arc into the lift interval.

For each j>i choose a small positive
```
    d_ij = a_ij P_i + b_ij P_j,       a_ij,b_ij integers.
```
These numbers can be arbitrarily small because each pair is incommensurable. Choose them across all stages so that their total sum is less than sum P_i−L. Put U_(i+1)=prod_(j>i) Δ_(d_ij) V_i and L_(i+1)=L_i−P_i+sum_(j>i)d_ij. On the j-th circle **its own factor** is Δ_(a_ij P_i); telescoping this factor costs |a_ij|, even if a_ij is negative. Every other factor costs at most 2 by the triangle inequality. Thus update
```
   E_j(new) = 2^(n−i−1) |a_ij| (E_j(old)+J_ij E_i(old)).
```
This works even though the chosen short shifts for different circles are different, and gives nonnegative support through each stage. At the last stage the support is shorter than P_n by the margin budget, so a stop is guaranteed.

## Backward norm estimate

A finite difference of a measure V supported on [0,B] is inverted on that interval by
```
    V = sum_(k>=0) τ_(kd) Δ_d V.
```
For an interval clipped inside [0,B], at most floor(B/d)+1 terms can contribute. Iteratively undo the product of short differences. All intermediate support widths are <=L_(i+1). Hence
```
   Δ_line(U_i) <= E_i + 2 Δ_line(U_(i+1))
                   prod_(j>i)( floor(L_(i+1)/d_ij)+1 ).
```
This and the final direct lift give the advertised finite constant without smoothing, numerical inversion, or derivatives. All steps preserve atomlessness. The bound is crude but valid arbitrarily close to strict joint width, with constants deteriorating as the margin shrinks.

## Shortcut for the actual rank-two bank

For periods sharing a common two-dimensional rational span, at stage i every group Z P_i+Z P_j (j>i) contains one common rank-two lattice after clearing rational denominators. That common lattice is dense in R. Therefore one can choose a **single** short d_i that has a representation a_ij P_i+b_ij P_j for *every* remaining clock. Use Δ_(d_i) rather than the product; the forward factor 2^(n−i−1) disappears and backward inversion uses one summand bound.

For the even, shortcut, ordinary bank P_1=θ−1, P_2=θ, P_3=θ+1 with θ=log_2 3, a log width of L=4.5 is too wide for any individual clock or even the two longest clocks (sum 2θ+1≈4.169925). Try d_1=16−10θ, d_2=8−5θ. The identities are d_1=−16P_1+6P_2=−13P_1+3P_3 and d_2=−13P_2+8P_3. The two shifts total ≈0.225562, below log_2 27−4.5≈0.254888. The last support is ≈2.555637, strictly shorter than P_3≈2.584963. Thus all three clocks *stably* decode this wrapped width, though the source's actual known mark floors make this a capacity example rather than a new arithmetic premise.

## Fresh readings

- [One pinned Smith duty clock](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_binary_duty_clock_capacity_20261210.md): the same normalized duty profile can feed several rank-offset observers. Here only in a rank-two period bank can one reuse a single short shift across all remaining folds.
- [Numerical-semigroup face cubes](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_diagonal_power_face_cubes_numerical_semigroup_20261210.md): literal combinations of marks matter more than separate feasibility. Here the literal integer combinations d_ij carry a rotation identity in the named quotient instead of relying on independence.
- [Joint two-root synchronization](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_joint_two_root_mark_synchronization_20261210.md): separate individual witnesses need not be compatible on one carrier. That distinction is reflected exactly in using many pairwise shifts in general but one shared shift only after the rank-two lattice argument.
- [Plasma arrival_profiles L603–659](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/arrival_profiles.tex#L603-L659) reads a finite reverse path from affine deposits; the final congruence implies all prefix congruences. The short-shift identities here decode *periodized terminal laws* and supply no additional admissible reverse path.
