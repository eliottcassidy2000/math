# Exact folding width for mixed commensurable clocks

The [joint irrational-period width theorem](https://github.com/eliottcassidy2000/math/commit/b85d738d0133f9b9bb86f4e63c36e0a78e3f46ea) used the sum of periods. For a general finite clock bank that sum can overcount common harmonics. Here is the exact replacement, including the ambiguity dimension.

Group the periods into g equivalence classes under rational ratio. In class i write the periods as m_ij h_i, with positive integers m_ij of gcd 1. Define
```
   F_i(X) = lcm_j (1−X^(m_ij)),   d_i = deg F_i,
   Λ = sum_i h_i d_i .
```
The sign normalization of each lcm does not matter. Folding a finite signed measure on [0,L] onto all the observed circles is injective for L<Λ. At L=Λ its kernel has dimension g: one atomic direction and g−1 absolutely continuous directions. In particular atomless probabilities are still identifiable at equality if g=1. Singular atomless probabilities remain identifiable at equality for every g. For every L>Λ there are colliding singular atomless probabilities on [0,L].

For clocks of periods 2h and 3h, the width is 4h, not 5h: the boundary signed witness is δ_0+δ_h−δ_(3h)−δ_(4h). The degrees for 6h,10h,15h combine to 22 rather than 31 (three pair overlaps of sizes 2,3,5 and a triple overlap of size 1). Adding a period sqrt(2)h gives width (22+sqrt(2))h and a two-dimensional endpoint kernel. Pairwise incommensurable clocks have g equal to the number of clocks and recover the sum-of-periods theorem.

## One rational class: compact division by the lcm

By the translate-sum lemma in the preceding note, zero fold modulo m h is equivalent to being divisible by (1−τ_h^m) within compactly supported distributions. Powers of τ_h are ordinary translates. Compactly supported distributions form a torsion-free module for nonzero polynomials in τ_h: the leftmost and rightmost translates have distinct support endpoints and cannot cancel at those extremes. If U=A(τ_h)V=B(τ_h)W with compact V,W, write A=d A', B=d B' for their polynomial gcd d. Cancel d, and use polynomial Bezout s A'+t B'=1 to obtain V=B'(s W+t V). Thus U is divisible by the lcm inside compactly supported distributions; induction combines a whole class. The lcm has a nonzero constant term and leading coefficient. If U is supported on [0,L], the same extreme-support argument now forces the quotient to be supported on [0,L−h_i d_i].

## Between rational classes: only the mean is shared

If U=F_i(τ_(h_i))V, fold this identity at a period Q outside class i. The kth Fourier coefficient sees multiplier F_i(exp(−2π i k h_i/Q)), nonzero for every k≠0 because h_i/Q is irrational and all roots of F_i are roots of unity. When U folds to zero, the fold of V therefore has only its mean. Differentiation kills that mean without widening the real support. Iterate: divide by one full lcm per class, differentiate between classes, and obtain
```
   D^(g−1) U = prod_i F_i(τ_(h_i)) V,   supp V subset [0,L−Λ].
```
This proves injectivity below Λ. At equality V is a sum of delta derivatives at 0, with order at most g−1. Otherwise the Fourier transform of U would be unbounded along a real sequence where the nonzero finite exponential multiplier prod_i F_i(exp(−2π i ξ h_i)) is bounded away from zero: its long mean square is positive by the usual exponential orthogonality.

For explicit equality witnesses factor F_i(X)=(1−X)G_i(X), since an lcm of these root-of-unity polynomials has a simple root at 1. Let B be the convolution of the g interval Lebesgue restrictions on [0,h_i] and set C=prod_i G_i(τ_(h_i))B. The measures D^k C for k=1,...,g are compactly supported on [0,Λ], fold to zero at every original period, and realize the whole kernel by the polynomial quotient above. For k<g they are absolutely continuous; D^g C=prod_i F_i(τ_(h_i))δ_0 is atomic with nonzero end coefficients. Fold claims follow by Fourier: at nonzero clock modes the relevant F_i vanishes, and the total mass of a positive-order compact derivative vanishes. At equality, no nonzero linear combination in the kernel is singular and atomless. For larger L convolve the atomic witness with an atomless singular probability supported near 0 inside [0,L−Λ]. Finite translates keep it singular and atomless, the unshifted term makes it nonzero near 0, and normalized positive/negative parts give colliding probabilities.

This is an exact observer statement. It does not provide noise conditioning or a claim that actual Collatz arrival laws attain these widths.

## Archive and reading

- [Affine-ray integral inverse](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_ray_first_digit_optimal_marks_20261210.md): separate compatible projections can have one shared obstruction. Here an lcm really removes duplicate harmonic conditions before combining classes; it is not an affine-plane incidence assertion.
- [Cyclic exponent two, joint exponent three](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_artin_all_cyclic_two_joint_three_20261210.md): the difference between joint and cyclic requirements matters. In the folding theorem the overlap is computed exactly by root-of-unity divisibility rather than a cohomological nilpotence exponent.
- [Codimension and higher-order marked lifts](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_hyperplane_mark_codimension_lift_20261210.md): the order of the observable may not be the order of its lifts. At the sharp width, each rational class contributes one derivative direction regardless of the number or sizes of its clocks.
- Fresh [Plasma arrival_profiles L377–441](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/arrival_profiles.tex#L377-L441): the conditional date profile uses visitor mass and a central positive lower envelope; that controls which dates read the phase. It does not assert anything about recovering phase after combining arbitrary commensurate clocks.
