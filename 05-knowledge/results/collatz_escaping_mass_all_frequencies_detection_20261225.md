# Escaping components cannot be phase-blind at any real frequency

This strengthens the [almost-every-frequency inverse-mass criterion](https://github.com/eliottcassidy2000/each-problem/commit/c1a2f77da6ce709be7d2f56ee1423153c7a90206) specifically for escaping components. Take the estimates and norm decomposition of the pinned Plasma [inverse-mass chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_mass.tex) and [odd-first-visit mark chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex) as inputs.

Suppose C is an escaping component, with odd level L(Sx)=L(x)+1. Let
  V_j=Σ_(odd x∈C, L(x)=j) δ_(D_∞(x))/x,
  a_j=V_j(R),
  W_j(t)=∫ u^(it) d(V_(j−1)−V_j)(u).
The source shows a_j<∞, a_j→0 as j→+∞, and the class weights of the limiting inverse mass norm have magnitudes |W_j(t)|. We prove:
**For every real t, there is some j with W_j(t)≠0.**
Hence any escaping component is detected at every frequency in every source norm, including the renormalized ℓ¹ norm. No additional escape is asserted to exist.

## High levels force narrow marks, not merely small total mass
Define m(J)=min{odd x∈C:L(x)≥J}. This is well-defined for every J since the chosen ray has all sufficiently large levels and any nonempty positive-integer set has a minimum. Moreover m(J)→∞: below any fixed height there are finitely many positive odd integers, each with one finite level, so eventually none belong to the upper level bank. For x of level j≥J, every future odd departure S^r x has level ≥J, hence height ≥m(J). The source's [reciprocal bound on distinct sites](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/front_matter/conventions_and_engines.tex) then gives uniformly
  0≤−log D_∞(x) = Σ_(r≥0) log(1+1/(3S^r x))
                   ≤C m(J)^(-β).
(Our [logarithmic sparse-site refinement](https://github.com/eliottcassidy2000/math/commit/784d84b9b91f7453484da12631858d378634db46) provides the stronger explicit entropy exponent with a square-root logarithmic gain; any β>0 suffices here.) Thus every high-level measure V_j is supported in [exp(−ε_J),1] with ε_J→0. This uses all future levels, not only the fact that the chosen ray itself tends to infinity.

Fix a real t. Choose J so that |t|ε_J<π. For every j≥J, rotating ∫u^(it)dV_j by exp(it ε_J/2) places all phases on an arc of angular width <π. Consequently
  |∫u^(it)dV_j|≥cos(|t|ε_J/2) a_j>0,
because each sufficiently high level contains its chosen ray point z_j. On the other hand its magnitude is at most a_j→0. If all W_j(t) vanished, all consecutive level transforms would coincide, and their limit zero would force them all to be zero, a contradiction. Indeed the stronger statement is that infinitely many W_j(t) are nonzero: an eventually zero sequence of differences would make the positive high-level transforms eventually constant at zero.

There is also a concrete ℓ¹ bound:
  Σ_(j>J)|W_j(t)|≥|∫u^(it)dV_J|≥cos(|t|ε_J/2) a_J
                     ≥cos(|t|ε_J/2)/z_J,
for J chosen large enough to be on the ray. Telescope finite partial sums and let the last index go to infinity. For p>1 a nonzero individual class yields strict positivity; the ℓ¹ lower bound need not bound those norms uniformly without a level-count estimate.

## Consequence for the original criterion
If an escape exists, no real frequency is blind. If there are only extra cyclic components, the peer's one-sided holomorphic argument already gives detection at almost every frequency, but the present upper-level contraction argument does not apply because cyclic levels are taken modulo period. Thus testing any single frequency where the limit is zero now excludes escapes, while extra cycles may need the zero-frequency or almost-every-frequency argument. This is a conditional criterion, not a computation establishing a zero at some actual frequency.

The mechanism resembles the [fixed-lag positive measure witness](https://github.com/eliottcassidy2000/math/commit/628a9d3c441c008439f17af8bb1b1f14e12018c9): a positive mass on an arc shorter than a semicircle cannot have zero scalar Fourier read. The crucial difference is that the arc width shrinks automatically on the high-level carrier, which allows an arbitrary fixed frequency rather than only a prescribed small band. The old [marked height compactification](https://github.com/eliottcassidy2000/math/commit/3e797b779d16eb40e80ad01ccb222ab109137e1e) and [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) preserve this actual level/height relationship before averaging.
