# The joint Haar multiplier has a critical slab

Extend the [primitive-multiplier law](https://github.com/eliottcassidy2000/math/blob/b418f92dfe4e5786e0517872d3efe28f5ad3c0d6/research/heraclitus_joint_haar_primitive_multiplier_law_20261215.md) using its same variables: fixed finite set S of primes, possibly conditioned on one fixed finite jet; log-index L=Σ t_p log p=log D; unique short line on the event A=bad; deficits d_p and multiplier M=∏p^d_p. Put T=max t_p. All asymptotics allow arbitrary unequal depths with min t_p→∞.

For every fixed q>1, the sharp order is

    E[M^q | A] ≍ (∏t_p / T) D^((q−1)/2).

For q<1 the moment tends to the finite product from the independent geometric deficits; for q=1 it grows as ∏t_p with the exact constant in the earlier note. Thus the index exponent at q>1 is accompanied by one fewer depth factor: the contribution now comes from a fixed-width boundary slab, not half of the entire box.

## Proof of the supercritical moment

Let H=L/2+log ε for the fixed shortness threshold ε. There are no contributors when z=log M>H, as a primitive vector has length at least one. The earlier assignment bound gives P(A,d)≪1/M, also conditional on the fixed jet. Therefore on a unit-width slab H−j−1<z≤H−j, the weighted mass of each assignment is O(exp((q−1)(H−j))). Freeze every depth coordinate except one whose t_p=T: either zero or O_S(1) integers in that coordinate lie in the slab. Thus it contains O_S(∏t_p/T) assignments. Sum the geometric upper bound in j≥0.

For the lower bound choose the coordinate with **largest** t_p log p, which still has t_p comparable to T. Every other d_p can range independently over an interval of length comparable to t_p centered at t_p/2, narrow enough that the sum of the weighted displacements is at most one quarter of the largest t_p log p. For each such assignment, choose the largest coordinate so that z lies between H−log K−log p and H−log K. Rounding down gives such an integer, and all coordinates are far from both faces. The disk available to the primitive line has radius between K and pK. For fixed sufficiently large K there is at least one oriented pair, up to sign, of bounded nonzero length, with y a unit at every marked prime and satisfying the prescribed old jet. For example take y=1 and any CRT representative for x of the old slopes with opposite sign. This line has probability comparable to M/D of realizing the exact assignment. On our slab M≍√D, so its mass times M^q is ≫D^((q−1)/2). Distinct assignments describe disjoint events since the short line is unique. This gives ≫∏t_p/T such contributions. The probability of A tends to a positive constant, so conditional normalization preserves the comparability.

## The critical window and unequal rates

Under the size-biased distribution proportional to M on A, (d_p/t_p) converges, along any subsequence where w_p=t_p log p/L converges to w_p*, to uniform measure on

    { x in [0,1]^S : Σ w_p* x_p ≤ 1/2 }.

To see this, insert any bounded continuous test in the earlier proof of the ordinary mean: off low/high faces and a sublinear slab about the cut, the mass times M is uniformly constant asymptotically, so the weighted sum is a Riemann sum. The slabs and faces are negligible by the assignment bound, and the moving cut converges in measure to the fixed cut (its boundary has volume zero). Reflection x→1−x gives volume 1/2, even if some weights vanish. In particular, for a fixed real λ the ratio E[M^(1+λ/L)|A]/E[M|A] tends to

    2 ∫_{Σw_p*x_p≤1/2} exp(λ Σw_p*x_p) dx.

With two equal log-depth weights, the size-biased variable log M/L has density 8z on [0,1/2]. If a single weight dominates, it is uniform on [0,1/2]. Thus an identical first-moment constant need not imply the same critical-window law.

The [height–volume atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) suggests counting a fixed-width slice rather than an ambient box; the [joint depth diamonds](https://github.com/eliottcassidy2000/math/blob/83b2ec90057b0ddbdfc2278d80f753857d012e0f/research/absolute_shtuka_joint_prime_depth_diamonds_20261215.md) keep the common primitive witness rather than independently multiplying local choices; the [one-norm versus sparse common continuation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5cc67d34b1748d9d66aa77aac6d757eefd3896cd/research/one-quadratic-norm-for-joint-prime-jets.md) separates the conditional Haar law from the actual fixed arithmetic slopes. This is a statement about a Haar ensemble, even conditional on old digits, not a fixed S-unit or Gilbreath estimate.
