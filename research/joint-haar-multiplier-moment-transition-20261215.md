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

## Exact supercritical constant at two places

For two distinct primes p,r there is no residual rounding oscillation once **both** depths grow, even at unequal rates. Let Lmax=max(t_p log p,t_r log r), let D₀ be the fixed old precision product (1 if unconditioned), and let W₀ be the unoriented primitive integer lines (represented by primitive (x,y) up to simultaneous sign) with y a unit at both primes and satisfying the old CRT conditions. For q>1 the asymptotic is

    E[M^q | short] ~ [π ε^(q−1) D₀ (1−1/p)(1−1/r)/(3(q+1))]
                   · [t_p t_r/Lmax] · D^((q−1)/2)
                   · Σ_{w∈W₀} ||w||^(−q−1).

The series converges since q+1>2.

**Proof.** Fix a bounded line w∈W₀ and put h=log(ε√D/||w||). For deficits interior to the old jet the joint probability of their exact values for this line is D₀(1−1/p)(1−1/r)M/D. Thus sum exp((q+1)log M) over log M≤h. Call the prime with largest weighted depth P, and the other prime Q. For each allowed d_Q the P-powers form a truncated geometric progression. Put a=q+1. Away from the ends, summing the progression gives exp(ah) times
`exp(−a log(P)·frac((h−d_Q log Q)/log P))/(1−P^(−a))`,
up to a total O(exp(ah)) error from the lower endpoint. The P-coordinate threshold lies in the allowable interval for all but O_w(1) d_Q: at h=L/2 the weighted depth of the P-axis is at least that of Q, and moving h by O_w(1) or trimming fixed faces only loses endpoint cells. Irrational rotation by log Q/log P is uniformly equidistributed over the initial interval of d_Q even when the phase depends on the depths. For this bounded piecewise continuous function the average is 1/(a log P), by integrating it over one period. One elementary proof uses exponential sums for each nonzero frequency and trigonometric upper and lower envelopes of the one-jump function. Hence the sum is asymptotic to exp(ah) t_Q/(a log P). The last ratio is t_p t_r/(a Lmax).

For completeness, a fixed number of terminal or low rows in either coordinate contributes O(D^((q−1)/2)) by the slab argument (a fixed coordinate leaves O(1) assignments per bounded-width slab). This also removes lines with nonunit y at a place. For lines longer than R, the short-length test forces log M≤L/2+log ε−log R; the same upper slab estimate bounds their normalized total by O(R^(1−q)). Thus first truncate to finitely many lines, then let R grow. Divide by P(short)→3ε²/π to get the formula. This use of irrationality is purely log Q/log P for distinct rational primes, not a claim about the S-unit slopes.
