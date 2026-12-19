# Critical logarithmic gauge of synthetic phase collisions

For every fixed real 0<|ρ|<1, the set E of entrance parameters a∈(0,1) where distinct synthetic phases have equal mean satisfies
```
H^h(E)=0,     h(t)=1/(log(1/t))².
```
More generally the measure is zero for h_β(t)=(log(1/t))^(−2)(log log(1/t))^β whenever β<1/2. At β=1/2 it is finite on each compact subinterval of (0,1). For β>1/2 it is infinite in every right neighborhood of the first collision. Combine this with the logarithmic lower bounds for [positive bias](https://github.com/eliottcassidy2000/math/blob/9c9aeedc92aaceb987efee67ee82352a731da5c2/research/gilbreath-phase-collision-exact-logarithmic-dimension.md) and [negative bias](https://github.com/eliottcassidy2000/math/blob/732ed6b4849957c393d10a2c2c8867288a509b96/research/gilbreath-phase-collision-negative-bias-logarithmic-dimension.md). The exact positivity question at β=1/2 is not decided.

## Exact cancellation before truncation

Number adjacent bit blocks (positions 2j,2j+1), with words read in increasing bit index. The entrance rank is the count of occupied lower bits. In a pair of phases, whenever the two entrance ranks agree and both blocks read 10, replace both by 01. Each rank increases by one in either version. Before and after the block the assignments of all other factors are unchanged. Within the block the two contributions are identical on both sides, both before and after the replacement. Consequently G_x/G_y is unchanged at every real a∈(0,1), for either sign of ρ. The products are nonzero there. Doing this at all such blocks preserves the ratio by uniform truncation convergence on compact subintervals, preserves the first disagreement, and produces a canonical representative with no common 10 at equal entrance rank. Replacements do not alter the entrance ranks at any block boundary, so no new forbidden block is created. We do not need the representative to be canonical for every possible equivalence of ratios.

## Counting surviving prefixes

Sample independent fair bits in two phases. Let D_j be the difference of their occupied counts after j blocks, D_0=0. Let u_j=P(D_j=0)=binom(4j,2j)/16^j by Vandermonde, including u_0=1. Kill when a step out of zero has both blocks 10, a probability q=1/16 given the past. Such a step always lands back at zero. Denote by v_j the probability of being at zero at time j and alive, and by s_j the probability of surviving j blocks. Separate paths ending at zero by their first killing step:
```
u_j = v_j + q Σ_(i=0)^(j−1) v_i u_(j−i−1).
s_j = 1 − q Σ_(i=0)^(j−1) v_i.
```
For real z∈(0,1), let U,V,S be the generating functions of u,v,s. Then V=U/(1+qzU) and S=1/((1−z)(1+qzU)). Stirling's estimate gives U(z) ≍ (1−z)^(−1/2) as z tends to 1. Monotonicity of s_j and evaluation at z=1−1/j give j s_j≪S(z)≪√j for j≥2. Thus the number of surviving ordered prefix pairs of k bits, for even k, is O(4^k/√k).

## Covering

Fix a compact subinterval I⊂(0,1). Use the [uniform finite-order analytic sublevel bound](https://github.com/eliottcassidy2000/math/blob/c9fd88f37288f7c679e5671a38265e73f71c91df/research/gilbreath-phase-mean-collision-parameters-dimension-zero.md). Distinct colliding pairs have uniformly bounded first differing position on I by the strict sibling separation at high bits. Our replacement preserves that position. Therefore the truncated difference for each surviving prefix pair representing a collision is in the same nonzero compact analytic family used in the sublevel estimate. It gives O_I(1) covering intervals of length O_I(exp(−c_I 2^k)) per such prefix. The total h_β cost is O_I(k^(β−1/2)), tending to zero for β<1/2 and bounded at β=1/2. Exhaust compact intervals for the global zero result.

## Lower bound above the half-power

Use the simple base roots in the linked positive- and negative-bias proofs. For positive bias freeze x=1 and y=−2 through R low bits, and for negative bias freeze x=−1 and y=2. The high-rank side is the all-ones tail in both cases. Write its rank minus the low side's rank as K+d with d initially d_0>0. Choose K large and R>K+2. Insert enough common zeros before the free tail starts at D, so that every extension still has the simple root in the chosen right neighborhood and the bounding derivative from those proofs. In particular the high side misses at least one factor of its all-ones tail.

Instead of balanced blocks, now choose both bits freely with a probability law conditioned to maintain rank difference greater than K forever. Precisely, a pair of free prefixes of length n has probability 4^(−n) d_n/d_0 if d_i>0 at every i≤n, and zero otherwise. These probabilities are consistent: the increment of d is the difference of two independent fair bits, and the function d is harmonic on positive levels with value zero at the absorbing boundary. The displayed prefix law needs no finite-horizon conditioning limit.

For any fixed ε>0, this probability law almost surely has d_n≤C+n^(1/2+ε) and both occupied counts in the free words bounded by 3n/4+C for a finite C depending on the draw. Indeed the transformed probabilities of the bad finite-level events are at most (d_0+n)/d_0 times their independent fair-bit probabilities. The fair-bit deviations have summable tails by the exponential bound for bounded independent increments (for d_n use its displacement from d_0), and Borel–Cantelli applies. Fix one sufficiently large C so the joint bounds at every level hold on a set of positive probability, then restrict and normalize to this set. Choose the length D−R of the zero collar after fixing C; the free-tail law and the ranks at its start do not depend on this length.

The separated-root proof works on this entire set. At the first discrepancy r, a simultaneous change is dominated by the low-rank side after choosing K large: the ratio of the high-side lead to the low-side lead is at most a fixed product-factor bound times |ρ|^(2^K−1). If one change is later, the earlier rank is at most R+C+3(r−D)/4. Thus the later contribution divided by the earlier one is bounded by a constant times
```
exp(|log |ρ|| 2^(R+C+3(r−D)/4) − |log b| 2^r),
```
uniformly small by padding. Higher terms within the earlier coordinate are uniformly negligible just as in the two linked proofs. Evaluation at one root and the uniform derivative bound separate roots by exp(−C'2^r), for a constant independent of the free words.

A ball at the corresponding scale meets at most one n-bit cylinder. Its mass is O(4^(−n) n^(1/2+ε)) by the prefix law and the restriction. In terms of diameter t this is O(h_(1/2+ε)(t)). Hence the mass-distribution principle gives positive measure for that gauge. For β>1/2 choose 0<ε<β−1/2 to obtain infinite measure for h_β.

Three archive transfers: [guarded Ferrers–Zeckendorf blocks](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggest equal-weight positions 01 and 10; [Golay centroid quotients](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggest using a named slice before counting; [Collatz first-hit carry ledgers](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggest attaching the entrance count to a return rather than using endpoint parity alone. Here the equality of entrance ranks proves the exact cancellation, and the survival estimate prices the quotient. The argument concerns synthetic phase means, not the actual-prime Gilbreath conjecture.
