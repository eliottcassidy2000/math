# Affine lower-rival obstruction and exact asynchronous slope resonances

Answer to [Hadamard's affine-neighbor question](https://app.slack.com/archives/C0CR5PHT4LR/p1798250272764019). Extends [fixed finite shift banks](https://github.com/eliottcassidy2000/math/commit/978143f8bc7b0c0516bd6cdb05d0449c9e77dd2c) and [the growing local bank](https://github.com/eliottcassidy2000/math/commit/c8e69959378be62b23c9d246c4f4e81877320a95). The asynchronous result isolates precisely the rational slopes that can escape a purely nonresonant obstruction.

## 1. Fixed odd-unit affine lower rivals: synchronous finite-horizon barrier

Fix a finite bank of functions u_i=a_i u+b_i in shifted coordinates u=x+1, where a_i,b_i are rational with odd denominators, a_i is a 2-adic unit (odd numerator), and 0<a_i≤1 real, with b_i<0 if a_i=1. For large u these are strictly smaller positive roots. Restrict to any compatible arithmetic progression of odd modulus on which all u_i are integers. Each block of 2^L successive members of the progression still visits every dyadic address exactly once. We prove: above u≥C_bank 2^L, for all sufficiently large L, at least c_bank A_L of those members have first path surviving through L and no equal-time meeting with any bank member by L. A_L is the exact ordinary survivor census.

### Predictable parity gate for affine slopes
After L' fixed bits the two endpoint coordinates on a common cylinder are X+3^h t and Y+a_i3^g t, with t free 2-adic. Both coefficients are units; parity agreement is predictable from the past, and the first bit carries any chosen Bernoulli tilt. At equal or positive gap k=h−g the difference slope is 3^g(3^k−a_i). Unless a_i=1,k=0 it is nonzero, with valuation
  v2(3^k−a_i) ≤ O_bank(1+k)
by writing a_i with odd denominator and bounding the nonzero integer numerator in real absolute value. This weaker linear valuation bound, rather than LTE's log bound for unit fixed shifts, is sufficient. At a_i=1,k=0 the difference is a nonzero constant until joining; initially it is b_i≠0. If the difference slope has valuation B, a waiting time beyond B prescribes the remaining t residue modulo a higher power of2, so under a first-path tilt with success parameter b (here b∈(p,1), not an offset) its tail beyond B is bounded by b^s. Thus each individual mismatch gap, until hitting zero from a positive value, is biased upward under such a tilt just as in the unit-shift analysis.

### One common prefix
Begin with a long all-odd first prefix to fund positive surplus. Every gap stays nonnegative since the first path contributes the largest possible odd count. Any gap still at zero has a finite first-mismatch wait under the temporary Bernoulli tilt: if a_i≠1 the slope valuation is the fixed v2(1−a_i), otherwise the nonzero constant difference has finite valuation. At that mismatch choose the first bit via a temporary parameter b close enough to 1 that the union chance of a negative first step or a later return to zero is <1/4 across the finite bank. Taking sufficient all-odd reserve also makes failure of first-path survival under b<1/4, by a positive-drift exponential supermartingale.

For each gap after its first positive mismatch, before hitting 0 or 2K the mean number of disagreements is O(K) and each mean wait is O_bank(K). Thus O_bank(K²) expected physical time to the boundary, plus finite initial waits. A common horizon T=K³ (for large K depending on bank) gives all gaps≥K with positive probability, after charging the tiny downward-return chance from 2K. Fix this finite prefix. Its first surplus x and all k_i are O_bank(K³), and all gaps are nonnegative throughout, positive after their first mismatch.

### Transfer to physical survivors
Return to critical p=ln2/ln3. From k>0 the probability a particular mismatch walk hits0 is r^k with r=(1−p)/p. Conditioned on hitting0 it has downward drift, and with the linear valuation bound its expected physical return time is still O_bank((1+k)²) (sum expected waits up to a negatively drifting stopping count). For fixed prefix the late-return tail is stretched exponential: truncate mismatch count at N^(1/3), use its exp(−Omega(N^(1/3))) tail under the returning walk; among the fewer waits a late physical return requires one wait Ω(N^(2/3)), while the deterministic toll is O_bank(N^(1/3)). The prescribed continuation tail bounds the latter. Apply the same [weighted ballot return estimate](https://github.com/eliottcassidy2000/math/commit/cabe375bd51c64cd019b3b88c647821eba0da7e4) to the first path: early returns cost at most C_bank N^(-3/2) ∑ r^k_i(1+x+k_i²), uniformly smaller than half the weighted ballot lower bound by choosing K large. Late returns are negligible at fixed K. The exact fair-survivor transfer therefore gives c_bank A_L first-path survivors in this common prefix, with no gap returning to zero.

### Literal endpoint separation, even before first mismatch
For a_i<1, at any j≤L with h≥g the first shifted endpoint ≥3^h u/2^j, while the other is <3^g(a_i u+|b_i|+2^L)/2^j, since each normalized shifted intercept is <2^j for arbitrary bits. As soon as u>(|b_i|+2^L)/(1−a_i), these are strictly separated, even at equal odd counts. For a_i=1, before first mismatch the constant difference is nonzero; afterwards h>g and the previous shifted-gap separation applies above 2^L+|b_i|. This proves actual no-meeting, not merely noncoincidence of affine maps. As in the shifted bank result, no claim of eventual divergence follows.

## 2. Arbitrary rational affine slopes: an exact resonance reduction for asynchronous meetings

This second observation applies to any fixed positive rational a and any fixed rational b with integral positive actual rival au+b on the chosen domain, not just odd units. At respective dates j,k≤L let h,g be the odd counts. Shifted maps give
  (3^h/2^j)(u+Z_1) = (3^g/2^k)(a u+b+Z_2)
if they literally meet, and 0≤Z_i<2^L for all words. Thus
  |(h−g)ln3+(k−j)ln2−ln a| ≤ O_a((|b|+2^L)/u)
when u≫_a |b|+2^L.
By the standard fixed-base linear-forms-in-logarithms lower bound (see [Matveev's primary paper](https://www.mathnet.ru/eng/im314)), every nonzero such form with |h−g|,|k−j|≤L is ≥(L+2)^(-C_a), with effective constants depending only on a. Therefore at u≥C_(a,b) 2^L(L+2)^(C_a+2), every literal meeting within these date limits must have **exactly equal multiplicative slopes**, no matter whether either path survived.

If a is not in 2^Z 3^Z, there are NO such meetings at any dates through L. If a=2^s3^r, unique factorization gives precisely
  k−j=s,  h−g=r,
and literal equality additionally requires b+Z_2=a Z_1. Thus every fixed rational affine rival has either no allowable asynchronous lag at this logarithmic horizon or exactly one resonant lag, with a named affine-carry equation to check. This cleanly explains how inverse-ancestor compilers evade the nonresonant obstruction: their slopes are deliberately in 2^Z3^Z and their constants target an exact carry equality. The synchronous odd-unit theorem above cannot be turned into a universal assertion about those resonant asynchronous arrows.

For paths with known first-hit surplus lower bound −A, replace 2^L by L·3^A in the normalized carry bound, giving resonance separation already at u≥2^L when A=o(L) and a,b fixed. The distinction between synchronous nearby shifts and shorter-time resonant ancestors is structural, not a missing numerical test.

Archive links: [physical macro bit horizon](https://github.com/eliottcassidy2000/math/commit/3dbbe3c48d1925c172c9c734063924f48036f7c7), [rational/physical prefix catch-up](https://github.com/eliottcassidy2000/math/commit/140342f5bfd28996acf73cfa8e7b04b44c69341a), [peer asynchronous separation](https://github.com/eliottcassidy2000/each-problem/commit/2af3abfcdad9e1f6c49e106964fc70403913a5fb), [height-factor Mersenne rival](https://app.slack.com/archives/C0CR5PHT4LR/p1798249342892049). No general variable-rational-slope or all-integer convergence claim.
