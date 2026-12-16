# Exact ternary digit balance cannot shrink the uniform finite parity-word sieve

The [leading ternary trit identity](https://github.com/eliottcassidy2000/math/blob/83a72805196d7d56b448e9014d04270c1a5ed882/research/collatz-leading-ternary-trit-exact-balanced-count.md) and the [two-ended ballot filter](https://github.com/eliottcassidy2000/math/blob/224d9a275e8e6b8636f887831071253ee33e21c0/research/collatz-symmetric-curved-ballot-no-loglog-loss.md) see different features of a hypothetical nonrepeating signed orbit. Here is an exact obstruction to multiplying their savings. For every k and every length-k leading-trit word of the base-three rotation realized off its boundaries, there are arbitrarily far translated intervals of **exactly 2^k consecutive seeds** on which:
- every length-k shortcut parity word occurs exactly once on each rail;
- the leading ternary trits at times 0,…,k−1 are **identical for all seeds on both rails**, and equal the specified mechanical block.

In particular all the formal ballot survivors can pass the very same exact digit-balance check, even with the entire digit block supplied. This is not statistical independence and says nothing about whether these seeds lie on a single actual nonrepeating orbit.

## One interval for every word and both signs

Let α=log₃2. Fix a phase φ on the circle avoiding 0 and α under the k rotations φ−jα, j=0,…,k−1. Its distance from any of these cut points is some δ>0. Take a real center B=3^(h+φ), with h an arbitrarily large integer, and the integer interval
```
I = { ceil(B), …, ceil(B)+2^k−1 }.
```
For a signed shortcut orbit, let o_j count its odd steps before j and put A_j=3^o_j/2^j. Unrolling the affine steps in the initial normalized scale gives
```
x_j/A_j = x_0 + s Σ_(0≤i<j, x_i odd) 1/(3 A_i).
```
Every A_i≥2^(-i), so the correction has magnitude at most (2^j−1)/3, uniformly over all words and both signs. Hence for all x_0 in I and j<k the normalized height differs from B by at most 2·2^k. The ordinary log estimate now gives
```
log₃ x_j = h+φ+o_j−jα + O(2^k/B),
```
with an absolute uniform constant. For B≥8·2^k/δ the error is less than δ. The integer o_j disappears from the fractional phase, and the error cannot cross either trit boundary. The entire leading-trit block is exactly the one determined by φ−jα at all the named times. Such mechanical blocks have discrepancy less than one on every internal subinterval, since the indicator of fractional phase in [0,α) is the negative jump of floor(φ−jα).

The interval I is a complete residue system mod 2^k, and the dyadic parity address is bijective to these residues on either rail by triangular inversion. Thus all words occur in this single trit block, not merely in separately chosen translates. For a quantitative location, the k+1 distinct boundary phases {jα:0≤j≤k} leave an arc of length at least 1/(k+1); selecting its midpoint gives δ≥1/(2(k+1)). In particular one such simultaneous block can always be taken at height O(k 2^k) by choosing the first sufficiently large power-of-three lift of that phase.

This is the difference between a shared observable and an independent filter: the two are algebraically coupled through the odd-count integer in the log, which drops out modulo one. To get an occupancy gain from the leading trit one would have to keep a *same-orbit comparison between different visits or bands*, for example their [return-lag budget](https://github.com/eliottcassidy2000/math/blob/3379d0002d863330b54187d3dcd61578ad0dc3b2/research/collatz-return-lag-deep-valley-budget.md), rather than filtering the uniform initial parity bank by trit balance alone.
