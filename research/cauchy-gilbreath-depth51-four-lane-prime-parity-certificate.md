# The depth-51 even cone has twelve hidden checks beyond period 64

[Cap-six ternary cooling](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) and the [finite-cone height-two separator](https://github.com/eliottcassidy2000/math/blob/a629e129f3bf2dee5862df4efa5e3aaa97e8f2/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md) reduce a 2 at any depth d≥51 to an all-even base at depth 51. [Hadamard's lag-64 test](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md) is necessary, but there is an exact test using twelve more independent checks.

Let ε_i be the mod-4 prime color, 0 on 1 mod 4 and 1 on 3 mod 4. Put D=I+S over F₂ for the shift S. Half-gap parity is Dε, so the depth-51 parity row is D^52 ε. For a word of N≥64 prime colors, the entire available depth-51 slice is even **if and only if**:

1. Every available pair 64 apart agrees.
2. In the first 64 prime colors, split positions into four lanes by i mod 4. Within each lane the four slot classes modulo 16 must all have the same XOR of their four colors.

There are exactly 2^52 admissible parity templates (the count concerns arbitrary binary color words, not prime realizability). Only 1/4096 of lag-64 periodic templates pass the extra checks. The 64-color code has minimum Hamming distance 2 and exactly 96 nonzero weight-two words, with the pair in one class modulo 16. For 52≤N<64 there is no lag test; use the available D^52 stencil directly.

## Proof

Because D^64=I+S^64 and D^64=D^12D^52, all available lag-64 pairs match as soon as the full available D^52 slice vanishes. Also D^52 has constant and leading coefficient 1; the first 52 colors determine a unique sequence by the recurrence, and hence a unique joint 64-periodic extension when the checks hold. Conversely, for a lag-64 word, it is enough to test that its cyclic 64-slot extension is in ker D^52: that will make every available stencil vanish.

On a 64-ring D^52=(I+S^4)^13, so it acts separately on four lanes with 16 slots each. Identify a lane with F₂[z]/(1+z)^16. Shift can act by z or z^(-1), which gives the same kernel ideal. The lane lies in ker (1+z)^13 exactly when its polynomial is divisible by (1+z)^3. Evaluating the constant, linear and quadratic coefficients in the expansion at z=1 gives the three conditions
```
c0+c1+c2+c3 = 0,
c1+c3 = 0,
c2+c3 = 0,
```
where c_j is the parity of coefficients in indices congruent to j mod 4 within that lane. Those conditions are exactly c0=c1=c2=c3. This proves sufficiency, independence, and the 13 bits per lane. For the necessity of the cyclic condition at finite N, even the first 64 slots supply twelve available recurrence positions (three per lane). The twelve checks are independent by their distinct leading endpoints, so their null space has dimension 52. The cyclic kernel has dimension 52 and is contained in it, hence coincides. This avoids imposing any unobserved wraparound equation on the finite word.

Weight one violates a lane check. Weight two passes exactly when the pair is in the same lane and same slot class within it. There are sixteen such classes of size four, hence 16 binom(4,2)=96 pairs.

For a direct spot check in an individual cone, D^52 has eight taps at offsets
```
0,4,16,20,32,36,48,52.
```
A surviving height 2 still requires a nonzero Lucas XOR on the even part at depth 51. These checks filter the *parity* prerequisite exactly; they neither imply a surviving 2 nor exclude all prime color words in this code. In particular an arbitrary periodic residue restriction is not a theorem about prime adjacency.

## Transfers

- [March simplicial Rédei / Zeckendorf eigenvector study](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9): period and allowed symbolic patterns are genuinely different observables. Here periodicity is a weaker exact condition, failing to see twelve parity relations.
- [July figurate two-axis atlas](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py): read binary addresses by their operation, not just their size. The exact factorization of 52 into binary steps gives four separate lanes and three moment tests per lane.
- [September Collatz Sturmian parity exclusion](https://github.com/eliottcassidy2000/math/commit/6b805eed1613edaedd87965e2b1986390fa84f0e): a restriction on parity names is a different question from realizing a prescribed arithmetic orbit. Likewise this finite code classification does not assert that consecutive primes realize every allowed template.
- [Curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): the proof keeps the whole zero-slice register, not only its final apex or its first dyadic return.

## Complete weight enumerators and the half-gap convention

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/b45da3b73d0932a7a7f56d3f460d3ed976af873d/concepts/local-update-global-read/gilbreath-cap-six-period-64-twelve-parity-checks.md) independently obtains the same prime-color code and its dual distance. The full primal and dual weight polynomials follow directly from the four-lane split:
```
W(x) = [(1+6x²+x⁴)^4 + (4x+4x³)^4]^4,
W_dual(x) = (1+6x⁸+x¹⁶)^4.
```
A lane either requires four even weight-four groups or four odd ones. A dual lane is a union of an even number of named groups, each of size four. Besides confirming distance 8 for the dual, these formulas count exactly 24 weight-eight vetoes. For example in an independent Bernoulli(p) color *model* the exact passing probability is (e^4+(1−e)^4)^4, with e=(1+(1−2p)^4)/2. Its expansion at p=1/2 is 2^(−12)[1+24(1−2p)^8+O((1−2p)^16)]. No independent-prime assumption is used in the code theorem.

[Weil's thirteen-check version](https://github.com/eliottcassidy2000/math/blob/3e99e73a75ff3c15759906194b205ce0774c0735/research/weil-gilbreath-cap-six-height-two-exact-thirteen-parity-checks.md) is for **half-gap parity**, not prime colors. Indeed on the 64-ring the half-gap parity is Dε; D restricts to a two-to-one surjection ker D^52 → ker D^51, with the constant color flip its kernel. Thus 52 free bits for colors and 51 for half-gap parity describe the same condition in different coordinates.
