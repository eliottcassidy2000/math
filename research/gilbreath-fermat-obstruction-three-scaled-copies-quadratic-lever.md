# Fermat's Last Theorem separates scaling one switch from combining several

Fix a nonzero distinct-site switch polynomial U(W), with first nonzero term t(W−1)^k, k≥1. Restrict the repair menu to one signed translated integer dilation of this **same** switch in each separated slab. To produce a quadratic lever at grade k+2 while leaving all earlier grades fixed, three slabs suffice at local grade two, but are **impossible for k≥3**, even with unequal spacings. Four slabs always suffice at all k. This is a restriction on a single scaled stencil, not on the genuinely different local masks in the [three-slab ideal-support constructions](https://github.com/eliottcassidy2000/math/blob/783633d5dcba399cd3b0c8fa847ac35f2f625138/research/littlewood-gilbreath-three-slab-quadratic-lever-minimum-flips-widths.md).

## Exact Fermat reduction

A translated dilation W^b U(W^a) has first nonzero grade k with coefficient t a^k; translation has no effect on it. With three participating slabs the grade-k cancellation is
```
ε₁ a₁^k + ε₂ a₂^k + ε₃ a₃^k = 0
```
for signs ε_i=±1 and positive integers a_i. Rearranging yields a genuine Pythagorean equation for k=2 and the [Fermat equation](https://annals.math.princeton.edu/1995/141-3/p01) for k≥3. No shifts or spacing choices can fix that failure. Two participating copies would need equal scales and opposite signs; before grade k+2 their grade k+1 difference then forces equal translations, impossible for separated supports. Thus fewer than four slabs cannot implement the quadratic lever in this restricted model at k≥3.

For an explicit grade-four construction (k=2), take U(W)=1−W−W²+W³. Use the 3–4–5 scales in the following order:
```
U(W³) − W^(16D+5) U(W⁵) + W^(25D+11) U(W⁴).
```
For integer D≥2 the three masks fit into disjoint 24-slot slabs starting at 0,16D,25D. Grades zero through three vanish exactly and grade four pays 3600D²+3600D+780, with twelve distinct moved sites. The leading weights 18,−50,32 satisfy both the Pythagorean cancellation and their weighted center equation at (0,16,25). The small shifts (0,5,11) cancel the remaining third-grade offset. With *equal* spacing the three leading weights would have to be proportional to (1,−2,1), which is impossible using a single scaled switch even at k=2, as it would require a squared dilation ratio of 2.

For four slabs the exact construction is
```
(Wᴰ−1)(W^(2D)−1) U(W).
```
The four translated copies have signs +,−,−,+ and are disjoint once D exceeds the footprint. The leading term at grade k+2 is 2D²t. This is the smallest slab count for the pure-dilation construction at k≥3.

## Interpretation

The transition is not an analogy based on the labels three and four. A three-copy repair is literally a sum of three integer powers, because dilation acts on the first nonzero Newton coordinate by a power. Pythagorean lengths supply the first nontrivial solution; beyond squares the fourth slab, or a genuinely different local stencil with an independent amplitude, is necessary. This does not constrain the existence of additional Fermat primes or realize any frozen signs on prime gaps.
