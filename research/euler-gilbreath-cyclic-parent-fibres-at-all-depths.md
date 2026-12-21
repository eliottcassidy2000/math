# Exact cyclic integer parent fibres at every depth

The [cyclic ternary and finite-depth parent theorem](https://github.com/eliottcassidy2000/math/blob/37682b096984cb5ac2fac26e4879e779abeb007f/research/shannon-gilbreath-cyclic-ternary-row-two-parent-repair.md) admits a simultaneous period/depth formula. Let binary raw period be P, let d≥3, and put a=2^v₂(P), t=min(d,a). Work with named cyclic cells, not rotations modulo equivalence. For each achievable binary depth-d row w:

* There are exactly 2^t named raw parents, hence 2^(t−1) named even transition parents.
* There are exactly 2^(t−1)−1[4 divides P and w=0] **literal integer row-two parents**.
* The image of the depth-d row has 2^(P−t) elements, and stops shrinking when d reaches a (subject to d≥3 for the literal binary description).

For odd P every target has exactly one integer parent at row two. When P≡2 mod 4 there are two at every depth d≥3. At period 8 and depth 4 there are seven parents for the zero stencil and eight for every other achievable stencil. In particular, the finite-chain count increasing with d does not continue unbounded on a named cycle.

## Exact proof

Let S be cyclic shift and Δ=1+S over F₂. On raw binary input b, the transition row s=Δb is binary; row two is the literal integer sum y_i=s_i+s_(i+1). Row three is |s_(i+2)−s_i|=s_(i+2) XOR s_i, so row three and beyond are literally binary and equal to Δ^d b at depth d. Thus on the cyclic polynomial module F₂[z]/(z^P−1), the depth-d fibre is a coset of the kernel of multiplication by (1+z)^d. That kernel has dimension deg gcd((1+z)^d,z^P−1). Factor z^P−1=(z^(P/a)−1)^a; P/a is odd, so the factor z+1 has multiplicity exactly a. The gcd degree is t. Since the transition map has kernel precisely the two constant raw words, these preimages give 2^(t−1) different transitions. They automatically have even weight and account for every allowable transition parent.

Distinct transition words can yield the same integer row-two word only when they differ by ±1 alternating at every phase, so they are the two alternating words. Both have even weight iff 4 divides P. Then their common integer parent is all ones, and their depth-d row is zero for every d≥3. This is the sole collision; subtract one exactly in that case.

## A canonical recovery panel

Knowing the complete depth-d word leaves only t−1 binary transition coordinates to specify. Indeed the transition difference is annihilated by Δ^(d−1), is even, and in the cyclic module its dimension is t−1. Every such difference also lies in ker Δ^(t−1): if d≤a use d−1=t−1, while if d>a the even condition puts an extra z+1 factor on the kernel of Δ^a. The recurrence with unit outer coefficients shows any t−1 consecutive transition bits separate the transition parents. On a cyclic lane these bits are linear reads, not necessarily physical row-two integer reads. This describes the exact retained binary seed separately from the possible alternating collision in its literal readback.

This is a finite cyclic model. It does not assert that arbitrary cyclic inputs arise from prime gaps.
