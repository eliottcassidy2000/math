# The exact mass of all-one Pascal lifts by a weighted dyadic recursion

**PROVED.** For a binary word z of length L+j, require its j-th adjacent XOR difference to be the L-term all-ones word. Put q equal to the least power of two at least j, and assume L≥q−j and j≥1 with L≥1. The minimum possible Hamming mass is computable by a recursion using **O(q)** arithmetic operations, rather than a table over the q−j omitted checks. If the length L+j is a multiple Nq of q, the minimum is
```
N · 2^popcount(q−1−j).
```
When j=q, handle this endpoint separately: the q residue chains alternate and the exact minimum is the sum, over those chains, of the floor of half the chain length. The displayed formula and the valuation recursion below are for j<q.

This generalizes the all-one near-dyadic example of [Riemann's omitted-check algorithm](https://github.com/eliottcassidy2000/math/blob/508c168ac17de4096facc96c2d4a1c45342f36f7/research/riemann-gilbreath-pascal-lift-exact-syndrome-mass.md) and builds on [Cauchy's rounded residue chains](https://github.com/eliottcassidy2000/math/blob/9e5e62022ffe2a6b2cadd67937061cd61edb5202/research/cauchy-gilbreath-pascal-lift-residue-chain-mass.md). All-one old words make the rounded mass bound zero, but the actual mass can grow linearly with length.

## Why the missing checks become one exact valuation

Write S for cyclic shift. If j<q, applying q−j more adjacent XOR differences to the all-one word yields zero. In the lift this says z_i=z_(i+q) wherever both are defined. The q phases therefore carry nonnegative costs w_r equal to their multiplicities in length L+j.

On the q-cycle the equation (I+S)^j z=1 holds at every phase: it holds on the first L positions where it is given, and its discrepancy satisfies the monic recurrence (I+S)^(q−j) w=0 on the cycle. Indeed (I+S)^q=0 there and the additional difference annihilates 1. The first q−j zero checks therefore propagate across the cycle. This is why the hypothesis L≥q−j suffices.

Identify a phase word with its polynomial Z in F₂[X]/((1+X)^q), by choosing the cyclic shift convention compatible with multiplication by X (using the opposite convention merely multiplies the equation by a unit that fixes the all-one word). The all-one word is (1+X)^(q−1). Thus (I+S)^j z=1 holds iff the (1+X)-adic valuation of Z is **exactly k=q−1−j**: its leading valuation coefficient can only be one in F₂. Higher coefficients are unrestricted.

## Weighted recursion for an exact valuation

Split a length-2s phase word into halves U,V, so Z=U+X^s V.

- If k<s, reducing modulo (1+X)^s makes X^s equal one; the necessary and sufficient condition is that U+V has valuation k. A one in U+V costs the cheaper of the two physical positions, and a zero costs zero. Recurse with the coordinatewise **minimum** of the two weight halves and unchanged k.
- If k≥s, divisibility by (1+X)^s requires U=V, and then Z=(1+X)^s V. Recurse with the coordinatewise **sum** of the weights and k−s.
- At length one exact valuation zero requires that bit to be one.

This recurrence is exact also with arbitrary nonnegative phase costs, and it reconstructs a witness by reversing the choices. Equal weights double precisely at the 1 bits of k. Unequal weights, including a truncated last period, are handled directly without assuming a minimum-weight solution must use favorable phases.

For j=3, L=13, q=4 and k=0: four complete periods force mass 4 despite a zero rounded bound. For j=9, q=16, k=6: a lift of length 16N requires exactly 4N ones, even though seven extra checks were lost by rounding. This concerns binary lifts on a common interval and gives no general binary-entry or prime-renewal theorem.
