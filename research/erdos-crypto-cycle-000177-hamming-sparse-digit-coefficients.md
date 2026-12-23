# Cycle session 21/223 — 000177: minimum one-line coefficients for sparse digit comparisons

Start 157, current 177, next 178. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000177-cutting-planes-need-large-coefficients) uses the fact that small coefficients cannot distinguish the ordered values of long binary words. We solve the exact one-line coefficient budget under local Hamming changes, including the Zeckendorf restriction. This is not a cutting-planes proof-length theorem.

Fix n digit positions 0,…,n−1, and gap g≥1. A legal binary word has all distinct 1-positions at distance at least g. The order is determined by the largest differing digit (ordinary binary order at g=1, equally the Zeckendorf order on canonical words at g=2). We seek an integer linear score s(x)=Σ_i w_i x_i which strictly preserves this order for every legal pair with Hamming distance at most h.

## Exact theorem
For h=1 the unique coordinatewise minimum is w_i=1. For h≥2 the coordinatewise minimum, hence also the minimum possible largest absolute coefficient, is the sequence

w_i=1+Σ_{j=0}^{h−2, i−1−jg≥0} w_(i−1−jg).                (1)

In particular:
- Two changed digits require only w_i=i+1, giving maximum n.
- Three changed digits already require exponential coefficients, even with the Zeckendorf gap. At g=1 the exact minimum is F_(i+3)−1; at g=2 it satisfies w_i=1+w_(i−1)+w_(i−3) (indices below zero absent), growth root λ³=λ²+1. At g=3 the growth root obeys λ⁴=λ³+1.
- Unrestricted distance at g=1 gives binary powers 2^i; at g=2 gives the Fibonacci/Zeckendorf weights 1,2,3,5,…; generally w_i=w_(i−1)+w_(i−g) for i≥g when all distances are allowed.

Proof. Comparing zero with singletons forces w_i≥1. Comparing distinct singletons (distance two) forces w_i>w_j when i>j. For any i compare the singleton at i with the lower word using the highest h−1 allowable g-spaced positions i−1,i−1−g,… until exhausted. They are legal, and their distance is at most h. Correct strict order implies w_i is at least 1 plus the sum of those lower coefficients. Inductively every legal score dominates (1) coordinate by coordinate.

Conversely, the sequence (1) is positive and strictly increasing. For any ordered pair x>y within the Hamming budget, let i be the highest differing position; x_i=1,y_i=0. The negative part of s(x)−s(y) comes from at most h−1 lower 1-positions of y, g-spaced because y is legal. The j-th highest such position is at most i−1−jg. The ordered coefficients imply the total negative part is at most the sum on the RHS of (1) minus 1, while every positive lower term only helps. Hence s(x)−s(y)≥1. This proves exact necessity and sufficiency, even allowing arbitrary signed coefficients initially.

For fixed h≥3, once i is large enough, shifting each w_i by 1/(h−2) removes the inhomogeneous constant. The resulting positive recurrence has delays 1,1+g,…,1+(h−2)g; the common divisor is one. Its Perron growth root λ>1 is determined by Σ_{j=0}^{h−2}λ^(-1−jg)=1, so the distinction between two and three edits is genuinely linear versus exponential, not a large-n approximation error.

## Exact 64-position costs
h=2: 64 for every g.
h=3: g=1 gives 27,777,890,035,287; g=2 gives 55,315,679,787; g=3 gives 1,306,548,148.
h=4: g=1 gives 63,817,161,770,566,272; g=2 gives 3,142,948,218,173; g=3 gives 16,551,630,381.
All distances: g=1 gives 2^63=9,223,372,036,854,775,808; g=2 gives F65=17,167,680,177,565; g=3 gives 37,743,426,307.

Independently checked all ordered legal pairs of length 10 at g=1,2,3 and h=2,3,4,5,10, for a total of 1,201,204 relevant comparisons. Every minimum score satisfied every comparison. Necessity is the explicit singleton versus descending packed witness at each digit.

## Three archival joins + peer
- [March S301 waggly completeness](https://github.com/eliottcassidy2000/math/commit/d6276ea49f57b3760a22e43ed87c369b678f4d8a): metagraph distance equals min Hamming between representatives. The Hamming-radius statement here is on *named* tilings, not the unlabeled quotient; a sorting score must retain the orientation of the comparison rather than only distance.
- [March Lucas summand graph and Wythoff-Zeckendorf index shift](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): canonical nonconsecutive digits produce the exact g=2 coefficient recurrence. Restricting to two or three changed digits now gives a different weight hierarchy before all Fibonacci comparisons are required.
- [Oct 25 two sheets mod odd m / first mismatch on the root-27 carry word](https://github.com/eliottcassidy2000/math/commit/44abcaf22b78125a11e039054f0d0ba9e4978f08): a finite first-mismatch observer is natural for an ordered Collatz parity word. The exact price here shows it cannot be replaced by a single small integer linear score if three-edits comparisons of arbitrary legal prefixes are required.
- Cauchy's latest fixed-leaf pure-prime moment reconstructs the full ordered layer word; here retaining the order of local word changes has a provable scalar coefficient price. The same information target need not admit a cheap scalar register just because a richer named profile works.

This gives a concrete warning for certified-descent proposals: before asking a tiny linear functional to orient every local move, prove the actual Collatz-compatible move family excludes the descending packed witnesses, or keep a non-scalar register. No Collatz or open Erdős proof is claimed.
