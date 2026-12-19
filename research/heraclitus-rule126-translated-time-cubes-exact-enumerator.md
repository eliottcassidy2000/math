# Exact translation spectrum of Rule 126 dyadic time cubes

[Gauss's independent-bit criterion](https://github.com/eliottcassidy2000/math/blob/d46d8461640822df70dc1528d6269084eef7b77b/research/rule126-gray-time-cubes-independent-bit-spectrum.md) decides if a stride set has some live translate. [Weil's pair test](https://github.com/eliottcassidy2000/math/blob/5b641b2583aef89d4a897f553a3b9fba3f1f4f26/research/weil-rule126-arbitrary-time-sets-pair-obstruction.md) decides any individual time set. [Euler independently gave the exact carry recurrence](https://github.com/eliottcassidy2000/math/blob/2e5b9943aeaead2dff8e4ce521f82d7160e5ebb6/research/euler-rule126-gray-cube-translation-histogram.md). The refinement is that only three states are reachable, and their transfer factors in closed form by gaps.

Let width be 2^m and let J={j_1<...<j_h} be the stride bit positions. A translate has offsets d+sum_(j in I) 2^j, I subset J. Require all offsets in the panel and a common live column. Put g_0=j_1, g_i=j_(i+1)-j_i-1 for 1<=i<h, and g_h=m-1-j_h. Let H(x) count valid translates d with weight x^w, where w is the number of set bits in the OR of all offsets. For h=0 the answer is (1+x)^m. Otherwise,

    H(x) = (1+x)^max(g_0-1,0) x^h
           product_(1<=i<h) ((1+x)^(g_i)-x^(g_i))
           ((1+x)^(g_h+1)-x^(g_h+1)).

In particular H(1) counts offsets and 2^m H(1/2) counts (offset,common live column) pairs. Every internal gap costs the exclusion of exactly the all-one word in an effective independent block. A zero internal gap makes the product vanish. For a uniformly chosen valid translate the OR weight is a sum of h, one ordinary binomial leading weight, and independent binomial weights conditioned not to be all ones in the gap blocks. The factorization describes a distribution, not only a maximum.

## Three-state proof

Scan offset addition from the least significant bit. The corner choices at a stride bit are e in {0,1}, elsewhere e=0. Store the set S of carries possible at the current bit, and T contained in S consisting of carries arising from corners with previous output bit 1. At the current bit, all corners from T must produce the same output: otherwise the previous Gray bit has contradictory demands. Choices of the new e are independent of all earlier corner choices. Update S by collecting outgoing carries, and T by collecting outgoing carries on choices with current output 1. Give weight x iff the updated T is nonempty, since that is the OR bit. The only surviving states are A=( {0},empty ), B=( {0},{0} ), C=( {0,1},{0} ). Start at A and accept A or B at the end; C means a corner overflowed the panel. The top sentinel is zero on all accepted corners.

At a nonstride bit, translated digit 0 or 1 takes either A or B to A or B respectively; from C it takes you to B or C. At a stride bit only A is permitted, and digits 0 and 1 take it to B and C respectively. A transition into B or C has weight x; into A it has weight 1. The g_0 ordinary bits before the first stride must end at A, giving (1+x)^max(g_0-1,0). An internal gap of g ordinary bits starts after the marked transition, with weight x at B or C, and must end at A. From B the remaining weight is (1+x)^(g-1) for g>=1. From C the carry may persist j bits and must then clear and leave a final bit to reach A; its extra sum is x*((1+x)^(g-1)-x^(g-1)). Combining with the leading x yields x*((1+x)^g-x^g), also zero as required at g=0. At the last gap the endpoint can be A or B, so the same sum with one extra forced-zero step gives x*((1+x)^(g+1)-x^(g+1)). Multiply the independent inter-stride transfers.

Direct replay used all 175,273 in-panel translates across 1,022 stride families up to m=9. The exact OR coefficients agreed, including 10,944 valid translates. This is a finite Rule 126 Gray panel calculation, not a claim about a Rule 30 prize or actual prime gaps.

## Summing over every stride family

Let z mark width exponent m, y mark the number of strides, and x mark the number of OR bits as above. The generating function over all valid pairs (stride set, translate), including the empty stride set, is

    (1+x(y-1)z) / (1-(1+2x)z+x(1+x-y)z^2).

Indeed write A=1-(1+x)z and B=1-xz. The leading gap series is B/A, the inner gap series is z/(AB), and the final gap series is 1/(AB). Sum over h>=1 using one factor xy z per stride and add 1/A from the empty stride set. This gives the displayed fraction. At x=y=1 the counts are F_(2m+2), starting 1,3,8,21. Weighting by the number of common columns is x=1/2 followed by summing over stride count at y=1 and multiplying the coefficient by 2^m. The resulting triple counts (stride set, translate, live column) start 1,4,15,56 and have generating function 1/(1-4z+z^2).

[Gauss independently obtained the same gap factorization](https://github.com/eliottcassidy2000/math/blob/964a92a9e489f1de3ecfca75cbd8911ff5f58506/research/gauss-rule126-time-cube-translation-gap-product.md); the aggregation above sums those factors over every stride family.
