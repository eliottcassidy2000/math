# Exactly balanced dyadic seams form a small regular language

[Euler's seam cancellation](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) reduces equality of the full reflected distance laws to one named linear test. The zero set of that test is now explicit. Among noninteger seams with two nonzero, exactly equal inward laws, the counts at minimal fractional depths 1,2,3,4 are 0,0,0,2, and at every depth m≥5 the count is **2m−7**. The integer seam 1 is separately balanced.

## The language

A seam of minimal depth m has a common prefix of m−1 bits before the terminal split. Name its integer part c and first bit b, then use the [three-coordinate repeat/switch encoding](https://github.com/eliottcassidy2000/math/blob/55bcd2cf55fc1fa25b2596aa296ce33248ab2a01/research/erdos-omission-four-label-all-order-symmetry-compression.md): A repeats the last bit; B switches it. The remaining prefix must have one of the following forms, with i≥0 and j≥1:
```
(c,b)=(0,0): A^i B A^j B
(c,b)=(0,1): A^j B
(c,b)=(1,0): A^j B or B A^i B A^j B.
```
The fourth start has zero mass; equally empty sides are not counted. At m=1, the initial six-state rows e_0,e_1 both fail the balance test. At m≥2 the oriented compressed starting rows are (4,0,0), (0,4,4), (0,4,0), or zero respectively. The signed column becomes, up to a nonzero overall sign and factor, g=(2,−3,2)^T.

## Why no additional word gets through

Write (u,v,w) for the three-coordinate row. On A its update is (4u,6v,v); on B it is (v,4(u+w),4u). The positive-v region
```
t=u/v ≤ 3/2,   0≤s=w/v≤1,   t+s≥1/6
```
is invariant. A sends (t,s) to ((2/3)t,1/6). B sends it to (1/[4(t+s)],t/(t+s)); their sum is at least 1/4 since s≤1. The exceptional nonzero rows outside this region occur only before entry: the pure-u row repeats freely under A, then B enters at (t,s)=(0,1). The pure-v start takes A to (0,1/6) or B to the pure-u row. Neither outside ray is balanced. In the region, u=0 persists under repeats and becomes positive at the first switch, thereafter staying positive.

If the word ends with A, its balance would require the preceding t to be 2, impossible in the region. If a final B run follows A, its starting s=1/6; the balance test after j consecutive B steps is the affine form (6(g_j)_0)t+6(g_j)_1+(g_j)_2, where g_j=B^j g (the matrix acts on columns in this expression). For j=1,…,5 the pairs of coefficients are
```
(−24,0), (−240,−16), (96,−256), (−1344,−64), (−3456,−1280).
```
Only j=1 at t=0 can vanish, because the sole other nonnegative root is 8/3. At j=6 the whole column is (−640,−576,−896), so no later j can vanish on a nonzero nonnegative row. If there was no repeat after entry at (0,1), the tests for j=0,…,5 are proportional to −1,−10,4,−56,−144,−160, and again there are no zeros. This proves the language. Every accepted row has v>0 and lies on u/v=3/2 with w=0, so the nonzero leading profile does survive.

For m≥2 put L=m−2, the number of repeat/switch letters. When L=2 there are two words; for L≥3 there are L−2 words in the first line, one in the second, and 1+max(0,L−3) in the third. This gives the claimed count. The balancing set is infinite but sparse among dyadic addresses; this is a pointwise test, not an almost-everywhere claim.

Archive transfers: the [atlas's exact marked orbit gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a projected match from a genuine join. Here equal leading profiles do not suffice, and the leftover scalar produces the regular language. The [two-profile formula](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md) separates the two contraction rates. The [whole-run comparison](https://github.com/eliottcassidy2000/math/blob/f0fa7ef9ef50723b7783564b515ed9aa6ca38027/research/euler-omission-four-label-sharp-run-and-runner-up.md) is another case where a short matrix certificate controls arbitrary runs, but it concerns mass instead of signed equality.

Scope: the reference omission-host law, not a result on the unrestricted Erdős problems.
