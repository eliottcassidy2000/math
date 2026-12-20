# The third recurring disagreement for wrapped nested grids

For the [wrapped-default nested register](https://github.com/eliottcassidy2000/math/commit/e81d16b677ca96058aa52748199c69ac2085e63b), take any integer base B≥2, allow optimal relabeling including the default, and measure the limsup of aggregate labelwise L1 disagreement. After the [first two phase gaps](https://github.com/eliottcassidy2000/math/commit/4e9452f91b2bcf06c05cbb6a41902403f3f8e61a), the **third smallest positive value** is

    2(B³−B+1)/(B⁴+1).

In the binary case the first three values are 2/3, 4/5 and **14/17**. For base three they are 1/2, 3/5 and 25/41. Wrapped matching makes these exact phase discrepancies, with no endpoint error even at a single depth with at least two buckets.

## Sign runs exclude every intermediate value

Write x for the signed centered relative phase and u=|x|. Multiplication by B followed by reduction modulo one is the phase update. The wrapped matching formula is exactly 2u: the larger of the two adjacent overlaps can be taken for every interval by the same cyclic label shift. Let

    R2 = B/(B²+1),
    R3 = (B³−B+1)/(B⁴+1).

Here R2<R3< B²/(B³+1)<1/B. Suppose an orbit not landing on zero is eventually bounded by radius R<R3. It must flip sign, since a run of one sign otherwise expands by B each step. Immediately after any sign flip its magnitude y is at least 1−B R. If the new sign persisted for three terms, its third magnitude would be at least B²(1−B R)>R, using R<B²/(B³+1). Thus all subsequent sign-run lengths are one or two.

The update between the magnitudes y,z at the starts of consecutive sign runs is z=1−B^ell y, where ell is the length of the first run. A length-two run followed by length one is impossible below R3: since y≥1−B R, one gets z≤1−B²(1−B R), but length one requires z≥(1−R)/B. Combining forces R≥R3, contradiction. So below R3 the run lengths eventually become constant. For a constant length ell=1 or 2 the run-start map has slope −B^ell; boundedness forces its fixed point 1/(1+B^ell). These are exactly the already-known sign-alternating and two-at-a-time phases. There is no other limsup strictly below R3.

## Sharp eight-cycle

Repeat the sign-run pattern (2,1,1). The successive start magnitudes before repeating are

    (B²−B+1)/(B⁴+1),  (B³−B²+1)/(B⁴+1),  (B³−B+1)/(B⁴+1).

They satisfy the three run-start recurrences exactly; all intermediate magnitudes are bounded by R3 and the largest is exactly R3. Three sign changes reverse the signed phase after four time steps and it returns after eight. For B=2, one ordinary residue orbit is 3,6,12,7,14,11,5,10 modulo 17. It attains disagreement 14/17. This proves the third gap without assuming the second or third levels have no further equality cases. It does not change the leading entropy loss or establish a prime-count statement.