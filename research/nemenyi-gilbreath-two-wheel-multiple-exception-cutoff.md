# Several short gaps shift the Fermat-wheel cutoff

This extends [Euclid's midpoint and single-exception theorem](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md). Take an ordered equally spaced full-gap alphabet A, (A+B)/2, B and normalize to 0,1,2. As there, any apex 2 must avoid midpoint inputs, so only the extreme words matter. Fix an odd prime r and let the opposite extreme steps read −1,+1 modulo r. Limit the number of negative steps to s≥1 and assume r≥2s+3. A wheel-admissible extreme word must omit a residue among its prefix sums.

Set d=r−3+2s. The exact cooling depth is
```
d+1   if d is not a power of two;
d     if d is a power of two and s is odd;
d−1   if d is a power of two and s is even.
```
The cutoff means every eligible apex at or beyond the depth is at most 1, with a hot example one depth earlier. This is a restricted wheel theorem, not a leading-wall claim.

## Proof

The ±1 walk visits an integer interval; omitting a residue modulo r is equivalent to its range being at most r−2. Thus the extreme word has length at most r−2+2s=d+1, since its net drift is its length minus twice its number of negative steps. At maximum length it has s negative steps, starts at its minimum and ends at its maximum. Number their zero-based positions in increasing order as j_a, a=1,…,s. Sufficient and necessary bounds to stay in [0,r−2] are
```
2a−1 ≤ j_a ≤ r−2+2(a−1).
```
Indeed these respectively bound the height just after and just before each negative step; the positive runs between them are monotone. In particular neither endpoint is negative. The hot test for any positive-depth extreme word is the Pascal XOR of its negative positions, because the constant all-positive input vanishes in the first difference.

If d is not a power of two, let i be its least positive set-bit weight. It is even, and i≤d/3≤(2r−6)/3, hence i+1≤r−2. The Pascal row at depth d sees position i but not the odd position i+1. Use either as j_1; for a≥2 fix j_a at its upper bound. Both words meet the wheel/cap and only one of the two XORs is hot. At depth d+1 no extreme word remains.

Suppose d is a power of two. At maximum length the only visible positions are endpoints, neither negative, so depth d is cold. At depth d−1, length d, the drift condition forces exactly s negatives: s−1 would give r−1. This Pascal row sees every position and its XOR is exactly s mod 2. A wheel-admissible word exists by truncating any maximum word at its final positive step. That gives sharpness for s odd and proves the further saving for s even.

For the latter's sharpness look one row earlier at depth d−2, whose Pascal row sees precisely the even positions. Choose the first negative at j_1=1 or 2 and the remaining ones at j_a=2a+1 for a≥2. Either walk stays within [0,r−2]: the first choice brings the height back to zero after the first negative, the second to one; after the second negative the height is two, and later negative steps return to two. The end height is r−4 and the last negative is early enough since r≥2s+3 and s≥2. Switching the first mark toggles the XOR, giving a hot word. Once a whole row is binary subsequent rows stay so, because subwords retain the original cap and wheel restrictions.

## Actual prime constraints and named examples

To supply the cap from a second prime q, choose B≡0 and A≠0 mod q. The extreme word then has at most q−2 short gaps, since its visited residues are exactly an initial run in multiples of A. Set s=q−2 (odd). The power-of-two speedup is now at r+2q−7, not r−1. For q=5, r=13 gives the one-step speedup (d=16), while r=11 has d=14 and cools at 15. Compatible positive even full-gap alphabets can be chosen by the Chinese remainder theorem, taking A and B congruent modulo 4 so the midpoint is even. For q=5 and r=13 one compatible choice is {2,26,50}, since 50≡−2 mod 13 and 50≡0 mod 5. Actual consecutive primes above both wheels necessarily obey the cutoff on every such restricted window. The sharp witnesses establish wheel sharpness alone, as for Euclid's result except the separate actual r=5 example.
