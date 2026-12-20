# Two small primes kill the top cap-six height by depth three

The [prime-gap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-first-odd-height-beyond-the-direction-bit.md) distinguishes a marked interior cone from the wall at 2. Here the [cap-six wheel](https://github.com/eliottcassidy2000/math/blob/70ffe9a9b8af0121422e32f047d86269efe03c24/research/littlewood-gilbreath-cap-six-shadow-rejection-mod210.md) has a separate, alphabet-wide integer consequence independent of the Euler condition. Use the half-gaps of prime sites all greater than 5, with every half-gap in the block at most H. For H>=3:

* At positive depth the height is at most H-1.
* If 3 does not divide H, depth two and every subsequent depth have height at most H-2.
* If H is 6 mod 15, depth three and every subsequent depth have height at most H-2.

Thus at H=6 every cap-six prime block cools to height at most 4 by depth three, globally over all positions. The bound on when height 5 disappears is sharp: 197,199,211,223 are consecutive primes and have half-gaps (1,6,6), giving first row (5,0) and apex 5 at depth two. Their adjacency can be checked by trial division through 13.

## Proof

All original entries lie in [1,H]; first differences lie in [0,H-1], and the maximum never increases. To equal H-1 at any later step the parents must be exactly 0 and H-1. At depth one the only height-(H-1) words are (1,H) and its reflection. A depth-two height-(H-1) word must therefore be of the form (1,1,H), (1,H,H), or a reflection: the equal adjacent pair produces zero. The first kind has three consecutive marked positions in arithmetic progression of difference 2, hence a multiple of 3. The second kind has offset set, in half-gap coordinates, (0,1,1+H,1+2H); it exhausts mod 3 whenever H is nonzero mod 3. Using half-gap coordinates is legitimate since actual offsets are these numbers times 2, a unit modulo odd primes.

For depth three only (1,H,H,H), (H,1,H,H), and their reflections can survive the mod-3 test at depth two: appending an entry a to (1,H,H) requires the neighboring depth-two row to be zero, namely |H-a|=0; prepending a requires ||a-1|-(H-1)|=0. When H is 1 mod 5 both types exhaust all five classes via their five offsets, (0,1,1+H,1+2H,1+3H) and (0,H,H+1,2H+1,3H+1). Together with the mod-3 test this gives the stated 6 mod 15 result. Reflection preserves residue coverage. All subsequent rows use pairs from the cooled row.

For cap six, there is an additional exact simplification of the remaining high-path problem. At depths at least three every cell is in [0,4]. A 4 can then move to the next row only by meeting a zero, and has a unique parent of height 4. Hence every deeper surviving 4 has already spent its entire subsequent allowance at depth three: after that point there are **no positive siblings**, not merely at most two. At depth at least three the height-four indicator is the XOR of the parental height-four indicators, gated by the requirement that the other parent be exactly zero when just one is high. This does not imply a uniform cap-six bound below 4, nor prove anything about unrestricted gaps or the leading Gilbreath wall.
