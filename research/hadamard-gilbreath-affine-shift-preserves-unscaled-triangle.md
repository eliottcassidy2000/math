# A shear repairs the wheels without scaling the difference triangle

[Euclid’s minimum dilation](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md) makes a hot word admissible using multiplication. Allow also adding the same b to each gap. If original offsets are S_j, the affine repair is S'_j=λS_j+bj. All absolute-difference rows after the seed are multiplied by λ, **independently of b**. Thus pure shifts preserve the literal triangle after row zero.

## Exact affine criterion

For each prime p up to the number of endpoints let A_p consist of slopes u for which {S_j+uj mod p} fails to cover F_p. At a prime not dividing λ, precisely the slopes b/λ∈A_p work. At a prime dividing λ, one can choose b≡0 to collapse the offsets. Consequently the least positive λ for which *some* shift works is exactly the product of primes with A_p empty. For every other prime prescribe a permitted slope and glue by CRT; a sufficiently large representative makes gaps positive. For tapes starting with even gaps, the required even shift is the p=2 condition (and may always be prescribed when λ is even). The criterion makes no primality claim.

## The 16-gap test

Take the unscaled extremes 2,50. A binary extreme word has hot depth-15 apex 48 iff the number of short marks is odd: Pascal's row 15 modulo two has all entries odd. A midpoint anywhere would preclude a hot apex, since the cone maximum can reach 48 only when both child cones contain no midpoint, by induction. Shifting by zero or two leaves both gaps in one nonzero mod-3 class, covering that wheel as soon as two gaps are taken. The smallest even nonnegative shift allowing an all-wheel hot word is **4**. The resulting palette is {6,30,54}; for example the short marks (2,3,4,7,8,10,12) among 16 gaps give a hot word. Exactly **402** binary extreme words pass all wheels and stay hot at depth 15 for this shift.

If insisting on exactly three short marks and retaining only words that passed the original mod-5 and mod-13 tests, the least even nonnegative shift is instead **10**, with exactly **36** survivors. Example (0,5,10) yields {12,36,60}. Its span is 816, versus 1968 for a three-short word in the scale-three palette. This does not assert that the *old proof of a universal cutoff* applies after rephasing the wheels: the conclusion is an unscaled all-wheel witness. Under Dickson and the usual intervening-composite CRT guards these are candidates for consecutive-prime witnesses, not claimed observed blocks.

Replay all 2^16 extreme words, using primes [2,3,5,7,11,13,17]. Count odd masks for shift 4 where all prime sets are proper. For the constrained case use the 560 three-mark masks and test original wheel legality at 5 and 13 before shifting; for b=0,2,4,6,8,10 the surviving counts are 0,0,0,0,0,36.
