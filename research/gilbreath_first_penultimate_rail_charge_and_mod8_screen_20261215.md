# The first penultimate-rail subtraction has a cheap marked read

[Atlas: shared threshold charge](https://github.com/eliottcassidy2000/abstract-structures/blob/d723af2e6ee0ebbc0e02c96790829c9d932c5edd/abstract-concepts/two-owner-threshold-and-binary-color-stripe.md) · [Three-rail exact prequadratic screen](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md).

Use that theorem's c=1 case: k≥11 odd, K=k+1, even extra E≥2, r=k+E<binom(k,2), and the wall already pinned on the paired cone. The penultimate rail of B begins at half-defect v=1. Count only positive subtractions (a zero subtrahend never changes a height).

## Budget screen

If the first positive penultimate subtraction is at column j, then j≥3, and it charges the final B half-defect exactly
`C(k,j)=(K−j)(2^(j−1)−2)`.
Before the first subtraction, that rail's own defect is still 1: the other parent is maximal, and the neighboring right rail does not flow back into it. The subtracted full height is therefore 2^(j−1)−2, and its Pascal multiplicity in B is K−j. Every other charge is nonnegative. Consequently j must satisfy `C(k,j)≤E−b−d`, retaining the first and last zero flags' original charges. On the admissible range j≤J≤K−4 the costs increase strictly, since both the main power term nearly doubles and the multiplicity drops only by one. In particular **E<2(k−2) rules out the rail altogether**, even prior to reading anything from the array. The budget threshold is sharp for *occurrence*: set b=d=0, take the single subtraction at j=3 and every other gate plus. Then B's half-defect is k+2(k−2), and A's is a+3, within the same bound. This does not say that the color necessarily needs the rail to be realized.

Use J from the three-rail theorem if useful: any candidate satisfies `j ≤ 1+floor(log₂(2+(E−b−d)/(K−J)))`. At k=11, E=20, only column 3 is eligible. Even as far out as k=127, E=7,874 (largest admissible even E there), only columns 3 through 7 are eligible.

## A signed-height-free read, conditional on the near-dyadic screen

At each eligible rail cell j, until a first positive subtraction has occurred, its two possible **full** heights are
- plus: 2^j−2;
- first positive minus: 2.

For j≥3 these are 6 and 2, respectively, modulo 8. Thus the cheapest screen if an actual residue array is available is to read, in increasing j, only the mod-eight value at each eligible penultimate-rail cell. An observed 2 is the first positive subtraction; all 6 means there is none. Any other residue before a success rejects the assumed near-dyadic cone. These are half-gap residues 1 and 3 modulo 4. Mod-four full heights cannot separate the two branches, already at j=3 (2 versus 6). This is a conditional exact discriminator, not a claim that the true half-gap residues can themselves be propagated under unsigned XOR; beyond parity correctly computing them needs extra comparison/borrow data. Nor does this prove the wall is pinned or check all the other rails.

The dependent windows end at one fixed input-gap address, because this edge's row index falls by one as its column rises by one. The screen therefore also works against height or residue summaries already computed on that single forward diagonal, without replaying a two-parent cone. If an observed half-gap residue or full height is not available, the budget exclusion still applies outright.

The cost ordering and eligible ranges were also checked numerically over odd k=11,...,301; the inequalities above establish them for the full range.
