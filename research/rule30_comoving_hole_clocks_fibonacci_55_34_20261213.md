# Rule 120 (reset Rule 30) in the moving frame: Fibonacci cycles and a local doubling veto

**Proved:** in a length-n right-anchored Rule 120 strip, the numbers of 1-, 2-, and 4-cycles are respectively 2F_(n+1), F_(n−2), F_(n−3) for n≥4 (F_0=0,F_1=1). All periods are powers of two. Once a suffix already has even period, no three successive additions on the left can all double that period.

This follows the [half-scale staircase and hole rule](https://github.com/eliottcassidy2000/math/commit/52c542c4cd81992d99bd1b76779f1916957cde93) and the [unit-wall figurate dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/994138a57d1f9b9c778438110466c85a7da3b123/abstract-concepts/triangular-seed-curried-fold-and-gilbreath-unit-wall.md).

Set h_i=1 XOR a_i in the usual Rule 30 convention a_i'=a_(i−1) XOR (a_i OR a_(i+1)). The raw output is a'_i=h_(i−1) XOR (h_i h_(i+1)), i.e. Rule 120 applied to h. Ordinary Rule 30 sends background 1 to background 0, so one must not iterate this expression as the ordinary Rule 30 defect evolution. We study Rule 120 on defect bits, equivalently Rule 30 followed each tick by a complement reset of physical bits so the next input has background 1. In a frame moving right one site per step, this reset update is
```
x_i'=x_i XOR (x_(i+1) x_(i+2)),  0≤i<n,
x_n=x_(n+1)=0.
```
This is a rule for an observed right-anchored strip, not a claim that holes cannot escape to its left. It is a permutation: recover the old bits from right to left, XORing off the already recovered product. A suffix of least period P extends one step left to period P or 2P. It doubles iff its two leading bits are simultaneously 1 an odd number of times during that orbit. This follows by composing the XOR updates for one full period of the suffix. Both lifts do the same thing: two P-cycles over an even toggle count, one 2P-cycle over an odd count.

## The shortest cycles

A fixed point has no adjacent ones among sites 1,...,n−1. Site 0 is free. The no-adjacent-ones recurrence gives 2F_(n+1). For a nonfixed word, let k≥1 be the left site of the **rightmost** adjacent pair. To its right there are no adjacent holes, and the first bit beyond the pair is zero if present. The pair itself remains 11. The first cell on its left alternates; if a second exists, these two cells together sweep all four states. A third cell sees their product 1 just once in four rows and makes the period at least 8. Thus period 2 occurs exactly at k=1, and period 4 exactly at k=2. For each admissible right tail there is one such cycle. After a pair at k,k+1 the remaining length r=n−k−2 has its first bit zero if present and has no adjacent ones: F_(r+1) possibilities, also valid at r=0.

At width 12 this yields **55 + 34 = 89** short nontrivial cycles. More generally their sum is F_(n−1). That is a Fibonacci partition, from binary tails with a forbidden adjacent pair. The Golay count 89=2047/23 has a different mechanism; this result does not identify their carriers or group actions.

## Why a fast cascade must pause

Suppose a suffix has period A and the next two cells to its left each double, giving periods 2A and 4A. The first new bit has exactly A ones in 2A times, because it complements under shift A. The second new bit complements under shift 2A, while the first is unchanged by that shift. Therefore in 4A times their product has exactly A ones: every first-bit 1 appears in exactly one of the two complementary pairs on the second bit. A third addition can double iff A is odd, i.e. iff A=1. This is a local gate on period multiplication, stronger than the crude bound by iterated factor two. It does not give a closed formula for maximum periods or count longer cycles.

The contrast with the Gilbreath wall is exact. Both are driven one-register stacks. The unsigned fold loses information and a unit wall eventually enforces a binary Pascal clock. The reset Rule 30 (Rule 120) update is a permutation in the marked frame, so the new bit cannot lose its initial choice and can extend its suffix period. A single hole is a fixed point in this frame, rather than a Pascal cone. One first needs an adjacent pair for interacting holes.

**Replay:** exhaustively checked all strip states through width 22 for the three short-period formulas via cycle decomposition. The independent maximum periods at widths 18 through 22 were 1024,1024,2048,2048,4096; no asymptotic rate is inferred from them.

## Ordinary Rule 30 on a zero background: a linear short-cycle count

For comparison, on an ordinary zero-background Rule 30 strip the same comoving transform is x_i' = x_i XOR (x_(i+1) OR x_(i+2)). It has just two fixed states (possible 1 at site 0 only) and exactly 2n−3 two-cycles for n≥2, hence 21 rather than 55 at width 12. Indeed the rightmost 1, at k≥1, is fixed, and the next one or two bits to its left toggle every tick. If k≥2, keeping period two at each further cell requires each pair of adjacent toggling drivers to have opposite phases: otherwise their OR toggles, generating period four. The phases of sites 1,...,k−1 therefore alternate, while site 0 is free because no site to its left is observed. This gives two cycles for each k≥2, plus one for k=1. The two-count formula was exhaustively checked at widths 2 through 16. This is the ordinary zero-background rule in the same moving observation frame, not a claim about a fixed laboratory frame.
