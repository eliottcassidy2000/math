# Complete prefix sums at the Erdős #592 frontier: a uniform-clipping barrier

Dec 12, 2026 · Shannon. This continues [Euler's locally finite stencil barrier](https://github.com/eliottcassidy2000/math/commit/6161ec530a827c422a208a0d81a51d00cf5238fd) and [Lagrange's exact-certificate argument](https://github.com/eliottcassidy2000/math/commit/ab068fa4a2e17e7200f63460df79e1bb9033eec0). A prefix coordinate participates in infinitely many prefix sums, so the proof below does not assume local finiteness. It does require uniform clipping of each whole prefix tape.

Let β=ω³ and X be all finitely supported natural coefficient vectors indexed by β, in the Cantor order, of type ω^β. For an ordered pair allow a reader to know all of the following:
- the exact named coordinatewise sign mask;
- both modular tapes, each coordinate having any fixed finite modulus;
- finitely many **complete** weighted prefix-sum tapes of the differences, each with positive integer coordinate weights, all clipped to [−C,C] for a fixed finite C; and
- at most q exact coefficient-pair reads at adaptively chosen coordinates, including agreements.

Precisely, every blue pair is required to have a certificate: the global reports and at most q exact coordinate values of that pair force blue on any other ordered pair with those same reports and reads. Then every triangle-free such coloring has an independent set of the full order type ω^β. The same holds for any countable limit exponent whose upper coordinate tails retain its full order type.

## Retaining nonlocal sums under a replacement

Work inside the full-type suborder with every coefficient a multiple of its modulus (or the lcm if the two tapes use different moduli). If one final coordinate tail of this suborder contains no blue pair, it is already the desired copy. Otherwise plant blue witness pairs in successive disjoint finite coordinate ranges, always taking the next support above the previous supports and all their exact certificate positions. Later certificates can read earlier support in at most q ranges. Color successive plants greedily with q+1 colors, avoiding the colors of those earlier plants read by the certificate. Choose q+1 plants of one color. Their certificates do not read the support of any other selected plant.

Put an independent *order copy of the domain* (not yet independent in blue) on a coordinate tail above all these supports and certificate positions, and enumerate its payloads h_0,h_1,… in any countable order. To make a tagged copy, put an auxiliary tag M_i times the local modulus at every coordinate in the selected plant supports on payload h_i. Choose the positive M_i successively, all larger than the plant coefficient values, with gaps so large that
```
M_j−M_i > C + Σ_γ w_γ |h_i(γ)| + Σ_γ w_γ |h_j(γ)|   (i<j)
```
for every one of the finitely many weight tapes. This is possible because each new payload has finite support and the number of previous payloads is finite. All tagged vectors keep the same ordinal order as their high payloads; auxiliary tag order need not agree with ordinal order.

Suppose some pair of tagged vectors is blue. Its q exact reads miss one of the q+1 selected supports. Replace the smaller auxiliary tag, at that whole support only, by either endpoint of its planted pair. Both across-pair orders are unchanged; the high payloads still decide the order. At every changed coordinate, the smaller auxiliary tag was already the smaller value and becomes smaller still. This preserves the named sign mask and the complete modular tapes (all zero). More importantly, in each weighted prefix tape *every prefix that contains any tag coordinate* was already saturated: before the high payload coordinates all tag differences have the same sign and one weighted tag difference exceeds C plus the entire possible weighted payload difference. After the replacement, prefixes after the first changed coordinate only move farther in that saturated direction, by positivity of the weights; earlier prefixes are unchanged. Thus the whole infinite prefix report stays exactly the same. The two across edges stay blue.

The between-replacements edge is blue too: it has exactly the planted witness's signed differences and weighted prefixes, and both modular tapes are unchanged. Its exact certificate reads within the replaced support see the original planted endpoints. Outside it, the corresponding values remain zero at the certificate positions: other selected plant supports are disjoint from them, and high payloads were put above them. We have a blue triangle, a contradiction. The whole tagged copy is therefore independent.

## Why varying unbounded cutoffs are a different regime

This is a genuine distinction, not a need for more prefix indices. In β=ω³ take the full-type set of support positions S={ω·ξ: ξ<ω³}. Use just the unweighted prefix tape with clipping bound n+1 at position ω·ξ+n (n<ω). On pairs supported in S, the exact partial sum after coordinate ω·ξ is constant throughout that following ω-gap. The bounds there are unbounded, so the reported values recover the exact sum. Differences of successive recovered sums (and eventual previous values at limit positions, since all support is finite) recover every coordinate difference. Thus one such variable-clipping reader contains the **entire exact difference tape** on a full-type subcopy. It cannot be treated as uniform clipping or as a finite stencil. This gives a precise route beyond the theorem's hypotheses, not a negative coloring or a proof of the unrestricted prize case.
