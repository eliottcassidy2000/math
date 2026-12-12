# Exactly six unresolved pairs can hide all moments through degree six

2026-12-12. **PROVED, in the separated-pair chart.** Extends [Hadamard's five-pair degree-five witness](https://github.com/eliottcassidy2000/math/commit/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6). The same explicit radius trade was independently found in [Euler's concurrent note](https://github.com/eliottcassidy2000/math/commit/874418aff97c713ba2cd33f1d95db4391fbfadf9). This note also gives the matching impossibility for fewer pairs via the mixed reading theorem. Neither an all-support theorem for degrees five and six nor a claim about Erdős #600 extremizers.

Two strictly sorted positive integer rows are, with bars marking the pair boundaries,

    A: 9,11 | 23,37 | 49,51 | 61,79 | 87,93 | 107,113
    B: 7,13 | 27,33 | 41,59 | 69,71 | 83,97 | 109,111

They have equal pair sums and equal power sums of each degree 1 through 6. The degree-seven difference A−B is 122624409600. The assertion is exact over integers, not a roundoff check.

## Where the numbers come from

Center work at zero before translating by 60. The pair centers are ±H, ±3H, ±5H with H=10. At the positive centers choose the radius pairs (A,B)=(9,1),(3,7),(3,1); at the opposite center interchange A and B. All even power sums are then equal by reflection. For a positive center c, put D=r_A²−r_B² and S=r_A²+r_B². Here

    D=(80,−40,8),  S=(82,58,10).

The degree-three cancellation requires Σ cD=0. Degree five adds Σ c³D=0 and Σ cDS=0, sufficient individually by binomial expansion. The first two vanish since (10,−5,1) is perpendicular to (1,3,5) and (1,27,125). The last vanishes since 2·82−3·58+10=0. This shows why differences of squares in ratio 10:5:1 alone are not enough: their sums of squares must also satisfy a linear condition. The displayed radii meet both. The common translation preserves equal moments through degree six and preserves the degree-seven difference. Strict separation holds already before translation, since H=10 and the largest radius is 9. Inserting common singleton parts in arbitrary gaps (after dilation to clear room) does not alter any moment difference. A later common positive translation makes the resulting complete multipartite densities approach the equal-part density from below, above Mantel for k≥3.

**Minimality within pair-only patterns.** Discard any common singleton coordinates. If there are b≤5 unresolved pairs, the 2b-part list would have the b−1 fixed inter-pair cuts and b fixed moments of degrees 2,…,b+1, in addition to its fixed total. By the [mixed reading theorem](https://github.com/eliottcassidy2000/math/commit/78cc5caca11a7c682e23895607132a23abf45ee3), these 2b−1 readings determine the list. Thus five or fewer pairs cannot hide all moments through degree six. For six pairs with the displayed pattern, agreeing on the five cuts and degrees 2,…,6 gives exactly a minimum-support rivalry in the corresponding full mixed chart.

Exact replay: compute each sum with integer powers directly from the two rows; the A−B vector through degree seven is (0,0,0,0,0,0,122624409600).
