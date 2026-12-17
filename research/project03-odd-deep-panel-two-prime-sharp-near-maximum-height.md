# Two-prime Project03 panels: sharp height one below maximum distance

Let N=p^k q for distinct primes p,q, with p odd and k≥3. In the fixed bank of distinct affine projective gate masks, distance 3 is attained at coefficient height exactly **N/p**. The maximal distance is 4; distance 3 corrects one wrong bit. This also works when q<p, where the full-palette cutoff N/q is too expensive. For example N=250 needs height 50 for distance 3, versus 125 for distance 4. This is a theorem for the affine gate model, not a source extraction of an arithmetic mark from Lean.

The [full distance law](https://github.com/eliottcassidy2000/abstract-structures/blob/ce7156c1ff51de40098729c98db636c32038fa2e/research/project03-projective-gate-erasure-and-full-distance-laws.md) identifies distance-4 pairs as two bottom siblings over the same q-direction. Other distances are at least 6. Thus, if every proper mask is available, we need at most one missing singleton in each p-child panel; this is the odd analogue of the [dyadic sister criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f6b3227a53d503096d86720502713d2026706dac/sources/hardy-project03-near-max-height-unique-deep-dyadic.md), but here we need p−1 children, not just one.

**Lower bound.** Put m=N/p. The state rays [1:m] and [1:2m] are distinct siblings modulo N, since p is odd. On either one a primitive full row (u,v) satisfies u=−jm v mod N, with j=1 or 2. This forces v to be a p-unit and u to be a nonzero multiple of m. Thus below m neither full singleton is available and the pair has at most two separators.

**Upper bound.** All proper masks are readable at height m. Those whose modulus divides m have least signed coefficients bounded by that modulus; the only other proper modulus is p^k, whose [odd prime-power palette height](https://github.com/eliottcassidy2000/math/blob/2415f337eb1797e2b03f29ba7135fa6ce5734ae2/research/project03-affine-projective-marks-sharp-prime-power-height.md) is p^(k−1).

Fix any parent ray modulo m. Its coefficient lattice L has index m in Z². Its p children correspond to the lines of L/pL other than the single kernel line of reduction L/pL → F_p². Indeed, each lifted primitive ray gives an index-p sublattice inside L with nonzero reduction in F_p²; distinct children give distinct sublattices, since a p-primitive vector in an intersection would specify both children. There are p such lifts and p such lines.

Take a shortest nonzero vector w in the sup norm, and extend it to a basis w,z of L. Shortest ensures w is primitive in L. The pigeonhole principle on a square of integer points gives λ=||w||∞≤√m. By changing signs and swapping axes, write w=(λ,r), z=(a,b), det(w,z)=m. The vector z+t w has first coordinate A=a+tλ and second coordinate (m+rA)/λ. If λ≥2, both are bounded by m whenever |A|≤m(1−1/λ). The resulting interval in t has length 2m(λ−1)/λ², at least 2(√m−1) (the function (λ−1)/λ² decreases for λ≥2). This is at least 2p, since √m≥√2 p≥p+1 for p≥3. If λ=1, then r is 0 or ±1, and the inequalities |A|, |m+rA|≤m have an interval of length at least m≥2p.

Every line of L/pL except the line of w has a representative z+t w with t in a prescribed class mod p. In the interval just constructed, each such class occurs at least twice consecutively, at t and t+p. At least one of those two rows is nonzero modulo q: otherwise w and z both vanish modulo q, contrary to q² not dividing their determinant m. On an actual child line both rows are nonzero modulo p. This gives a primitive row of height ≤m on every child except possibly the line of w. The criterion above finishes the proof.

**Replay.** Independently enumerating primitive coefficient pairs of height ≤m and assigning their direction in each prime-power factor yielded the following numbers of absent full singleton masks. Grouping them by reduction modulo m gave at most one absence in each panel; the test does not assume the short-basis construction.

| N | m | Missing singletons |
|---:|---:|---:|
| 54 | 18 | 4 |
| 162 | 54 | 4 |
| 250 | 50 | 8 |
| 375 | 75 | 6 |
| 686 | 98 | 16 |
| 1715 | 245 | 10 |
| 2662 | 242 | 40 |

The proof uses the depth in the short-basis interval estimate; it does not settle the general reversed-prime case k=2 or optimize the number of queries. The arithmetic tensor distinction is that being primitive at q is imposed *after* choosing a line in the p-fiber: replacing t by t+p preserves that line and repairs the independent q-condition.
