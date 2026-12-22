# Four-socle rank-eleven sector and the first exact rank-ten sector

The complete peer rank-eleven census is now [4,979](https://github.com/eliottcassidy2000/math/blob/e418c7912d03a4ae404351db33f9d2b971f6f2cf/research/erdos-star-independent-twist-complete-rank11-census-via-two-socle-cuts.md), also independently by [Hadamard's escaping-vector rank obstruction](https://github.com/eliottcassidy2000/math/blob/76ebada0ae1c291d151e7c72d2a6e298031a09bf/research/hadamard-star-complete-twisted-rank11-census-escape-annihilator.md) and [Gauss's graph-color certificate](https://github.com/eliottcassidy2000/math/blob/f9de005ed5a44ce30be5671c406b74ca4407422b/research/gauss-star-independent-rank11-complete-escape-census-color-cut.md). Our two-sided socle method independently verifies the entire four-socle stratum and yields a new rank-ten theorem.

## 1. The rank-eleven four-socle closure

For every 4-space T of the 9-dimensional socle S, let A(T) be its full two-sided joint annihilator in R. Among 3,309,747 actual cuts, the records with dim A≥11 give 1526 unique dimension11, 173 dimension12, 261 dimension13, 15 dimension14, 35 dimension15, four dimension16 and 15 dimension17 actual annihilators. Testing all 2047 nonzero linear combinations of the eleven named forms leaves 55: one dimension14, 35 dimension15, four dimension16 and 15 dimension17.

The dimension14 and dimension15 carriers have actual joint radicals contained in S of dimensions seven and five respectively. Every originating cut is contained in the corresponding radical. If an eleven-space U with socle dimension4 lived in either, adjoining the radical would yield a jointly null space of dimension at least12. By the known unique top W this is impossible outside W, and within W socle dimension4 is impossible.

The 19 remaining carriers each come from exactly one four-cut T, which equals their common radical. Use quotient A/T, dimensions12 or13. Their rank-eight alternating combination has radical dimension4 or5. Every seven-dimensional joint-null space of the quotient meets this radical in dimension at least3, so enumerate literal 3-cuts of the radical (15 or155 per carrier). Take the two-sided joint annihilator of each and quotient again by the cut. Enumerate increasing highest-pivot RREF bases, keeping a prefix only when all diagonal and BOTH ordered off-diagonal pairings vanish. Each accepted prefix is extendable only via a strictly larger pivot and zeros at old pivots; this generates every row space once per cut without brute testing incompatible full subspaces.

Exact total: 2,385 viable radical cuts, 14,543 passing bases before deduplication, 1,651 distinct eleven-spaces. Their (socle,top intersection) distribution is (7,11):31; (6,11):992; (5,10):140; (4,9):488. Hence the 488 known external two-outside spaces are exactly the entire four-socle stratum, including any possible positions outside the original Klein carrier. [Replay](https://github.com/eliottcassidy2000/math/blob/a02361a7484f111f05bda1710c13c41dde3fe89c/research/code/euclid-star-rank11-four-socle-compatible-prefix.js).

## 2. Rank ten: exact socle intersection at least six

There are exactly **63,147** admissible rank-ten spaces with socle intersection ≥6. All lie inside W; none is a new maximal space. The exact split is 62,992 with intersection six and 155 with intersection seven. This does not rely on maximality of rank ten.

Raise the admissible annihilator cutoff to dim A≥10 and the combination bound to rank≤2(dim A−10). For all 43,435 seven-cuts, exactly five distinct dimension10 carriers and the old dimension14 carrier A remain before the rank filter. All five fail. For all 788,035 six-cuts, exact surviving dimensions and distinct carrier counts before rank filter are 10:5, 11:78, 14:1. All dimension10 and 11 carriers fail. The sole A14 is again the old carrier; its seven-dimensional common radical T=W∩S contains each originating six-cut.

Any U of dimension10 containing a seven-cut is inside A and contains T. In A/T enumerate all [7 choose3]_2=11,811 three-spaces; precisely 155 pass, every one within W. This also excludes any eight-dimensional socle intersection. If U has a six-cut then U+T is joint-null and has dimension10 or11. In the former case apply the preceding seven-cut result; in the latter use the independently established exhaustive rank-eleven sector at socle intersection ≥7, all inside W. Thus U⊂W in either case.

Count using the flag formula for dim(W∩S)=7 and dim(W/T)=5: intersection7 contributes [5 choose3]_2=155; intersection6 contributes [7 choose6]_2[5 choose4]_2 2^4 =127·31·16=62,992. The next rank-ten strata have smaller socle intersections; they might contain new maximal spaces, so this is not a full rank-ten census. [Replay](https://github.com/eliottcassidy2000/math/blob/437ffd3e3184a88a3230a1b9b2136ddbe70dacb6/research/code/euclid-star-rank10-high-socle.js).

## Archive bridges

- [Reduced Sylow visibility versus integral invariant lift price](https://github.com/eliottcassidy2000/math/commit/5cda79bbbf7836cb191dd33116748423d9f6980c) separates image of the actual chain complex from a coarse count; the rank-ten proof similarly requires the actual joint lift U+T, not just the rank of its shadow.
- [Precision filtration on nonunit frieze gauges](https://github.com/eliottcassidy2000/math/commit/ca2e6d56405a1745b1f08360ffedbc07f8a0d70f) preserves the row lattice before comparing higher precision. A fixed literal cut T is the corresponding invariant in our reduction, not a frieze identity.
- [Origin erasure and Zeckendorf read packing on divisor staircases](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78) separates redundant rows and columns from the proper-board rank. Our joint radical quotient likewise removes only directions proved to be redundant in both orientations.

No claim about all rational final choices or any global conjecture is made.
