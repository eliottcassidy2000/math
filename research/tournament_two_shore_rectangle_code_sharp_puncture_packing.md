# Safe omissions from a two-shore tournament seam bank are exactly disjoint squares

[Euler's all-order seam code](https://github.com/eliottcassidy2000/math/blob/a7aa7fcd9db8c43100d591c64e8151b81b547ad9/research/tournament-cross-duad-seam-distance-all-orders.md) · [Kaczynski's fixed local recovery](https://github.com/eliottcassidy2000/math/blob/e3a0b5356247ed02c60c88ace781ef6fc4c6247f/research/tournament-seam-optimal-local-decoding-with-errors-and-erasures.md) · [Elias's classical product codes](https://doi.org/10.1109/TIT.1954.1057464).

Partition the labels into two shores of sizes a,b≥3. Fix internal arcs. The cross comparisons are a binary a×b rectangle. Use only seams whose two duads each lie on a separate shore. The read indexed by one row pair and one column pair is the XOR of their four cross cells. This is a subbank on a restricted carrier, not the full tournament code or the unmarked two-arc contact bank.

**Theorem.** The full bank has dimension and minimum nonzero weight d=(a−1)(b−1). Its minimum words are exactly the single-cell changes modulo row/column flips. Delete any set P of rectangle reads. The resulting bank retains distance at least d−1, measured on the original quotient, if and only if the deleted 2×2 rectangles are pairwise cell-disjoint. Thus optimal near-full-distance shortening is exactly edge-disjoint four-cycle packing in K_(a,b). If at least one shore has even size, the maximum number of omissions is floor(a/2)floor(b/2); pairing rows and pairing columns attains it. In particular a 4×5 cross bank needs exactly 56 of its 60 reads for distance 11. A 3×3 bank needs exactly eight of nine reads for distance 3, though a bank constrained to a product of fixed row and column pair sets must buy all nine.

## Product code and minimum words

Let C_m send a vertex bit vector to all pair differences. Its image consists of cuts, with nonzero words of weight s(m−s), and its kernel is the constant line. The seam map is C_a⊗C_b applied to the rectangular cross block. Fixing its first row and first column to zero by row/column flips leaves (a−1)(b−1) genuinely free entries: the rectangles anchored at the first row and the first column read those bits individually. Conversely all row/column flips are invisible.

Regard a seam word as a matrix on row pairs and column pairs. Each nonzero column has support of size at least a−1; every nonzero row has weight at least b−1. For equality there are exactly a−1 nonzero rows, and all nonzero columns must be the same singleton star, since their supports lie in those a−1 rows. The common binary row must itself be a singleton star on the other shore. Thus equality words are precisely the products of two stars, indexed by a single cross cell. This also proves the standard distance product result in this case.

## The necessary second-weight cushion

For a,b≥4, every nonminimum, nonzero word has weight at least d+min((a−3)(b−1),(b−3)(a−1)). If it has a column that is a nonsingleton cut, there are at least 2(a−2) nonzero rows. Otherwise two different nonzero columns are two distinct stars, whose union has size 2a−3, which gives at least the same lower bound. If neither condition occurs, all its nonzero columns are the same star, and the rank-one word is nonminimum only when its nonzero row is a nonsingleton cut, of weight at least 2(b−2). These two rank-one larger weights do occur. The cushion is at least ab/4−1: for a,b≥4 each expression minus ab/4 is at least −1.

For a=3 and b≥4, if nonzero columns differ, all three rows are used; otherwise the next row weight after b−1 is 2(b−2). This gives cushion at least min(b−1,2(b−3)), which exceeds or equals floor(b/2)−1. When a=b=3, a nonminimum word uses three rows and has weight at least six.

## Exact puncture criterion

If two removed rectangles share a cross cell, the unit flip at that cell loses at least two reads. Conversely if the rectangles are cell-disjoint, each minimum word loses at most one. When a,b≥4, the whole removed bank then has size at most floor(ab/4), so no nonminimum word loses enough to fall below d−1 by the cushion. When a=3, any two row-pairs intersect, so all punctures must use disjoint column pairs and there are at most floor(b/2); the small-shore cushion suffices. For one shore even, assume b even without loss: the rectangles meeting a fixed column use disjoint pairs of the a rows, so 2|P|≤b floor(a/2). A product of two ordinary disjoint pairings attains the bound. Both-odd packing values are not required for the criterion.

The 3×3 illustration is non-product: once one rectangle is removed, distance is 3. On each shore the available pair graph is either a two-edge tree of cut distance one or the full triangle of cut distance two; a product of proper shores therefore has distance at most two. Distance three of the eight-read design retains correction of one worst-case wrong read.

Direct gauge enumeration on 3×3, 3×4, 3×5, 4×4, 4×5, and 5×5 checked all 70,474 nonzero states for weight minima/next weights and 7,974 deletion pairs for the cell intersection criterion on minimum words. The all-size proof above also controls simultaneous sets of deletions, not only pairs. This relates nonoverlap to guaranteed error correction for a marked, binary matrix chart. It neither identifies the smooth 4D constructions nor transports the integral torsion return.
