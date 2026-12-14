# Every three-coordinate maximum clique has either a peel or three disjoint masks

Consider the [norm-product eligibility graph](https://github.com/eliottcassidy2000/math/blob/96504f1cab81d40b99a1486e54dad376e0c97d0f/research/ramanujan_erdos600_norm_product_exact_repair_palette_20261214.md) with three coordinates, q vertical symbols per coordinate and M horizontal marks per coordinate. Actual norm parameters use M=q², but the statement is combinatorial. A maximum clique is a section (h(z),z) on all q³ vertical words. Two different words must differ at some coordinate where their horizontal marks agree. The earlier [unique-sink dictionary and cyclic example](https://github.com/eliottcassidy2000/math/blob/e9184efb96ea43e565808836ff804884c146c4be/research/erdos600_norm_repair_maximum_cliques_unique_sink_cubes_20261214.md) supply the pair test. Here is a complete classification in three coordinates, including all nonbinary horizontal patterns.

Use cyclic indices i modulo 3; pairs differing only at i force h_i to be independent of z_i, so view h_i as a matrix in (z_(i+1),z_(i+2)). Exactly one of the following descriptions applies:

1. **A constant mark.** If h_i is globally constant, pairs differing at i are covered. In every slice of fixed z_i, at least one of the remaining two mark functions is constant in its remaining input. The choice of which is constant can differ between slices. This is both necessary and sufficient for the pair test.
2. **Three moving marks.** There are disjoint nonempty masks A_j and B_j in the vertical alphabet of each coordinate j, and a baseline horizontal mark c_i for each matrix h_i. The matrix h_i equals c_i off the single rectangle A_(i+1) × B_(i+2). On that rectangle the marks are arbitrary as long as each row and column of the rectangle has at least one entry not equal to c_i. The masks and baselines are unique. Conversely every such choice is a maximum clique with no constant mark.

In particular q=3 admits genuinely ternary moving marks in all three coordinates: take A_j={0}, B_j={1,2}, and use two distinct nonbaseline outputs in the two cells of each rectangle. This is not the earlier construction through a binary projection, which can only produce two values in each mark. With M≥1+floor(q²/4), the largest simultaneously possible minimum of the three mark-range sizes is exactly **1+floor(q²/4)**: multiply the three rectangle areas and use |A_j||B_j|≤floor(q²/4) for the upper bound, then split every alphabet into balanced halves and use distinct labels on every rectangle cell.

## Why these are the only possibilities

For each coordinate j, let A_j be the set of its values at which the row in h_(j−1) is nonconstant, and B_j the set at which the column in h_(j−2) is nonconstant. If one value were in both masks, fix that vertical coordinate there. Independently choose changes in the other two coordinates that change their respective marks. The differing coordinates then have no equal mark, violating the pair test. Thus A_j∩B_j=∅. The same independent-choice argument proves the slice rule in case 1.

Suppose none of the h_i is constant. If one depends only on its row input, its column input has B_j equal to the whole alphabet. The disjointness forces A_j empty, so the next matrix also depends only on its row input, and the same is true cyclically. Independently choose two values separating each of the three one-input marks. The two resulting words violate the pair test. Starting with dependence only on the column input gives the reverse cyclic argument. Therefore all three matrices depend on both inputs, and all A_j and B_j are nonempty.

In h_i, every row outside A_(i+1) is constant and every column outside B_(i+2) is constant. Since both complements are nonempty, their intersections force a single common baseline on the entire exterior. An active row or column must then have a nonbaseline cell inside the rectangle. This proves necessity and uniqueness of the masks.

Conversely, one differing coordinate is covered by its input independence. With two differing coordinates, the remaining fixed coordinate would need membership in both of its disjoint masks for both differing marks to change. With three differing coordinates, each word can have at most one nonbaseline mark: any two rectangles would demand membership in opposite masks on the coordinate they share. The two words together can change at most two marks. This proves sufficiency without any algebraic condition on the marks inside the rectangles.

## Counts and an independent binary check

For fixed positive rectangle sizes a,b, the number of admissible fillings for a given baseline is
[
D_M(a,b)=\sum_{u=0}^a\sum_{v=0}^b(-1)^{u+v}\binom{a}{u}\binom{b}{v} M^{(a-u)(b-v)}.
]
This excludes all-baseline rows and columns by inclusion–exclusion. The number of labeled nonrecursive sections is exactly the sum over a_j,b_j≥1 with a_j+b_j≤q of
[
M^3\prod_{j=0}^2
\binom{q}{a_j}\binom{q-a_j}{b_j}D_M(a_{j+1},b_{j+2}).
]
To count all maximum cliques, add the constant-mark count
[
3M(2M^{q+1}-M^2)^q-3M^{q^2+2}+M^3.
]
The first term chooses a designated constant coordinate; each of its q slices permits a pair of one-input functions with at least one constant. The next terms are inclusion–exclusion for two and three globally constant marks.

For q=2 the nonrecursive count simplifies to 8[M(M−1)]³. Direct enumeration of all triples of 2-by-2 mark matrices and all vertical word pairs gives 64 for M=2 and 1728 for M=3. With q=M=2 the total is 744, and the binary pair criterion is the [Szabó–Welzl unique-sink orientation criterion](https://people.inf.ethz.ch/emo/PublFiles/UniqueSink_FOCS42nd_01.pdf). The proof does not require an orientation model for q>2.

The [Rule 30 wrap-prefix archive](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md) keeps a persistent boundary read rather than assuming a global block can be peeled. Here the constant-branch slice rule and the moving-branch disjoint masks mark exactly which local reads survive. This is an eligibility/clique result for the norm product, not the unrestricted extremal book gap.
