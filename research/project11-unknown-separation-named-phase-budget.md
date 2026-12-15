# Exact fixed phase budgets before the separation is named

[The actual mod-25 Frobenius chart](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md) has two compatible triples, both centered at the phase c=2t+1 for nonzero separation t. If a preliminary projected report leaves k possible centers, the following is the **exact minimum length of one common multiplicity schedule** with Hamming distance D for each possible chart. The **phase labels and multiplicities** must be fixed before the chart is supplied; the chart's labelled transverse covector is used for each read once a chart is interpreted. This does not require, or establish, that one covector works in all charts without knowing which chart is to be interpreted.

| possible centers k | exact length | D=2 | D=3 |
|--:|--:|--:|--:|
| 1 | 2D + (D mod 2) | 4 | 7 |
| 2 | ceil(7D/3) | 5 | 7 |
| 3 or 4 | ceil(5D/2) | 5 | 8 |
| 5 (extended model) | 5 floor(D/2)+4(D mod 2) | 5 | 9 |

Only four centers occur for the actual nonzero-separation charts, so the last row is a comparison with the enlarged hinge model. No assumptions on a particular projected report's exact collision fibers are needed.

## Reduction to a five-vertex weighted cover

For each c allow the two opposite pairs {c−1,c+1} and {c−2,c+2} on F5 as edges. Put nonnegative integer multiplicity n_j at each vertex j. The exact constraints are:

- n_i+n_j≥D for every edge in the union over possible centers;
- the sum of n_j on every three distinct vertices is ≥D.

Necessity comes from actual fitting points. Each compatible triple can disagree only on its complementary edge, which is one of the opposite pairs. Any two lines intersect, so their complementary three vertices must likewise carry D reads. This applies even with arbitrary phasewise choices of scalar consequences. For sufficiency, choose each chart's transverse covectors in a complement of the common normal, as in the source census. A common input's agreeing phase set is either a compatible triple, a subset of two phases, or smaller. Its disagreement weight is therefore always at least D. This reduces the adaptive question about the *name* to an explicit static problem about *phase multiplicities*.

## Exact optimization

For a single center this is the known opposite-pair bound. For two possible centers the union of the edges is a path on five vertices: the two matchings alternate, have distinct unmatched vertices, and share no edge because an edge has exactly one midpoint. In path order write a,b,c,d,e for the five loads. All triple constraints follow from the four edge constraints except the unique independent triple, giving a+c+e≥D. Put N=a+b+c+d+e. The two end edges imply N≥2D+c. The two middle edges give N≥2D−c+(a+e)≥3D−2c. Taking twice the first bound and once the second proves 3N≥7D. The load (1,2,1,2,1) gives distance 3 at cost 7; the vectors (0,1,1,1,0) and (1,1,1,1,1) close the distance residues 1 and 2 at costs 3 and 5. Combining loads proves equality for all D.

For three centers, affine relabelling allows centers 0,1,2 because the complementary two-element set can be taken to any other (the affine group is two-transitive). The union contains cycle 0–2–3–1–4–0. Hence summing cycle constraints gives 2N≥5D, and every triple contains an edge (a 5-cycle has independence number 2). The same lower bound applies for four centers. For D even use constant load D/2. For odd D=2m+1 choose one missing edge, load both endpoints m, and load the other three m+1. The two underloaded vertices are nonadjacent so this attains the ceiling.

Five centers give every edge of K5. Constant loads give equality for even D. At D odd, at most one load can be m or less. If that minimum is m−s with s≥0, all other loads are at least m+s+1, for cost at least 5m+4; if all are ≥m+1 the cost is larger. One m and four m+1 attain equality.

Thus even before naming the chart, partial information about which centers remain possible can change the sharp fault budget. For example a binary ambiguity costs one extra read for one erasure but no extra read at distance three. This is not a blind covector decoder, and it does not show that the observed hinge direction survives the subsequent Witt elimination.

## Connections actually used

[Five-line affine hinge atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/609a52d02f65ffd9b0ac1ae6cdce4215121e4389) supplies the marked overlap object, while [marked jointness](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/project11-two-axis-quotients-to-finite-mark-jointness.md) distinguishes a common schedule from common coefficients. [Fractional Petersen footprint monitoring](https://github.com/eliottcassidy2000/math/commit/9e173dbe6f37db2e131a176ef0b9e237f50b1185) and [Erdős 25 fractional tail covers](https://github.com/eliottcassidy2000/math/commit/115de613d181ef4e53fb699f9c3c17a2d94caee1) suggest combining cover inequalities before rounding. [The ternary Vitali bridge](https://github.com/eliottcassidy2000/math/commit/acbb721703084db4acc54d5084fdbc7d04a2ee24) suggests keeping the covering constraints exposed by the remaining center choices, not selecting a representative too early.
