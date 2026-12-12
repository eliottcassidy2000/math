# The first exact overlay of the unchanged 55- and 34-contact banks costs 1008 rows

The [55-wing bias theorem](https://github.com/eliottcassidy2000/math/commit/bb9fbd214193c4d4aa8083a5b914051d8df045b5) and [34-wing bias theorem](./kaczynski_zeckendorf_34_wing_optimal_reader_bias_profiles_20261212.md) show that both banks must be balanced if they are to retain their fixed empirical distributions and still have one common contact mean. This note asks for their **first exact overlay**: repeat each row of the original 56-row wing equally often, repeat each row of the original 36-row wing equally often, and interleave so that all cross-wing column inner products vanish. The sharp total is **1008**, twice the least common multiple 504. This is for unchanged marginal banks, not a lower bound on arbitrary 89-contact readers.

## The missing column splits the 34 wing into two 18-row classes

Write A for the 56×55 balanced sign bank and B for the 36×34 balanced sign bank. The columns of A span the full constant-perpendicular space in R^56. By the rank-two sign completion of B, its orthogonal complement is spanned by the constant vector and a balanced sign vector c. In fact the completed columns have sums 36 and zero, so the first is constant and the second is c. The sign classes G_+,G_− of c contain 18 rows each. Every column of B has zero sum in each class, since it is orthogonal to both 1 and c.

An overlay is a nonnegative integer 56×36 count matrix X. In a length-N overlay its row sums are N/56 and column sums N/36. The cross-wing Gram condition is A^T X B=0. Since the columns of A span 1-perpendicular, X B must be constant down each column. But its column totals vanish: all column totals of X are equal and the columns of B are balanced. Thus X B=0.

This last equality means every row of X is constant on G_+ and on G_−. In particular its row sum is a multiple of 18. Therefore N is a multiple of 56·18=1008. At 504 the row sum would be 9, so checking the marginals and the total length misses exactly one whole class constraint.

## Sharpness and all minimum overlays

At N=1008 choose any 28 of the 56 A-rows. Pair each chosen row once with every row of G_+; pair each remaining row once with every row of G_−. The row sums become 18, column sums become 28, and the zero B-column sums inside each sign class give X B=0. Conversely at this total a row has sum 18 and makes a constant nonnegative integer contribution on both sign classes, so it must take exactly one entire class once. The column totals force the split 28+28. Thus all minimum overlays, up to reordering the observed rows, are those choices of the 28-row side. The argument works for every pair of balanced optimal banks with the indicated dimensions.

This is a literal rectangle seam for the 55+34 picture: the two value tubes in the 34 wing are invisible to its own linear mean fields, but they cannot be divided when the fixed 55 addresses are retained. The [original Fibonacci block packing](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb), [the directed endpoint gluing recursion](./kaczynski_marked_apex_metagraph_path_cover_recursion_20261212.md), and [the marked CRT unit ratio](./kaczynski_integral_crt_height_gaps_unit_twists_225_20261212.md) all distinguish such joint conditions from independent marginal feasibility.
