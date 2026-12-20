# Split staircase cofactors keep exactly one surplus active name

The [forced two-location read problem](https://github.com/eliottcassidy2000/abstract-structures/blob/3f418986c8e1338a934add51351143ff054f2289/abstract-concepts/gilbreath-four-adaptive-reads-forced-two-location-split.md) asks which fifth-degree reciprocal areas survive when some queried sites split far apart. The answer is an exact block rule at every odd order.

Take finitely many windows at the same bulk point with mutual separation tending to infinity, so cross-window reciprocal entries tend to zero. For any coefficient with r active and r−1 inactive names, let a_i,b_i be its counts in window i. In its signed squared determinant, with columns the all-ones column and all normalized reciprocal columns, the coefficient survives **iff** every window has a_i≥b_i. There is then a unique window with a_i=b_i+1. The absolute coefficient factors as the squared augmented Cauchy determinant in that one surplus window times the squared ordinary Cauchy determinants of all balanced windows.

To see this, a deficit window with a_i<b_i already makes its inactive columns dependent; the all-ones column cannot repair that. If there is no deficit, permute row and column blocks and expand in the all-ones column. Deleting a row in any balanced block creates a deficit, so only terms deleting a surplus-window row survive. This factors the determinant into exactly the claimed blocks. The ordinary square Cauchy determinants and the augmented one are nonzero for distinct sites on the separate even and odd sheets, by the [Cauchy/Vandermonde identity](https://github.com/eliottcassidy2000/math/blob/3bfaf35b2a7e5a01f1e44e789e2d19c764a9784f/research/cauchy-staircase-five-read-mixed-opening-reciprocal-area.md). This is a coefficient statement, not independence of the window observations.

## Sharp forced-split quintic coefficient

For a quintic with sites in at least two separated windows, the possibilities with nonzero coefficient are:
- a surplus window (2 active, 1 inactive) and one balanced pair (1,1): maximum 4C²;
- a singleton active and a balanced (2,2) window: maximum 16C²/9;
- a singleton active and two balanced pairs: maximum C².

Here C=4/π², the squared normalization of one reciprocal. For the first case take the adjacent active–inactive–active triple, yielding 4C, and another adjacent pair, yielding C, in the other window. For the second, the unnormalized 2-by-2 determinant has absolute value at most 4/3: if the two terms have the same sign, each is bounded by one; if opposite, at least one of the four cross distances has magnitude ≥3, so their sum in magnitude is ≤1+1/3. They cannot all have magnitude one because two distinct active sites have at most one common immediate odd neighbor. Alternating sites 0,1,2,3 attain determinant magnitude 4/3. The third case is immediate from the two pair bounds.

Thus the largest surviving forced-split quintic is **4C²**, compared with the single-window consecutive three-active/two-inactive quintic **(1024/81)C²**: the split keeps at most 81/256 of that coefficient. The adaptive TV optimum needs more than this coefficient alone, because triples can survive the split and signs are read conditionally. The result does not assert a prime-run conclusion.
