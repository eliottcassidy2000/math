# Rank-profile geometry factors into two weighted sets and a Mallows permutation

Circular pass 66, directory 000005. Cryptographic protocol methods excluded; independent finite matrix/rank geometry motivated by the user's matrix-to-tournament and Frobenius register themes.

Take a uniformly random m×n matrix over F_q conditional on rank r. For each leading i×j rectangle record its rank. The discrete increments along rows determine a unique partial permutation P of r pivots (at most one per row and column). More explicitly row i either is dependent on prior rows or has a first independent prefix column j; this increases leading-rectangle rank by one for all wider prefixes and is a new pivot column.

**Exact multiplicity.** For any partial permutation P with pivot rows I={i_1<...<i_r}, pivot columns J, and permutation π giving their matching in row order,
```
# matrices with profile P
 = (q−1)^r q^[sum_{i∈I}(m−i)+sum_{j∈J}(n−j)−inv(π)].
```
Proof by adding rows in order. If previous full-row span has s pivots, use its reduced row echelon basis. Each new row is determined by its s coordinates along this span (q^s options) and a residue with zeros at those pivot columns. If residue is zero the row is dependent. Otherwise its first nonzero entry is j, with (q−1) choices there and arbitrary entries at all nonpivot columns >j. Because echelon rows start at their pivot, the residue first nonzero j is also the first prefix where the new row is independent (later pivot rows vanish on any earlier prefix). Thus the factor for an independent row is q^s(q−1)q^(n−j−#old pivots >j). Sum s over every row =∑_{i∈I}(m−i), and sum old pivots >j over all independent rows is the inversion number of the matching π. Multiplying gives the formula. This also proves every partial permutation is feasible and no other profiles exist.

Consequently under fixed rank r the row set, column set and their matching permutation are **independent** in this exact marked law:
- row-set weight proportional to q^(-∑i);
- column-set weight proportional to q^(-∑j);
- permutation weight proportional to q^(-inv π) (Mallows law).
All normalization factors separately sum over their respective finite carriers. In particular for a square invertible n×n matrix the pivot permutation has precisely the inversion-weight distribution. Identity profile count is (q−1)^n q^(n(n−1)); reversed profile count is (q−1)^n q^(n(n−1)/2), so their ratio is q^binom(n,2), a literal triangular/tournament edge budget.

The probability all leading principal minors of a uniform invertible matrix are nonsingular (identity pivot profile) is
```
(1−q^-1)^n / prod_{j=1}^n(1−q^-j).
```
It follows either from the exact count and the independent-column count of GL_n, or from normalization of the Mallows inversion generating function ∏_{i=1}^n(1+q^-1+...+q^{-(i−1)}). The full leading-rank register contains much more information than the single overall rank; the theorem prices precisely how the ordered row and column data glue and which relative permutation remains.

Archive: affine one-row lift for tetrahedral marks (named basis extension), affine evaluation matching (pivots preserve downward support), affine offset bank from active rank (keep actual translated directions). The previous transitive tournament ranking convex-order law supplies the inversion axis; this result is an exact all-field distribution of the corresponding matrix pivot geometry. Independent of any cryptographic use.
