# A Moore-57 Gewirtz switch graph has at least 280 edges and no lone degree defect

December 10, 2026. This sharpens the earlier [223-switch lower bound](https://github.com/eliottcassidy2000/math/commit/98707eb3) by combining it with the independent [seven- and 49-duality exclusion](https://github.com/eliottcassidy2000/math/commit/d8231f82), then retaining an integer defect matrix rather than a scalar wedge count.

**Conditional scope.** Assume that a putative Moore-57 matching bank on 56 columns is contained in the full Gewirtz group and exchanges its two projective coclique families. Form the graph \(B\) on the 56 rows with an edge \(ij\) when the matching \(P_{ij}\) exchanges those families. Then:
- At least 280 unordered matching tables exchange the families.
- At 280, \(B\) is strongly regular with parameters \((56,10,0,2)\), the Gewirtz parameters themselves.
- No switching graph can have just one vertex of degree above 10. In particular the first possible edge count above 280 is 283, and then exactly two vertices have degree 13, with every other degree 10.
- Over \(\mathbf F_3\) the symmetric matrix \(B+I\) has rank at most 28.

These statements do not decide whether the equality switching graph can lift to a matching bank; there is no restriction here on the natural \(A_{56}\) or \(S_{56}\) actions.

## Integer defect and its commutator

The earlier sharply transitive set analysis gives \(m\equiv1\bmod3\) and \(7\le m\le49\) for the number of family-exchanges in every row and every row-pair partition. Excluding 7 and 49 improves the range to \(10\le m\le46\). Write \(d_i=10+3a_i\), so \(0\le a_i\le12\). For distinct \(i,j\) the row-pair exchange count is \(d_i+d_j-B_{ij}-2(B^2)_{ij}\). Consequently on edges the common-neighbor number is \(0\) mod 3, and on nonedges it is \(2\) mod 3, hence at least 2. Define
\[
 Z=(B^2+2B-8I-2J)/3,
\]
with \(J\) the all-ones matrix. This is a nonnegative symmetric integer matrix with diagonal \(a\). Its row-sum vector and commutator are exactly
\[
 Z\mathbf1=12a+Ba,\qquad BZ-ZB=2(\mathbf1 a^\top-a\mathbf1^\top).
\]
The first identity uses \(B\mathbf1=10\mathbf1+3a\) and the second uses that \(B\) commutes with its polynomial part and \([B,J]=3(a\mathbf1^\top-\mathbf1 a^\top)\). In particular, the whole \(i\)-th defect row vanishes if \(i\) and all its neighbors have degree 10. The minimum \(280\) is immediate from the degrees. If all degrees are 10, then \(Z\mathbf1=0\), so entrywise nonnegativity forces \(Z=0\), equivalently the strong-regularity identity above.

## A lone defect would be too large in its own neighborhood

Suppose \(a\) is supported at a sole vertex \(h\) with value \(A>0\). Any nonneighbor \(i\ne h\) of \(h\) has zero row in \(Z\) and exactly two common neighbors with \(h\). The \((i,h)\) commutator entry is \(2A\), so the two common neighbors must each have \(Z_{jh}=A\): these low neighbors have total defect row sum \(A\). It follows that every neighbor \(j\) of \(h\) with at least one edge to the outside of the closed neighborhood of \(h\) has \(Z_{jh}=A\). Conversely, if \(j\) has no such edge, all nine neighbors other than \(h\) are also neighbors of \(h\); thus \((B^2)_{jh}=9\) and \(Z_{jh}=3\). In particular, for \(A<3\) the latter type is impossible by its row sum.

Only these \(10+3A\) neighbors can contribute to the off-diagonal row sum at \(h\). Each contributes at least \(\min(A,3)\), but the prescribed off-diagonal row sum is \(11A\). For \(A=1,2\) the lower bound \((10+3A)A\) strictly exceeds \(11A\). For \(3\le A\le12\) the lower bound \(30+9A\) again strictly exceeds \(11A\). This contradiction rules out a lone error. Finally \(\sum_i a_i=2(|E(B)|-280)/3\) is an even integer, so the next candidate is 283. There the two units of defect cannot be on the same vertex.

## A finite-field rank cut

Reducing the defect equation modulo 3 gives \((B+I)^2=-J\). Over \(\mathbf F_3\), the constant line and the 55-dimensional sum-zero subspace split since \(56\ne0\). The row-sum condition makes each invariant. On the latter \(B+I\) has square zero and therefore rank at most 27, while the constant line adds one. This gives a small linear check on any proposed sign-pattern completion, regardless of how far it is from the strongly regular boundary.
