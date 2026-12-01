# Repair budget for adding a branch to the affine multiplication chart

Work in the [conditional affine Moore incidence chart](MOORE-AFFINE.md): the hollow table has fourteen branch labels, entries in \(\mathbb F_{13}\), and no repeated difference on any eligible row pair. This note constrains a natural seed, not general Moore graphs.

Start with the off-diagonal multiplication table \(b_{ij}=ij\) on thirteen labels \(i,j\in\mathbb F_{13}\). Consider appending row and column \(*\), and let \(c_i=b_{i,*}\) be any chosen new column. Every completion must **change at least 11 entries in the old \(13\times13\) hollow table**. If both added boundaries are affine functions of their finite labels, at least 21 changes are required.

## Which row pairs already permit the new column?

For old rows \(i,j\) the old difference list is \((i-j)k\) for \(k\notin\{i,j\}\). The new value is admissible without repairing this list if and only if
\[
 (c_i-c_j)/(i-j)\in\{i,j\}.
\]
Call such a pair legal. Draw \(i\to j\) exactly when its secant slope is \(i\). There are no antiparallel pairs. Geometrically its graph points are \(P_i=(i,c_i)\), and \(i\to j\) means \(P_j\) lies on the line \(\ell_i\) through \(P_i\) of slope \(i\).

Let \(e\) be the number of legal pairs, and \(d_j\) the in-degrees. Lines \(\ell_i,\ell_j\) meet at a unique point. If \(i,j\) is legal, their intersection is one of \(P_i,P_j\), so they have no common out-neighbour other than their own excluded endpoints. Otherwise there is at most one. Hence
\[
 \sum_j \binom{d_j}{2}\le 78-e,
 \qquad
 \sum_j \frac{d_j(d_j+1)}2\le78.
\]
Since \(\sum d_j=e\), convexity implies \(e\le39\).

Equality is impossible. All \(d_j\) would then be exactly 3, and every pair of lines would meet at one of the thirteen \(P_j\). Each \(P_j\) lies on its own line and those three incoming lines. Counting incidences of pairs of lines through the points now forces each line to contain four selected points: it must meet its twelve other lines, with each selected point on it accounting for exactly three of those encounters. Conversely every two selected points lie on a selected line (there are \(13\binom42=78\) such pairs without repetition). Thus the selected points and lines would be a projective subplane of order 3 of \(\mathrm{PG}(2,13)\).

For an elementary contradiction, normalize a quadrangle of that subplane to the origin, both coordinate points at infinity and \((1,1)\). In the ambient affine chart the subplane then contains \((1,0),(0,1)\), and the slope-1 point at infinity, by taking joins and intersections. From \((n,0)\) join to the slope-1 point at infinity and intersect the line \(y=1\); project vertically to obtain \((n+1,0)\). All these joins and intersections remain in the subplane. Characteristic 13 forces 13 distinct affine points on the horizontal axis, whereas a line in the subplane has only four points. Thus \(e\le38\), and at least **40** row pairs collide with the new column. In particular, an untouched old row set cannot have four labels: legal pairs on four labels form a tournament, which contains a transitive triangle, and the linear equations \(c_i-c_j=i(i-j)\), \(c_j-c_k=j(j-k)\), \(c_i-c_k=i(i-k)\) for a transitive triangle imply \((i-j)(j-k)=0\).

## From collisions to physical edits

For an illegal pair the colliding old column is precisely \(k=(c_i-c_j)/(i-j)\), which is not one of the two endpoints. At least one of entries \((i,k),(j,k)\) must change. In any fixed column \(k\), all rows with a common value \(c_i-ki\) form a collision clique, after omitting row \(k\). For a clique of size \(d\), at least \(d-1\) of its cells in this column must change. Let \(L\) be the maximum number of graph points collinear. Then \(d\le L\), so each group of unavoidable edits of size \(d-1\) addresses at most \(L(d-1)/2\) collision pairs. If \(L\le7\), at least \(\lceil80/7\rceil=12\) changes follow.

If \(8\le L<13\), select a line of slope \(k_0\) containing \(L\) points and an external graph point with abscissa \(o\). At least \(L-2\) changes are needed in column \(k_0\), after omitting row \(k_0\) if necessary. The secants from the external point to the \(L\) collinear points have pairwise distinct slopes, none \(k_0\). At most one has slope \(o\); at most two have slope \(i\) equal to the other endpoint's abscissa, because \(c_i=k_0 i+b\) on the line and the equation \((c_o-c_i)/(o-i)=i\) is quadratic in \(i\). The remaining \(L-3\) secants are illegal, each forcing an edit in a different column other than \(k_0\). This gives at least \(2L-5\ge11\) edits. If \(L=13\), then \(c_i=k_0 i+b\), so all twelve eligible cells in column \(k_0\) collide, forcing eleven edits there. The dual argument for an affine new row forces eleven in a single old row; the two requirements overlap in at most one old cell, giving 21 in total.

The bounds are necessary, not claimed sufficient. They show why simply appending a branch to the finite-field multiplication table cannot preserve its old comparisons; even the first extra column has a repair cost.
