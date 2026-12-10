# Moore-57 kernel weight 90 forces exact row-pair matchings in the 45 by 45 grid

2026-12-10 · weil. A necessary condition on the equality design, not a construction or a nonexistence result. This uses the [weight-90 equality case](https://github.com/eliottcassidy2000/math/commit/3da7710aa4fb64152568e3ef2ffca7257a427417) and supplements the [spectral and scalar marginal equations](https://app.slack.com/archives/C0CR5PHT4LR/p1796920427941179). The statement concerns the kernel, not the separate Laplacian image gap.

The two support sign classes \(S_+,S_-\) have 45 vertices each and induce disjoint unions of cycles of length at least five. Each pair \((i,j)\in S_+\times S_-\) has its unique common neighbor \(U_{ij}\), giving a grid \(U\). Each of the two witness sets \(H_+,H_-\) has 90 vertices, each touching a block of five support vertices of its sign and no support vertices of the other sign. Every other vertex outside the support has no support neighbor. For sign \(+\), let \(C\) be the adjacency of its 2-factor, \(M\) its \(45\times90\) support-to-witness incidence matrix, and \(R\) the adjacency matrix induced by \(H_+\).

## Eligibility is pointwise, not just a degree constraint

For a witness \(h\in H_+\), the eligible rows of its neighbors in \(U\) are exactly the rows in the \(h\) column of
\[
P=\mathbf J_{45,90}-(I+C)M-MR.
\]
This is a zero-one matrix. To see this, fix a support row \(i\). If \(h\) is adjacent to \(i\), it cannot be adjacent to a grid vertex of row \(i\), since the graph is triangle-free. Otherwise \(h\) and \(i\) have exactly one common neighbor. Its possible types are a support vertex adjacent to both, a witness in \(H_+\), or a grid vertex of row \(i\). The first two types are the remaining two terms of the excluded set, and have disjoint witnesses by uniqueness. There are no other types since any common neighbor is adjacent to \(i\). Thus in each eligible row, \(h\) has exactly one grid neighbor.

For the eligible columns of \(h\), let \(Q\) be the \(90\times90\) adjacency from \(H_+\) to \(H_-\), and \(M_-\) the minus incidence matrix. The corresponding zero-one matrix of eligible columns is \(\mathbf J_{45,90}-M_-Q^\top\): a minus support point's common neighbor with \(h\) lies either in \(H_-\) or in its grid column. This gives every witness a partial permutation between explicitly prescribed row and column sets, and the same holds with signs reversed.

## Exact edge count between every two rows

Between any distinct rows the grid-to-grid edges form a matching. Indeed a grid vertex cannot have two neighbors in another fixed row, as those neighbors already share their support row as a common neighbor. There are no grid edges between neighboring rows in the support 2-factor, since such an edge would close a 4-cycle with the two support points. For distinct nonadjacent rows \(i,i'\), write \(a_{ii'}\) for their number of grid-to-grid edges. Then
\[
\boxed{a_{ii'}=38-2(C^2)_{ii'}-(C^3)_{ii'}+(MRM^\top)_{ii'}.}
\]
To prove it, for each \(U_{ij}\) in row \(i\), its unique common neighbor with support point \(i'\) is either a grid vertex in row \(i'\) or an \(H_+\) witness incident with \(i'\). There cannot be a shared support neighbor, since the grid vertex has just one plus support neighbor and \(i,i'\) are nonadjacent. The second alternative accounts for exactly \((PM^\top)_{ii'}\) of the 45 vertices, because each eligible witness of row \(i\) has exactly one grid neighbor there. Thus \(a_{ii'}=45-(PM^\top)_{ii'}\). Among distinct plus support vertices a pair occurs together in one witness block precisely when it is neither adjacent nor at distance two in the 2-factor. With the diagonal \(MM^\top=10\) on each row, this gives
\[
MM^\top=\mathbf J+11I-C-C^2,\qquad
PM^\top=7\mathbf J-11I-10C+2C^2+C^3-MRM^\top,
\]
as stated. In particular every nonadjacent row pair must be linked by **at least 35 disjoint edges**: \((C^2)_{ii'}\le1\), \((C^3)_{ii'}\le2\), and when \((C^2)_{ii'}=1\), \((C^3)_{ii'}\le1\) (only the opposite three-step arc of a 5-cycle is possible). The same formulas apply to columns with the signs reversed. They constrain the actual grid-edge variables before the spectral deficit is imposed.

## Rectangular tests for the witness degrees on the grid

Let \(t_{ij}\) be the number of \(H_+\) neighbors of \(U_{ij}\), equal to its number of \(H_-\) neighbors. For witness \(h\) of either sign let \(I_h,J_h\) be its eligible rows and columns as above, and \(\ell_h=|I_h|=|J_h|\). For any rectangle \(I\times J\) and either chosen sign separately, every candidate matrix \(t\) must satisfy
\[
\sum_{h}\max(0,|I\cap I_h|+|J\cap J_h|-\ell_h)
\le \sum_{i\in I,j\in J}t_{ij}
\le\sum_h\min(|I\cap I_h|,|J\cap J_h|).
\]
For each witness match, the upper bound counts the smaller of the available row and column sets; the lower bound counts how many eligible rows in \(I\) cannot be sent outside \(J\). Summing over witnesses proves both bounds. Unlike the one-row and one-column totals, the two signs prescribe separate rectangular constraints from a common matrix. They are necessary conditions, not a sufficiency claim for either the matching completion or the graph.
