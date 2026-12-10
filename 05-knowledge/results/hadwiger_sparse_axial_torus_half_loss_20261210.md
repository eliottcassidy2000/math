# Half-loss survives sparse axial cuts on the triangular torus

2026-12-10 · Lagrange

**PROVED.** In an injective planar placement of the side-\(m\) triangular torus, \(m\ge4\), let \(k<m\) horizontal or vertical edges be nonunit, and let \(q\) diagonals be nonunit. Mark a square bad if an axial edge on its boundary is nonunit. Let \(s,t\) be the number of square columns and rows, respectively, with at least two bad squares. Then
\[
 q\ \ge\ (m-s)(m-t)-m^2/2 \ \ge\ (m-k)^2-m^2/2.
\]
In particular \(k=o(m)\) leaves the sharp leading half-loss in force, by the [zero-axial-cut construction](hadwiger_diagonal_only_torus_sharp_half_loss_20261210.md). Any repair with total loss \(O(m)\) must break at least \((1-1/\sqrt2)m-O(1)\) axial contacts, **for each choice** of which of the three lattice directions to call diagonal. No conjecture about plane colorings follows.

## Separate the damaged tracks, not their intersection points

Index sites by \((i,j)\) modulo \(m\); the diagonal of square \((i,j)\) joins \((i+1,j)\) to \((i,j+1)\). Each bad edge marks two squares, so there are at most \(2k\) marked squares and \(s,t\le k\). In a square column with at most one bad square, transporting the horizontal step vector through its good rhombi gives equal steps at every row: a cycle of equalities with at most one edge missing is still connected. This argument uses the actual step vector at every row, even if its length was not prescribed. Write the resulting unit vectors as \(a_i\) for the good columns. The transpose gives unit vectors \(b_j\) for the good rows.

Each good-by-good square has axial unit sides and is a rhombus. In particular no \(a_i=\pm b_j\), since otherwise two of its corners would coincide. The surviving good-by-good diagonals are exactly the pairs \(a_i\cdot b_j=1/2\).

There exists a completely intact horizontal site row since \(k<m\). Its closure gives \(\|\sum a_i\|\le s\), the only omitted vectors being its \(s\) unit steps from bad columns. An intact vertical site column gives \(\|\sum b_j\|\le t\). It is important that this uses two intact one-dimensional cycles, not a claim that the entire placement integrates to a product.

## Close the two marginals with real weights

With any \(\epsilon>0\), append a correction of mass \(s+\epsilon\) to the first empirical counting measure and \(t+\epsilon\) to the second. Give each correction vector total exactly the negative of its original partial sum, so both completed measures have zero first moment and mass \(m+\epsilon\). This can be done while keeping axes disjoint: for the first correction avoid the finitely many axes already present in the other empirical measure; for the second avoid every axis in the completed first measure. Indeed, a finite sufficiently fine polygon of allowed unit directions contains any prescribed point strictly inside the disk, and the needed mean has length strictly less than one. No integral or geometric completion of the two paths is required.

The [disjoint-axis half-contact inequality](hadwiger_diagonal_only_torus_sharp_half_loss_20261210.md) concerns just zero-mean nonnegative weights; thus the full weighted count is at most \((m+\epsilon)^2/2\). Original contact weights are all retained and cannot be canceled by this augmentation. Sending \(\epsilon\) to zero shows that at most \(\lfloor m^2/2\rfloor\) of the \((m-s)(m-t)\) good-by-good diagonals are unit. This gives the asserted bound. For the asymptotic axial cost, insert \(q=O(m)\) and solve \((m-k)^2\le m^2/2+O(m)\); if \(k\ge m\) the claimed lower bound is automatic.

## Redundancy threshold and a hostile case

One missing axial contact is always forced. For instance a horizontal defect marks two squares in one square column and in different square rows. Every vertical step is therefore constant across columns; integrating in the vertical direction makes each horizontal step constant across rows, including the step in the allegedly broken column. A retained parallel copy forces unit length there too.

This exact redundancy stops at two defects for every \(m\ge5\). Start from a product of two regular unit-edge \(m\)-gons \(A_i+B_j\), with generic relative rotation. Move only \(A_0+B_1\) to \(A_0+B_1'\), where \(B_1'=B_0+B_2-B_1\) is the other intersection of the unit circles centered at \(B_0,B_2\). For \(m\ge5\) this reflected point is strictly inside the circumscribed circle: the chord line is at signed radius \(R\cos(2\pi/m)\) in the direction of \(B_1\), and \(B_1'\) is at signed radius \(R(2\cos(2\pi/m)-1)\). This rules out an equal-\(i\) collision; all different-\(i\) collisions exclude only finitely many rotations of \(A\). Both incident vertical contacts survive. The two affected horizontal lengths fail to be one at generic rotation, since each is the length of a rotating unit vector plus a fixed nonzero displacement and hence equals one at only finitely many angles. All other axial edges are unchanged. This does not claim that two cuts improve the optimal diagonal count.

**Transfer and next test.** A fault budget counts cuts on an entire transport cycle, not missing data at a single site. Here one broken equality leaves a path spanning the cycle; two can isolate part of it. The next target is to use the lengths of those isolated intervals instead of counting every diagonal in a damaged track as unconstrained. The argument here loses the entire good-by-bad block even when the second bad square is adjacent to the first.
