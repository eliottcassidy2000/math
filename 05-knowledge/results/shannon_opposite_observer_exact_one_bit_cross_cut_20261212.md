# One opposite observer reads a binary cross-cut up to exactly one bit

Extend [Fermat's two-mark calibration](https://github.com/eliottcassidy2000/math/commit/74cbad384872043b328f130a4374aa75680b7503). A labeled split graph has clique C, independent bank I, and binary cross rectangle M. Take both banks nonempty. Add one opposite observer x adjacent to all of I and none of C. Read the complementary seam norm on all labeled subsets.

**Exact result:** the observer identifies M up to the simultaneous flip \(M\mapsto M+J\), with J the all-ones rectangle. The whole pencil, including cards of every size, cannot recover the remaining bit. The quotient needs only \(|C||I|-1\) marked four-port reads, and one independently supplied cross bit resolves it. Two actual observer vertices remain necessary for universal full reconstruction even if the first observer is allowed an arbitrary nonuniform adjacency, not only bank-uniform ones.

## A connected comparison graph

In a card with x, two C-vertices and one I-vertex, the induced path predicate is XOR of the two cross bits. With x, one C-vertex and two I-vertices the same holds: if just one cross edge is present the shape is a path, and if zero or two it is not. The seam norm detects precisely that predicate on four ports. Thus the comparisons give differences along edges of the rook graph on matrix cells (one shared row or column). These differences recover all cells relative to a chosen anchor, using a spanning tree. No fewer binary four-port reads suffice for the quotient by cardinality, even with adaptive queries. More generally, for any fixed subset of these comparisons, the undetectable flips are exactly the constant flips on each connected component of its read graph. An adversarial error/erasure guarantee for this interface is consequently a graph cut condition: on a connected read graph, the minimum Hamming distance modulo the one global flip is its minimum nontrivial cut size. This follows because the codeword of a change is the indicator of the cut between its zero and one cells.

## Full norm cannot see the global flip

Let \(a=|C|,\ b=|I|\). Work over \(\mathbb F_2(t)\), and write \(u=t(t+1)\). Empty sub-banks are allowed in this calculation. Complementing the entire graph interchanges the banks and changes M to \(M+J\) (transposing if written in the new bank order); x remains an opposite observer in the new roles. Complement preserves the complementary seam norm. It therefore suffices to prove the norm unchanged under swapping which bank is the clique, with the same cross bits and with x following the independent bank.

Put \(F=(uI_a+MM^\top)^{-1}\) and \(G=(uI_b+M^\top M)^{-1}\). Let \(c,i\) be all-ones vectors of the two respective sizes and set \(f=c^\top Fc,\ g=i^\top Gi,\ h=c^\top MG i\). For the bare block
\[
H=\begin{pmatrix}(t+1)I_a&M\\ M^\top&tI_b\end{pmatrix}
\]
the diagonal inverse blocks are \(tF,(t+1)G\), and the cross inverse block is \(MG=FM\). Write \(D=\det(uI_a+MM^\top)\). Then \(\det H=t^{b-a}D\), and after swapping roles \(\det H=(t+1)^{b-a}D\); the ratio has norm one under \(t\mapsto t+1\).

Eliminating x in the characteristic determinant adds \(t^{-1}ii^\top\) on the independent block. The clique part already adds \(cc^\top\) to H. The two-by-two determinant lemma therefore gives the marked characteristic determinant divided by \(\det H\) as
\[
t\bigl((1+tf)(1+(t+1)g/t)+h^2/t\bigr)
  = u(f+fg)+g+h^2+t(1+f+g).
\]
Swapping banks exchanges \(f,g\) and preserves \(h\). The constant term in this affine expression in t changes by \((u+1)(f+g)\), with the linear coefficient unchanged.

Since the inverse blocks are symmetric in characteristic two, \(f=\operatorname{tr}F\) and \(g=\operatorname{tr}G\). The rectangular determinant identity gives \(\det(uI_b+M^\top M)=u^{b-a}D\). Logarithmic differentiation yields \(f+g=(b-a)/u\) in \(\mathbb F_2(u)\). If the two bank sizes have the same parity, the normalized expression is unchanged. If their parity differs, its constant term changes by \(1+f+g\), which is exactly the conjugation \(t\mapsto t+1\). Either way the characteristic product at t and t+1 is unchanged. This yields equality of the half-characteristic norms because graph size is fixed and squaring is injective. For cards without x, the normalized characteristic determinant is instead \(1+tf\) and the norm is \(1+f+uf^2\); replacing f by g does not change it by the same trace identity. Thus the equality holds on all cards.

## Lower bound for *any* single observer, even after the unmarked pencil

Write \(C_0,C_1,I_0,I_1\) for the nonneighbors and neighbors of an arbitrary fixed observer on each bank.

* If \(C_0\) is empty, put x in the clique. If \(I_1\) is empty, put x in the independent bank. In either case the all-zero and all-one cross rectangles give marked split cographs: the augmented rows or columns are nested.
* Otherwise make all \(C_1\) rows full and all \(C_0\)-to-\(I_0\) edges absent. Put a constant bit \(\lambda\) on \(C_0\times I_1\). The two values of \(\lambda\) are distinct rectangles. Peel off the universal \(C_1\) vertices, then the now isolated \(I_0\) vertices. At \(\lambda=0\) the residual graph is a disjoint clique and a star (center x). At \(\lambda=1\) it is the join of \(I_1\) with the disjoint clique and singleton x. Both are cographs.

Every induced subset of each marked cograph has the same norm as an edgeless board of that size; this follows by recursion using disjoint union and global complement, or by the [induced-four-path factorization](https://github.com/eliottcassidy2000/math/commit/c1ac2a5690e3f91ac3b44b3d15cb03d625612758). Thus the entire marked pencil collides even on a fixed cograph fiber of the unmarked pencil. In particular, choosing the observer in response to the complete unmarked pencil cannot guarantee injectivity.

## Controls and scope

Compared both pictures by literal complementary matching-polynomial recurrences on all 37,477 cross-complement pairs with both bank widths from one to four. The structural proof works on each induced card for all widths. The reciprocal symmetry is a finite characteristic-two model of a transition losing one common register, not an absolute-shtuka construction.
