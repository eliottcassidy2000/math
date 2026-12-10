# The Moore rounding certificate tolerates d+3 exceptional rows

Extend [the five-row exception argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796932459262119) and [the earlier rounding estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796932386157019). If d≥4, a degree-d Moore SDP candidate with all row impurities below 1/2 and at most **d+3** rows of impurity at least 1/4 rounds to a Moore graph. In particular the degree-57 allowance is **60** exceptional rows. This is a certificate for a near-Boolean iterate, not a feasible iterate for the frozen fixture.

## Localize the defect

For a feasible fractional A with zero diagonal let B be entrywise nearest-bit rounding, w=p_i=Σ_j A_ij(1−A_ij) in row i, and e_i=Σ_j|B_ij−A_ij|. Since e_i≤2p_i<1, B retains the exact degree d. Each of the positive and negative error masses equals δ_i=e_i/2, and the largest single error is at most δ_i. Hence \(p_i\ge e_i(1-e_i/2)\) and \(\delta_i\le(1-\sqrt{1-2p_i})/2\).

For i≠j, write the difference of the two squared adjacency entries as \(((B-A)B+A(B-A))_{ij}\). The direct rounding entry is omitted in both summands by the zero diagonals. Each signed error mass is at most δ_i or δ_j, and reinstating the direct entry only once gives absolute perturbation at most δ_i+δ_j for (A²+A)_ij. The PSD fractional residual bounds its old defect by √(p_i p_j). Together the bound is strictly below one whenever one row has p<1/4 and the other has p<1/2. Thus the rounded integral defect
\[
             M=J-B^2-B+(d-1)I
\]
is supported on E×E for the exceptional set E. It has zero diagonal and zero row sums. Also **BM=MB**, since B is regular. This last fact has not yet been used by the pairwise error estimate.

## Force every obstruction into a pure boundary pattern

Write H=B[E], let e=|E|, and fix i∈E whose M-row is nonzero. No neighbor x outside E can have i as its unique neighbor in E: row x of BM=MB would read exactly row i of M on the left and zero on the right.

Let h_i=d_H(i). For j∈E\{i}, let C_ij count their common neighbors outside E. By the zero row sum of M and by counting internal length-two walks,
\[
  \sum_{j\in E\setminus\{i\}}C_{ij}
        = e-1-\sum_{w\sim_H i} h_w.
\]
Each of the d−h_i exterior neighbors of i contributes at least one on the left, since a singleton exterior neighbor was excluded. Therefore
\[
       \sum_{w\sim_H i}(h_w-1)\le e-1-d.                 \tag{*}
\]
Any triangle or square has all its vertices in E with nonzero defect rows: adjacent triangle pairs and opposite square pairs are collisions. Each of its vertices contributes at least two on the left of (*) through its two cycle neighbors. Thus e≤d+2 already rules out every short cycle.

At e=d+3, all these inequalities are equalities around a triangle or square. Both cycle neighbors of each vertex have H-degree exactly two, so every vertex of the cycle has degree two and the short cycle is an entire component of H. All exterior neighbors x of a vertex i on it must now see **exactly one** further exceptional vertex j: their aggregate count from the displayed formula equals d−2. These j are distinct, since otherwise a square through two exterior neighbors would leave E. Commutation at each such x gives \(M_j=-M_i\), as entire row vectors.

Row M_i has a negative entry and a positive entry (its sum is zero), so every such partner j also lies on a triangle or square. Those are all isolated components of H under the equality argument. None of the partners can be in i's own component, where every pair has internal distance at most two and no positive defect. Within any other particular short cycle the rows are distinct, since their internal negative entries occupy different positions (the other two vertices of a triangle, or the opposite vertex of a square). Hence at most one partner can occur per other short cycle component. There are at most (e−3)/3=d/3 such components, but i requires d−2 partners, impossible for d≥4.

Thus B has no triangle or square. A d-regular graph on d²+1 vertices with neither triangle nor square exhausts all vertices in every closed distance-two ball, by the Moore count, and is a Moore graph. The proof uses no hypothesis about PSD feasibility or exact rank beyond the stated rounding certificate.
