# The even carousel extremum at every order: odd cuts repair rearrangement

**Theorem.** On \(n=2m\) vertices let \(A\) be real skew-symmetric with entries of magnitude at most one. If its zero graph contains a spanning subgraph all of whose degrees are odd, then for each \(k\ge1\)
\[
\operatorname{tr}|A|^{2k}\le\operatorname{tr}|T_m\otimes J_2|^{2k}.
\]
In particular \(\|A\|\le 2\cot(\pi/n)\). The norm and all moments are simultaneously maximized over the **balanced** box \(A\mathbf1=0\) by the antipodal-zero even carousel. This proves the conjectural all-even-order bound, beyond the [order-10 result](kaczynski_balanced_even_norm_order_ten_and_matched_equality_20261212.md). The hypothesis on zeros is equivalent to every connected component of the zero graph having even size: necessity follows from the degree sum, and on each even component one can select edges of a spanning tree from leaves inward to realize odd degrees.

The argument adapts [Fang–Huang's ordinary skew rearrangement](https://arxiv.org/html/2608.06238v1#S3). A direct tensor doubling fails, even on a missing matching. The repair uses a signed two-by-two block invisible to the paired-constant transfer.

## 1. A parity rectangle bound

For an indicator column \(x\) of support size \(q\) and a row \(y\in\{0,\pm1\}^n\) of support size \(r\), the objective \(y^\top Ax\) is at most the total of the pair costs \(|y_i x_j-y_j x_i|\) off the zero graph. Write \(h\) for the size of the overlap of the supports, and \(a,b\) for its two \(y\)-sign populations. Before omitting zero edges the exact total is \(rq-a^2-b^2\): outside the overlap count the \(rq-h^2\) ordered incidences; in the overlap only opposite-sign pairs contribute, with 2 each. Each of the types \(X=(1,0),Y=(0,\pm1),C=(1,1),D=(1,-1)\), in coordinates \((x,y)\), has within-type cost zero, each distinct pair of types costs 1 except \(C,D\), which costs 2. Neutral type \((0,0)\) has no cost.

We claim \(y^\top Ax\le rq-d(r,q)\) with the following rectangle deficit. Put \(H=\max(0,r+q-n)\).
* If \(H=0\), the deficit is 1 when \(r+q=n\) and both are odd, and 0 otherwise.
* If \(H>0\) is odd, the deficit is \((H^2+1)/2+1\).
* If \(H=2l>0\) and both sizes are even, the deficit is \(2l^2+2(l\bmod2)\).
* If \(H=2l>0\) and both sizes are odd, the deficit is \(2l^2+1+(l\bmod2)\).

Proof: any odd-sized set has an odd number of zero edges crossing its cut (count in the chosen all-odd subgraph). At \(h=H>0\) there are no neutral vertices and the \(X,Y\) populations are \(n-r,n-q\). If \(H\) is odd, at least two types are odd (in fact one of \(X,Y\) and one of \(C,D\)), losing at least one unit on a cut. If \(H=2l\), first take \(a=b=l\). With both sizes even, \(X,Y\) are even, and for odd \(l\) the two cuts around \(C,D\) cost at least two: if one edge services both cuts, its cost is 2. With both sizes odd, \(X,Y\) themselves force at least one unit, and odd \(l\) gives four odd cuts and forces two. An unequal split increases \(a^2+b^2\) by at least 2 in the even case, paying for the maximal listed zero-edge loss by itself. For \(h>H\), the minimum complete-graph loss \(\lceil h^2/2\rceil\) already pays the listed bound: the increment is at least 3 for \(H\ge2\), and equals 1 from \(H=1\) to 2. If \(H=0\) and \(r+q=n\) with both odd, at zero overlap the odd cuts of \(X,Y\) force one omitted unit, and positive overlap already costs one. This establishes every case.

## 2. A comparator that spends the parity bit without increasing the norm

Use zero-based block indices \(i,j=0,\ldots,m-1\), \(L=K_m\) from Fang–Huang, so \(L_{ij}=1\) for \(i+j<m-1\), zero for equality, and \(L_{ij}=(-1)^{i+j-m}\) otherwise. Define \(B_{ij}=1\) exactly where \(L_{ij}=-1\); set
\[
M=L\otimes J_2 + B\otimes
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
\]
The top-left \(r\times q\) rectangle sum of \(M\) is \(rq-d(r,q)\). One way to verify the arithmetic: for \(r=2R+\epsilon,\ q=2Q+\zeta\), start with four copies of the \(R\times Q\) rectangle of \(L\). Add \(2\epsilon\) copies of the next row and \(2\zeta\) copies of the next column to the respective existing range, and, if both odd, the corner \(L_{R,Q}+B_{R,Q}\). In a new row or column the losses relative to ones start with \(1,0,2,0,2,0,\ldots\) from the anti-diagonal; their first \(s\) terms sum to \(s\) for odd \(s\), \(s-1\) for positive even \(s\), and zero for \(s=0\). Full rectangles of \(L\) have deficit \(\lceil(\max(0,R+Q-m))^2/2\rceil\). Substitution gives the four cases above. In particular \(n=6,r=q=5\) requires sum 16, whereas plain \(L\otimes J_2\) gives 15. The deficit 9 is attained here by matching the singleton \(X,Y\) to each other and pairing within each of the two doubletons \(C,D\), choosing every remaining orientation to maximize its individual objective.

Each sequence of column sums of the first \(r\) rows of \(M\) is nonnegative and nonincreasing. For even \(r\) this is the duplicated Fang–Huang prefix. For \(r=2R+1\), a column block \(j\) has parameter \(u=R+j-(m-1)\le R\). If \(u<0\) the two weights are \(2R+1\), if \(u=0\) they are \(2R\); for \(u\ge1\) the base two weights are \(2(R-u)+1\). Add \((1,-1)\) when \(u\) is positive even. These pairs are nonnegative and decrease across their boundaries.

Consequently \(M\) sends nonnegative decreasing vectors to nonnegative decreasing vectors (use symmetry and the column-prefix statement), and preserves weak majorization by summation by parts. The parity rectangle bound extends to all real \(x\): switch its signs and sort it, then write the sorted absolute vector as a positive combination of initial indicators. For any signed row \(y\) of support \(r\), bound all these indicators using the same comparator, yielding
\[
(Ax)^*\prec M x^*,
\]
where \(*\) sorts absolute values in descending order. This gives \((A^k e_j)^*\prec M^k e_1\) for every \(k\).

## 3. Why the repair is free for all the spectral moments

The two summands of \(M\) act on orthogonal subspaces, the pair-constant and pair-difference vectors. The second summand kills \(e_1\) because the first block row and column of \(B\) are zero. Therefore for \(k\ge1\), \(M^k e_1=(L\otimes J_2)^k e_1\), exactly. Fang–Huang's signed-permutation comparison identifies \(L^2\) with \(-T_m^2\), preserving the first coordinate, and the signed cyclic shift makes all diagonals of \((-T_m^2)^k\) equal. Since \(J_2^{2k}\) has diagonal \(2^{2k-1}\), this gives
\[
n\|M^k e_1\|^2
=2^{2k}\operatorname{tr}|T_m|^{2k}
=\operatorname{tr}|T_m\otimes J_2|^{2k}.
\]
Weak majorization of every column and the sum of squared norms prove the theorem. The case \(m=1\) is trivial. For the balanced skew box, each vertex of the polytope is integral by total unimodularity of the circulation incidence matrix. Its nonzero degree is even by balance, hence its zero degree is odd. The Schatten \(2k\)-norm to the power \(2k\) is convex and therefore bounded by its maximum on these vertices. To attain equality, conjugate \(T_m\otimes J_2\) by a diagonal sign matrix putting opposite signs on the two positions of each pair. The result is balanced, has the same singular values, and after the circular ordering is the antipodal-zero carousel. Finally the cotangent spectrum gives the norm \(2\cot(\pi/n)\).
