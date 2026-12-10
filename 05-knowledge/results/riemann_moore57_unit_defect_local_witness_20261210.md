# A rank-free low-defect witness and the six-unit Gewirtz cut

2026-12-10. Work only in the conditional degree-57 Moore matching-bank case of [the Gewirtz switch graph](heraclitus_moore57_gewirtz_switch_degree_defect_20261210.md). At **289** switches, six degree-13 vertices with all other degrees 10 cannot have a zero low–low defect block. In the four-unit profile at 286 switches the same local method replaces a Gram-rank census in the zero-block case and, more generally, demands at least two units of low–low defect. This is not an exclusion of 289 or the regular 280 equality case.

Suppose the high vertices each have degree 13, the other vertices have degree 10, and there are \(k\) high vertices. Use the previous identities
\[
 Z=(B^2+2B-8I-2J)/3,\quad Z{\bf1}=12a+Ba,\quad
 BZ-ZB=2({\bf1}a^\top-a{\bf1}^\top),
\]
where \(a\) is the high-indicator vector, and \(Z\) is integral entrywise nonnegative. Block order high, low:
\[
 B=\begin{pmatrix}H&U^\top\\U&L\end{pmatrix},
 \qquad Z=\begin{pmatrix}Q&W^\top\\W&D\end{pmatrix}.
\]
Write \(e=|E(H)|\), \(d_i=\deg_H(i)\), and \(s=\sum_{x<y}D_{xy}\). The low defect block \(D\) has zero diagonal.

## 1. A clean singleton detects a defect between two of its neighbors

Let a low vertex \(y\) have just one high neighbor \(i\) and a zero row of \(D\). Its \(W\)-row sums to one, hence is \(e_j\) for some high \(j\). The low–low commutator in row \(y\) and all low columns gives
\[
 W_{\bullet i}=U_{\bullet j}-(LD)_{y\bullet}^{\top}.
\]
The \((y,i)\) low–high commutator then gives \(1+(LW)_{yi}-H_{ji}=2\), since \(Q_{ii}=1\). In the \((y,j)\) defect equation,
\[
 H_{ij}+(LU)_{yj}+2\delta_{ij}-2=3W_{yj}=3.
\]
Substituting both identities yields the **local equality**
\[
 (LDL)_{yy}=4-2\delta_{ij}-2H_{ij}.
\]
Thus \(y\) is adjacent to both ends of some positive low-defect pair, and needs two units in its neighborhood if \(j\ne i\) and \(i,j\) are not adjacent. In particular a singleton rules out \(D=0\), without any rank assumption on \(U\).

Count such witnesses. Write \(b_y=\sum_iU_{yi}\), \(S=\sum_y b_y=13k-2e\), and \(C=\sum_y\binom{b_y}{2}\). The low row sums give \(\sum W_{yi}=S-2s\), and the high row sums then give \(\sum_{i<j}Q_{ij}=2e-k+s\). By the high–high defect equation,
\[
 C=k(k-4)+4e-\sum_i\binom{d_i}{2}+3s,
 \qquad S-2C=k(12-2k)+\sum_i(d_i-3)^2-6s.
\]
The number of singleton rows is at least \(S-2C=\sum_y b_y(2-b_y)\). At most \(2s\) of them can have a positive \(D\)-row. Each positive low pair \(x,x'\) has at most \(2+3D_{xx'}\le5D_{xx'}\) common neighbors, by its defect equation. Summing the local witness condition gives
\[
 \boxed{k(12-2k)+\sum_i(d_i-3)^2\le13s}.
\]
At four unit defects this forces \(s\ge2\). At six, \(s=0\) forces \(H\) to be 3-regular. In that equality case, \(S-2C=0\) and the absence of singleton rows imply \(b_y\in\{0,2\}\) for all lows. In particular the only nonzero rows of \(U\) are **duads** on the six highs.

## 2. The six-unit equality case fails on two triangular frames

A 3-regular simple graph on six vertices is the complement of a 2-regular one, so it is either a triangular prism or \(K_{3,3}\). Both have a partition of the six labels into two triples in which *all three duads of each triple occur as rows of \(U\)*. In the prism take the two triangular faces: each of their edges has one common high neighbor, hence its low overlap is \(-1+3Q_{ij}\), at least two by nonnegativity. In \(K_{3,3}\) take the two parts: each inner pair is nonadjacent with three common high neighbors, giving exactly the same overlap formula. A triangle's three vectors \(e_i+e_j\) span the three coordinate directions over \(\mathbf Q\), so \(U\) has full column rank. The inverse divides by two, an arithmetic distinction from the alternating null direction on a square or hexagon.

Now \(UW^\top=WU^\top\) implies \(W=UM\) with \(M=M^\top\): test against the orthogonal complement of the range of \(U\), then use a left inverse on both sides. Row sums give \(M{\bf1}={\bf1}\). The three sums of \(M\)-rows on each triangular frame are integral, because they are rows of \(W\); hence \(2M\) is integral. Eliminate \(LU\) between the low–high defect equation and commutator:
\[
 LU=3W-UH-2U+2J,\qquad UQ+LW-WH=2J
 \quad\Longrightarrow\quad Q=2M-3M^2+HM+MH.
\]
Fix row \(i\) and let \(x=2M_{i\bullet}\in\mathbf Z^6\), \(N=\|x\|_2^2\), \(A=\sum_{j\in N_H[i]}x_j\). The diagonal \(Q_{ii}=1\) demands
\[
 \sum_j x_j=2,\qquad 3N+4=4A.
\]
The closed neighborhood has four vertices, so \(A\le2\sqrt N\), giving \(N\le4\). The integer equation gives \(N\equiv0\bmod4\); \(N>0\), hence \(N=4\) and \(A=4\). But a norm-square-four integer row with sum two has either one \(+2\), or three \(+1\)'s and one \(-1\). In either case the sum over *any* subset is at most three. This excludes the six-unit equality case.

## Geometry and next test

The two triangular frames are genuine midpoint reconstruction: in each coordinate face of the standard simplex, the three observed duads are twice the three side midpoints. Alternating perturbations survive on even cycles (square and hexagonal frames) but a triangle kills that direction, leaving divisions by exactly two. Compare the [five-cube/Petersen duad construction](https://github.com/eliottcassidy2000/math/commit/5a568890) and the [octahedral facets of the domino hypersimplex](https://github.com/eliottcassidy2000/math/commit/871e7ce): in all three cases the edge incidence and its geometric realization must be kept distinct. The present obstruction concerns the conditional degree-57 board, not a polyhedral construction of the jump from the pentagon to the Petersen graph. The local witness uses the same preserve-the-layer principle as the [nonunit Hamilton seam](https://github.com/eliottcassidy2000/math/commit/791f4082), but the variables here are defect units, not winding. Next finite case: six unit defects with a small **positive** \(D\), or at 289 the non-unit degree profiles. Keep the two-neighbor witness before summing the budgets, rather than spending the same positive defect independently in every row.
