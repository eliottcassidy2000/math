# An intrinsic edge-cut test for a degree-57 Moore graph

This is a nonexistence probe with no affine, projective, or odd-cycle-template assumption. It does not prove nonexistence. The degree-57 question remains open; [Faber and Keegan](https://arxiv.org/abs/2210.09577) identify the gap in the earlier claimed nonexistence proof. The purpose here is to distinguish necessary conditions of **every edge** from obstructions to a freely chosen chart.

## 1. Every edge gives a reversible grid

Fix an edge \(xy\) in a diameter-two Moore graph of degree \(d\ge3\), and put \(q=d-1\). Let \(X=N(x)\setminus\{y\}\) and \(Y=N(y)\setminus\{x\}\). The \(2q+2\) vertices \(x,y,X,Y\) induce a double star: arcs inside a head's neighbors or between its leaves and the other head's leaves would give a triangle or square. Each pair \(a\in X,b\in Y\) has a unique common neighbor outside the double star. Distinct pairs give distinct sites, since a residual site cannot touch two vertices of \(X\) or of \(Y\). This labels the \(q^2\) residual sites as a \(q\times q\) grid.

Let \(T\) be the graph induced on the grid and \(M=I+A_T\) its closed-neighborhood matrix. Let \(R,C\) be the matrices that indicate a common row or common column, respectively (including the diagonal). Every residual site has \(q-1\) residual neighbors. Its **closed** neighborhood contains exactly one site in each row and one in each column: for a different row, its unique two-step path to that row's leaf in \(X\) supplies the required neighbor, and in its own row it supplies itself. The column argument is symmetric. In particular \(MR=MC=J\), \(MJ=qJ\).

The inherited route equation on grid sites becomes
\[
                         M^2-M=qI+J-R-C. \tag{1}
\]
Two sites sharing a row or column already have a common leaf neighbor off-grid, and have neither an edge nor a common grid neighbor. Two sites differing in both coordinates have exactly one route inside the grid, an edge or a two-step path. These are exactly the off-diagonal requirements of (1).

Conversely suppose a proposed grid has a symmetric Boolean matrix \(M\) with diagonal one, its rows each meeting every grid row and column once, and (1). Attach the two heads, their row and column leaves, and then each residual site to its row and column leaf. The same route tests recover a Moore graph. In fact, in this setup **(1) need only be checked modulo two**, or modulo any prime: closed neighborhoods of different sites in one row (or column) already partition the grid, by the per-row/per-column condition and symmetry. Thus the same-coordinate off-diagonal entries are exactly zero without a modular test. On different coordinates, \(M^2-M\) is nonnegative. The modular test forces it to be at least one. Its diagonal is exact, and row sums, equal to \(q^2-q\), force every different-coordinate entry to be exactly one. This leaves only a symmetric Boolean Latin-cube constraint and a binary quadratic constraint for an existence search.

## 2. A third exact address system is impossible

A perfect dominating set has exactly one member in every closed neighborhood, or \(M \mathbf1_D=\mathbf1\). If \(z\) is its intersection with a closed neighborhood, write \(z=0,1,\ldots,q\). The exact collision readout for any subset \(D\) is
\[
 \sum_u \binom{|D\cap N_T[u]|}{2}
 =\#\{\text{pairs in }D\text{ differing in both coordinates}\}+e_T(D).
\]
In fact two closed neighborhoods have intersection zero if their centers share a row or column, one if their centers differ in both and are nonadjacent, and two if the centers are adjacent. This is also a direct consequence of (1). For a perfect code there can be no pair differing in both coordinates. The occupied sites consequently lie entirely in one row or one column; the size is exactly \(q\) by counting contacts. Conversely every whole row or column is a perfect code.

Thus the hypothetical grid has **exactly 112 perfect dominating sets**, and **exactly two partitions into such sets**, since every row meets each column. These two address systems can be found from the abstract residual graph without labels, and the missing edge and its leaves can then be attached canonically. Any automorphism of the residual extends to that reconstruction. In particular a proposed forced involution exchanging the two systems would contradict [Ishida's no-involution result](https://arxiv.org/abs/2606.29183v2). The mere existence of two systems does not imply such an involution; proving it from the constraints would be substantial new progress.

For a proposed transversal code, with one point per row and column, the quadratic collision count is at least \(\binom{56}{2}=1540\) and some grid sites are left uncovered by those 56 closed neighborhoods. More explicitly an entire grid of \(56^2\) sites cannot be covered this way with fewer than 55 uncovered sites: writing \(m_u=|D\cap N_T[u]|\), the total surplus \(\sum_{m_u>0}(m_u-1)\) equals the number of uncovered sites, and \(\binom{m_u}{2}\le28(m_u-1)\) for \(m_u\ge1\). So even a transversal is not an approximate additional direction with only a handful of endpoint conflicts.

## 3. An exact integral obstruction: the closed-neighborhood Smith form

The constant mode of \(M\) is \(56\); the row and column contrasts span 110 independent kernel directions. On the 3025-dimensional interaction space of zero row and column sums, (1) gives \(M^2-M=56I\), so its eigenvalues are \(8,-7\), with multiplicities \(1617,1408\) by trace. The integer elementary divisors are much more specific than these real eigenvalues.

### Ranks over \(\mathbb F_2\) and \(\mathbb F_7\)

At either prime the matrix \(K=J-R-C\) has rank 110. Indeed \(Kz\) has coordinate \(t-r_i-c_j\), where \(t\) is the total sum and \(r_i,c_j\) are row and column sums. The attainable row/column total pairs form the 111-dimensional space with equal totals. Since \(56=0\) in either field, the kernel of this induced map consists of \(r_i=a,c_j=-a\), a one-dimensional space.

Modulo either prime, \(M^2-M=K\) and \(MK=-2J\). Thus the primary factor at eigenvalue 1 is semisimple, from \(M^3(M-I)=0\). On the zero-primary space \(M-I\) is invertible, so the rank of \(M\) there is the rank of \(K\). The eigenvalue 1 has multiplicity 1408 at prime 2 and 1617 at prime 7, by reducing the already determined characteristic polynomial. Consequently
\[
                 \operatorname{rank}_2 M=1518,\qquad
                 \operatorname{rank}_7 M=1727 .
\]
At prime 2 there are exactly 110 length-two zero Jordan blocks. At prime 7 the zero-primary square has rank one (use \(MK=-2J\)), so there is one length-three block and 108 length-two blocks. In particular these are two genuinely different quotient signatures of the same apparent incidence geometry.

### Why no factors 2 or 4 can appear

Let \(L_0\) be the integer zero-total lattice in the grid, \(W\subset L_0\) the integer row-and-column-zero lattice, and \(U_0\) the integer kernel lattice of \(M\). Since the real kernel consists of row and column contrasts, \(U_0\) consists of integer matrices of the form \(u_i+v_j\) with \(\sum u_i+\sum v_j=0\); integrality of \(u,v\) follows by fixing one row and one column. Let \(V\) be the saturated integer image, i.e. the integer matrices with every row sum and every column sum equal to a common integer. This is the orthogonal complement of \(U_0\). Each column of \(M\) is a permutation matrix in grid coordinates, with common sum 1. Thus its image surjects onto \(V/W\cong\mathbb Z\), and the torsion index is \([W:M(L_0)]\).

The row and column sums map \(L_0/W\) onto \(A_{55}\oplus A_{55}\), the pair of integer sum-zero lattices. Under this map \(U_0\) has image consisting of row sums all congruent to a residue \(a\bmod56\) and column sums all congruent to \(-a\bmod56\). Conversely each such residue-pair has representatives \(u,v\) with \(\sum u+\sum v=0\). The quotient by \(56(A_{55}\oplus A_{55})\) has order \(56^{110}\) and these residues span a subgroup of order 56. Therefore \([L_0:W+U_0]=56^{109}\). Since \(M\) kills \(U_0\),
\[
[W:M(L_0)]=\frac{|\det(M|_W)|}{56^{109}}
           =\frac{8^{1617}7^{1408}}{56^{109}}=2^{4524}7^{1299}.
\]
In fact the torsion exponent divides 56 directly: \(M(M-I)=56I\) on \(W\), so \(56W\subseteq M(W)\). With real rank 3026, the modular rank at 2 gives 1508 even invariant factors. Their valuations sum to \(4524=3\cdot1508\), and each valuation is at most three: each is **exactly three**. The modular rank at 7 gives 1299 factors divisible by 7, all necessarily of valuation one. Arranging invariant factors in divisibility order gives the full Smith list
\[
                         \boxed{1^{1518},\ 8^{209},\ 56^{1299},\ 0^{110}}.
\]

This is an obstruction to any proposed grid for **any** edge of a hypothetical degree-57 graph. It is not an inconsistency: the Smith values are necessary and arithmetically consistent. A direct subsequent route is to derive an incompatible rank or forced foliation exchange from the symmetric Boolean Latin-cube constraints, rather than assuming the degree-57 board is affine.

## 4. Control checks

The replay builds Petersen and Hoffman–Singleton, extracts the grid from one edge in each, and checks the quadratic identity and code classification directly. Petersen's 2-by-2 grid has four perfect codes and closed-neighborhood rank 2 over \(\mathbb F_2\). Hoffman–Singleton's 6-by-6 grid has twelve perfect codes and ranks 26 over \(\mathbb F_2\), 19 over \(\mathbb F_3\). The same general calculation gives Smith lists \(1^2,0^2\) and \(1^{19},3^7,0^{10}\), respectively. The degree-57 arithmetic is verified from the proof's symbolic parameters; no degree-57 graph was supplied to the checker.

Run **node audit.js**.
