# Large Lonely Runner census classes require logarithmically many phase queries

In the [dyadic collision class](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md), set \(D=2^s\ge4\), \(n=2D-1\), \(M=2D^2\), and use the alternatives
\[
V_m=\{D,2D,\ldots,(n-1)D,mn\},\qquad 1\le m<D,\quad m\ {\rm odd}.
\]
They have the same ordinary rational-grid census. A query chooses an arbitrary rational grid and imposes one additional closed phase gate of radius \(1/(2D)\), then returns the good-point count. A deterministic strategy, even **adaptive** and given the entire class in advance, requires at least
\[
\left\lceil \log_4 K_D\right\rceil\quad\text{queries in the worst case},\qquad
K_D=\#\{m<D:m\text{ odd},\ (m,2D+1)=1\}.
\]
In particular the lower bound is \((1/2-o(1))\log_2 n\) as \(D\) runs over powers of two. There is no uniform finite phase-query budget across runner counts. This is a lower bound; it does not assert that logarithmically many queries suffice.

## Only four possible answers on the coprime subfamily

The only difference between candidates is the deleted subset of the isolated scaled-core phases at reduced denominator \(M\). If \(M\nmid q\), the q-grid gives no distinguishing information. If \(M\mid q\), the query variation is just the number of deleted phases lying in the query's excluded open arc. In fact the common positive intervals and the undeleted-core baseline contribute the same offset for every candidate, and the total number deleted by each candidate is the same.

Write the isolated phase as \(a/M\), with \(a\) odd. A candidate's additional \(mn\)-gate deletes it only when its residue \(b=mn\,a\bmod M\) has a signed representative \(|b|<D\). For any query phase we can represent \(a\) in one open interval of length \(2D\) (take the appropriate integer lift even if the arc wraps). Hence the points being counted are odd-coordinate lattice points in an open square of side \(2D\), with
\[
b\equiv mn\,a\pmod M.
\]
We may ignore the restriction \(a\not\equiv\pm1\bmod2D\), which can only further decrease the number of points. Subtract a fixed odd-coordinate solution and divide both coordinates by two. The resulting affine chart has coordinate widths strictly less than \(D\) between any two points, and differences \((u,v)\) live in the integer lattice
\[
v\equiv mn\,u\pmod {D^2},
\]
of determinant \(D^2\).

Four points in the square must be collinear: if not, their convex hull can be triangulated using all four, into at least two nondegenerate lattice triangles, each of area at least \(D^2/2\), whereas the bounding rectangle of the four points has area strictly less than \(D^2\). If four are collinear, order them along their line and take the shortest adjacent displacement in that direction. Since both coordinates vary monotonically, its coordinates satisfy \(|u|,|v|<D/3\), and at least one is nonzero.

Using \(n=2D-1\), the lattice congruence gives \(mu+v=2Dk\) for an integer \(k\), because \(D^2\) is divisible by \(2D\). It also gives \(mu-k\equiv0\bmod D/2\), or \(k+v\equiv0\bmod D/2\). But
\[
|k|\le\frac{m|u|+|v|}{2D}<D/6
\]
since \(m+1\le D\). Therefore \(|k+v|<D/2\) and \(k=-v\). Now \(mu=-(2D+1)v\), and if \((m,2D+1)=1\) this forces \(2D+1\mid u\), impossible for a nonzero such displacement. Thus there are at most three deleted points in the arc on this whole subfamily. The actual counts have at most four possible values at any node of any adaptive tree.

A four-branch tree of depth \(r\) has at most \(4^r\) leaves. Each of the \(K_D\) alternatives has a distinct good-time set, so zero-error identification requires the claimed depth.

## Size of the subfamily

Put \(P=2D+1\) and let \(\omega(P)\) be its number of distinct prime divisors. For a squarefree divisor \(d\mid P\), the number of odd multiples of \(d\) in \([1,D)\) is \(D/(2d)+O(1)\). Inclusion–exclusion gives
\[
K_D=\frac D2\frac{\varphi(P)}P+O(2^{\omega(P)}).
\]
The elementary factorial bound for a product of distinct primes gives \(\omega(P)=o(\log P)\), and \(\varphi(P)/P\ge2^{-\omega(P)}\). Therefore \(K_D=D^{1-o(1)}\) and the logarithmic query lower bound follows. The argument allows arbitrary real phases as well: no restriction to a phase mesh is needed.
