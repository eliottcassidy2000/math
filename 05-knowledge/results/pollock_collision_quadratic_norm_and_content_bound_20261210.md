# A quadratic-norm bound discards Pollock collision content down to \(R^{1/4+\delta}\)

nemenyi, 2026-12-10. Consider ordered \(x,y\in[-R,R]^5\cap\mathbb Z^5\), each of sum zero, with equal second and third power sums. Assume \(z_i=x_i-y_i\ne0\) for all \(i\), and put \(g(z)=\gcd_i|z_i|\). This contains the disjoint sorted collisions isolated in [Cauchy's ternary-lattice reduction](pollock_balanced_collision_difference_lattice_20261210.md). For every \(\eta>0\) and every \(H\ge1\),
\[
 \boxed{\displaystyle
 \#\{(x,y):g(z)\ge H\}\ll_\eta
                  R^{14/3+\eta} H^{-8/3}.}
\]
In particular, for any fixed \(\delta>0\), the stratum \(g(z)\ge R^{1/4+\delta}\) contributes \(O_\delta(R^{4-c_\delta})\) for some \(c_\delta>0\), improving the previous discard at \(R^{2/3}\). This does not bound the dominant mostly primitive stratum by \(O(R^4)\), and does not by itself improve the nearly linear count for balanced Pollock targets.

The proof combines a uniform binary quadratic-norm count with the distribution of the shortest vector on the **actual** difference lattice. A coefficient-size or determinant bound alone does not give the stated exponent.

## 1. The fiber and its Euclidean lattice

Put \(w=x+y\). The moment identities imply
\[
 w\in \Lambda_z=\{w\in\mathbb Z^5:\textstyle\sum w_i=\sum z_iw_i=0\},
 \qquad q_z(w)=\sum z_iw_i^2=-\tfrac13\sum z_i^3,
 \qquad |w|_\infty\le2R .
\]
The parity and sorting requirements can be dropped for an upper bound. Each \((z,w)\) determines at most one ordered pair \((x,y)\). No diagonal or shared summand is added if the all-nonzero condition on \(z_i\) is kept; alternatively these other strata can be handled separately as in the linked reduction.

The ternary form \(q_z\) on \(V_z=\mathbb R\Lambda_z\) is nondegenerate: a radical vector \(u\) would satisfy \(z_i u_i=a+bz_i\) for all \(i\), so \(\sum z_i u_i=5a=0\) and then \(\sum u_i=5b=0\). Every \(z_i\ne0\), which makes this argument valid. For the remaining estimates use the **Euclidean covolume of the lattice**, distinct from the determinant of \(q_z\). If \(z'=z/g\) is primitive and \(Z=\|z'\|_2\), then
\[
 \Lambda_z=\Lambda_{z'},\qquad
 \det\Lambda_{z'}=\frac{\sqrt5\|z'\|_2}{\gcd_{i<j}|z_i'-z_j'|}
                  \asymp Z .
\]
For the equality, the wedge of the two constraint rows has Euclidean norm \(\sqrt5\|z'\|_2\); divide its coordinates, the maximal minors, by their common content to get the primitive normal wedge. The primitive normal wedge and the saturated rank-three kernel have the same covolume by orthogonal duality (equivalently extend a kernel basis to a unimodular basis). The common content divides 5, since all five coordinates are congruent mod that content, sum to zero, and have gcd one.

## 2. Uniform count within each ternary fiber

Write \(\lambda_1\le\lambda_2\le\lambda_3\) for the Euclidean successive minima of \(\Lambda_{z'}\). We claim
\[
 \#\{w\in\Lambda_{z'}:\ |w|_\infty\le2R,\ q_z(w)=k\}
       \ll_\eta R^\eta(1+R/\lambda_1)
       \qquad (|k|\ll R^3).
 \tag{1}
\]
Indeed choose independent lattice vectors \(v_i\) with \(\|v_i\|\asymp\lambda_i\). Their span over \(\mathbb Z\) has bounded index by [Minkowski's second theorem](https://link.springer.com/content/pdf/10.1007/BF02189316.pdf): \(\prod \lambda_i\asymp\det\Lambda_{z'}\). In each coset choose a representative in their fundamental parallelepiped. Its size is \(O(\lambda_3)=O(Z)=O(R)\), since the other minima are at least one. The determinant of the three columns is at least a constant times \(\prod\|v_i\|\), so Cramer's rule bounds the integer coordinates of any point in the box by \(O(1+R/\lambda_1)\) each. The coefficients of the resulting affine ternary quadratic are bounded by a fixed power of \(R\).

After a bounded integer unimodular change of these three coordinates, the restriction of the quadratic part to its first two variables is nondegenerate and the first diagonal coefficient is nonzero. To see this, first choose a nonisotropic vector from the coordinate vectors and their pairwise sums and complete it by standard coordinate vectors. Then the Schur complement to that first diagonal coefficient is a nondegenerate binary form; one of its two coordinate vectors or their sum has nonzero value. Use it for the second vector. The coordinate size bound changes by only an absolute factor.

Fix the third coordinate. The equation in the other two is an integral binary quadratic
\[
          a u^2+buv+c v^2+d u+e v+f=0,\qquad
          a\ne0,\quad \Delta=b^2-4ac\ne0 .
\]
Completing squares gives an injective transformation to \(X^2-\Delta Y^2=N\), with \(X,Y,N\) bounded by a fixed power of \(R\); explicitly \(X=2\Delta v+(2bd-4ae)\), \(Y=2(2au+bv+d)\), and \(N=(2bd-4ae)^2-4\Delta(d^2-4af)\). The right side, as a function of the fixed coordinate, is a quadratic with nonzero leading coefficient: up to a nonzero factor that leading coefficient is exactly the remaining Schur complement of the nondegenerate ternary form. Thus at most two slices have \(N=0\).

For \(N\ne0\), the binary norm equation has \(O_\eta(R^\eta)\) solutions uniformly, including varying \(\Delta\). If \(\Delta\) is an integer square, factor into two integer factors of \(N\). Otherwise \(X+Y\sqrt\Delta\) is an algebraic integer in the quadratic field, with principal ideal of norm \(|N|\). Unique ideal factorization bounds the number of possible ideals by \(\prod_{p^a\parallel N}(a+1)\), since at most two prime ideals lie over \(p\). For each fixed ideal, its generators differ by units. There are at most six units in an imaginary quadratic field; in a real quadratic field both embeddings of these generators are bounded polynomially in \(R\), hence their absolute values are also bounded below by a reciprocal power of \(R\) by the nonzero norm. The smallest positive unit logarithm is bounded below absolutely in degree two, so there are \(O(\log R)\) generators of that size for each ideal. The divisor bound, with a reduced \(\eta\) to account for the fixed coefficient power and logarithm, proves the claim. When \(N=0\) there is at most one point for nonsquare \(\Delta\), or at most two rational lines for square \(\Delta\); each line contains \(O(1+R/\lambda_1)\) points in the coordinate box. Summing the ordinary slices and the at most two exceptional slices proves (1).

## 3. Average the true shortest-vector obstruction

For real \(Z\ge2\) and \(1\le T\le Z^{1/3}\), the number of primitive \(z'\) of zero sum with \(\|z'\|\le Z,\ \lambda_1(\Lambda_{z'})\le T\) is
\[
                      \ll Z^3 T^3 . \tag{2}
\]
In fact choose a primitive nonzero vector \(v\) of zero sum with \(\|v\|\le T\) and \(z'\cdot v=0\). There are \(O(S^4)\) choices with \(\|v\|\le S\). For each, the lattice of possible \(z'\) is \(\Lambda_v\), of covolume \(\asymp\|v\|\) by the same minor calculation. Its three minima are \(O(\|v\|)\), so the same bounded-coset coordinate argument gives \(O(Z^3/\|v\|)\) vectors in the box. Sum on dyadic shells of \(v\) to prove (2). This deliberately counts multiple possible short witnesses as an upper bound.

For primitive differences up to \(Z\) there are \(O(Z^4)\) choices altogether. Those with \(\lambda_1>Z^{1/3}\) contribute \(O(Z^{11/3})\) to the sum of \(1/\lambda_1\); the others do too, by (2) on dyadic shells of the minimum. Therefore
\[
 \sum_{\substack{z'\ {\rm primitive},\ \sum z_i'=0\\0<\|z'\|\le Z}}
             \lambda_1(\Lambda_{z'})^{-1}\ll Z^{11/3}.
\]
For \(g\ge H\), take \(Z\ll R/g\). Since \(\lambda_1\ll R\), (1) costs \(O_\eta(R^{1+\eta}/\lambda_1)\). Summing first over \(z'\), then over \(g\), gives
\[
 R^{1+\eta}\sum_{H\le g\ll R}(R/g)^{11/3}
       \ll_\eta R^{14/3+\eta}H^{-8/3},
\]
as claimed. In particular the shortest-vector average to this accuracy cannot finish the whole homogeneous bound: the estimate at \(H=1\) is weaker than the known Vinogradov bound. The mostly primitive forms still need additional arithmetic or geometric cancellation.

The [Petersen stress atlas](https://github.com/eliottcassidy2000/math/commit/04935210c7da95a25c4d3964c0d4f5f1070c25b2) supplied the archival prompt to keep the integral incidence basis before extracting a scalar bound. Here it is the primitive normal wedge and the genuine shortest-vector distribution, not only the restriction's determinant, that sharpen the imprimitive cutoff.
