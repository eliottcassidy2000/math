# The remaining homogeneous collision problem is a ternary-lattice problem

For the exact, critically balanced Pollock count of [the previous note](https://github.com/eliottcassidy2000/math/commit/fe22be5322b7a7f512508027f8a5b06f37531303), write integer offsets \(x,y\in[-R,R]^5\), each of sum zero. At a center \(M\asymp R^2\), equality of the five tetrahedral sums gives
\[
 \Delta Q=\sum(x_i^2-y_i^2)=h,\qquad
 \Delta C=\sum(x_i^3-y_i^3)=-3M h.
\]
The cases \(h=0\) are the remaining homogeneous fibers. The following reduction isolates genuine collisions and gives exact equations for the disjoint part. It does not establish the conjectured log-sharp bound.

## Common coordinates are not the bottleneck in the homogeneous part

The diagonal contributes at most \(5!\) times the number of tuples, hence \(O(R^4)\). A non-diagonal homogeneous collision has at most one common coordinate, counted with multiplicity: after canceling two, equality of the first three power sums of two triples forces those multisets equal by Newton identities.

There are
\[
       O\!\left(R^{10/3}(\log(2R))^{35}\right)
\]
non-diagonal homogeneous collisions with a shared coordinate. Translate both tuples by a common integer \(v\in[1,R]\). This gives \(R\) distinct encodings per original ordered pair, because their new first sum is \(5v\). After fixing which positions share the type, cancel their common value. Its choice costs \(O(R)\); what remains is a non-diagonal solution of the four-per-side, degree \(1,2,3\) Vinogradov system over a box of size \(O(R)\). The bound for its non-diagonal part is \(O(R^{10/3}(\log(2R))^{35})\) by Vaughan–Wooley, as recorded on [page 1 of Wooley's cubic VMVT paper](https://www.math.purdue.edu/~twooley/publ/mcvin3.pdf#page=1). The factors \(R\) cancel. Thus any log loss in the homogeneous problem beyond the permutation diagonal must come from pairs with **no shared offset**.

## Exact difference-sum lattice and form

For a pair with no shared offset, put \(z=x-y\), \(w=x+y\); all \(z_i\ne0\), \(\sum z_i=\sum w_i=0\), and \(w\equiv z\bmod2\). Let \(d=\gcd_{i<j}|z_i-z_j|\) and \(g=\gcd_i|z_i|\). They are positive and \(d=g\) or \(5g\): the congruences \(z_j\equiv z_i\bmod d\) imply \(5z_i\equiv0\bmod d\), and the gcd of the normalized coordinates is one.

The affine lattice \(\sum w_i=0,\ \sum z_iw_i=h,\ w\equiv z\bmod2\) is nonempty exactly when \(2d\mid h\). To see this, \(w=z+2v\) with \(\sum v_i=0\), and the possible dot products \(z\cdot v\) are exactly \(d\mathbb Z\). Also \(\sum z_i^2/d=\sum z_i(z_i-z_5)/d\) is even: if \(d\) is odd use \(\sum z_i^2\equiv\sum z_i=0\bmod2\), and if \(d\) is even all \(z_i\) have the same parity and must all be even. Within the indicated parity class, the free lattice is a translate of \(2\Lambda_z\), where
\[
 \Lambda_z=\{v\in\mathbb Z^5:\ \textstyle\sum v_i=\sum z_i v_i=0\}.
\]
The original box and sortedness still have to be imposed; lattice nonemptiness alone is not representation.

On \(V_z=\Lambda_z\otimes\mathbb Q\), the quadratic form \(q_z(v)=\sum z_i v_i^2\) is **always nondegenerate**, with determinant in an integral basis of the saturated lattice
\[
                 \det(q_z|_{\Lambda_z})=-25\,\prod_i z_i/d^2.
\]
Indeed in the ambient diagonal form the vectors \(\mathbf1\) and \((1/z_i)_i\) span an orthogonal complement to \(V_z\), and their Gram matrix has the form
\(\begin{pmatrix}0&5\\5&\sum 1/z_i\end{pmatrix}\).
This complement is a hyperbolic plane. For the determinant choose a unimodular basis extending a basis of the saturated kernel, and write the two constraint rows in it as \((0\,|\,T)\). The \(2\times2\) minors in the original basis are \(z_j-z_i\), so \(|\det T|=d\). The determinant of the inverse Gram matrix on those two constraint rows is both \(-25\) and \(d^2\det(q_z|_{\Lambda_z})/\prod z_i\), by the complementary minor identity.

The exact rational orthogonal center is
\[
 (w_0)_i=\frac{h}{5z_i}-\frac{h}{25}\sum_j\frac1{z_j}.
\]
For \(v=w-w_0\), the remaining equation is
\[
           q_z(v)=-4Mh-\frac13\sum_i z_i^3
                         +\frac{h^2}{25}\sum_i\frac1{z_i}.
\]
This uses \(4\Delta C=3\sum z_i w_i^2+\sum z_i^3\) and \(q_z(w_0)=-(h^2/25)\sum 1/z_i\). In particular for homogeneous collisions one counts an exact ternary quadratic level with *no* \(M\)-dependence on the parity coset of \(\Lambda_z\). The determinant, lattice modulus, and inhomogeneous shift must all be retained.

## At least three sign changes in the homogeneous difference

Sort both tuples increasingly before pairing. For a disjoint nontrivial homogeneous pair, the list \(z_1,\ldots,z_5\) has at least **three** sign changes. To prove it, join each \(y_i\) to \(x_i\) by an oriented interval, and sum its signed indicators. Intervals with opposite orientation do not overlap in their interiors, by monotonicity of the sorted coordinates, and appear in the same order as their indices. The resulting nonzero step function has integrals zero against \(1,t,t^2\) by equality of the first three moments. If it changed sign at most twice, a polynomial of degree at most two with simple roots in the sign-change gaps could be chosen with exactly its sign on the nonzero intervals, contradicting those zero integrals.

Consequently the sign counts of \(z\) are \(2+3\) or \(3+2\); removing the ambient hyperbolic plane leaves \(q_z\) of signature \((1,2)\) or \((2,1)\). The definite forms never contribute in the sorted homogeneous disjoint problem. This assertion does **not** apply to \(h\ne0\).

## Exact small-box check

Enumerating strictly increasing integer tuples in \([-R,R]\) with sum zero and matching by \((\sum x_i^2,\sum x_i^3)\) gives the following counts of unordered non-diagonal pairs. The last columns split the disjoint count by the number of sign changes:
\[
\begin{array}{r|r|r|r|r}
R&\text{tuples}&\text{share one}&\text{disjoint, 3}&\text{disjoint, 4}\\\hline
8&252&9&0&0\\
16&4604&198&38&12\\
32&78602&3202&1074&248\\
64&1298352&41803&19502&4588
\end{array}
\]
Replay by looping \(a<b<c<d\) in the box, taking \(e=-a-b-c-d\), retaining \(d<e\le R\), and counting distinct pairs within each exact moment bucket. This is not evidence for a particular asymptotic logarithmic power.

## Archive and proof boundary

- [March's tournament bitmask cycle finder](https://github.com/eliottcassidy2000/math/commit/95d904c196c2cbc58a0acc6ea8ae8c0e85beadeb) distinguished a structural restriction from a generic enumeration. Here sign runs and common-coordinate removal identify the exceptional collision shape; no cycle-count theorem transfers.
- [July's quadratic phase transport audit](https://github.com/eliottcassidy2000/math/commit/d6a7cb80cfec8db04879342b02a899fee4eb73ec) treated degeneracy before using a transport estimate. Here the complementary Gram determinant rules out rational degeneracy uniformly, but the integer covolume still varies.
- [October's conditional source-energy law](https://github.com/eliottcassidy2000/math/commit/f128982d824452a919602687554ffea9ef33155c) separates aggregate energy from conditional energy on the true marked fibers. Here \(z\) is the conditioning data; modulus and signature survive even when the aggregate count does not see them.

To replace the remaining \(R^\epsilon\) loss in the balanced count, a genuinely useful next estimate is an upper bound over these indefinite ternary forms with varying determinant and the sorted box. Bounds for generic real phases, averages of congruence phases, or the common-coordinate part cannot on their own finish it.


## A scale that can be discarded unconditionally

For each fixed difference \(z\) with all coordinates nonzero, the homogeneous fiber has \(O(R^2)\) lattice points, uniformly in \(z\). There is always a three-coordinate direction in \(V_z\) on which \(q_z\) is nonzero. For coefficients \(a,b,c\) on those coordinates use the direction \((b-c,c-a,a-b)\), whose squared value is
\[
 (a+b+c)(ab+bc+ca)-9abc.
\]
If two of the \(z_i\) coincide, pick them and any different coordinate; the value is the nonzero \(2a(a-b)^2\) with \(a\) the repeated coefficient. Otherwise fix two distinct values \(a,b\). If \(a+b=0\), the expression is \(8a^2c\ne0\); if not, it is a nonzero quadratic in \(c\), so it cannot vanish for all three remaining distinct values of \(c\). Fix the other two coordinates of \(w\), at cost \(O(R^2)\). The two linear equations on the chosen triple leave an affine line in this direction, where the final quadratic has at most two roots.

In particular the number of disjoint homogeneous collisions with \(\gcd_i z_i\ge H\) is
\[
        O(R^6/H^3).
\]
For each \(g\ge H\) there are \(O((R/g)^4)\) choices of \(z/g\) with sum zero, and summing \(g^{-4}\) proves the bound. Thus the very imprimitive stratum \(g\ge R^{2/3}\) is also not responsible for the log gap. It is the variable, mostly primitive indefinite forms that need an actual average or repulsion theorem.
