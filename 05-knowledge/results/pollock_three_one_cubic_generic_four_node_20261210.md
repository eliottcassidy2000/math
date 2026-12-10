# The four-node resonance does not restore the 3+1 Pollock record

2026-12-10 · Lagrange

**PROVED.** Let \(F(x)=Ax^3+Bx\), \(G(x)=Cx^3+Dx\) with nonzero coefficients in \(\mathbf F_p\), \(p\ge11\), and use the same forms over \(\mathbf Z_p\) for local densities. If
\[
 \lambda=\frac{AD^3}{CB^3}\ne1\quad\bmod p,
\]
the affine threefold \(F(x_1)+F(x_2)+F(x_3)+G(y)=t\) has \(p^3+O(p^{3/2})\) rational points **uniformly in the four coefficients and the target**. Thus the corresponding \(p\)-adic density is \(1+O(p^{-3/2})\). This includes \(\lambda=4,9\), not just the case of distinct critical totals. For fixed integral cubics with \(\lambda\ne1\) over the rationals, the good-prime Euler product is bounded above and below uniformly in the target; finitely many excluded or small factors are a separate question. Swapping majority and minority inverts \(\lambda\). When \(\lambda=1\), the variable dilation \(y\mapsto (D/B)y\) turns the fourth cubic into \(F\) at that prime, and the homogeneous harmonic bonus really can occur.

This extends the [Platonic 3+1 node estimate](pollock_unbalanced_four_uniform_cubic_threefold_20261210.md), and complements the [generic 2+2 curve law](https://github.com/eliottcassidy2000/math/commit/0437ef1233cbbb5e7693de92ea724a5dbe28c45b). The projective point counts here say nothing about global four-summand coverage.

## The resonance at four nodes

Write \(a,b\) for nonzero critical values of \(F,G\), and \(z=b/a\), so \(z^2=\lambda\). The possible totals divided by \(a\) are the two translates of \((-3,-1,1,3)\) by \(\pm z\), with multiplicities \((1,3,3,1)\). Since \(p\ge11\), the only overlaps for \(\lambda\ne1\) are:
- \(z=\pm2\): at totals \(\pm1\), one extreme and one interior coincide, giving four nodes;
- \(z=\pm3\): at total zero, two extremes coincide, giving two nodes.

All affine singularities are ordinary nodes, and infinity remains a smooth diagonal cubic surface. The four nodes are not coplanar: three are permutations of a sign pattern with two signs alike and one different, in the same \(y\)-slice. The three are not collinear (two independent permutation-difference vectors); their plane is in that slice. The fourth node has the opposite \(y\)-coordinate. Their projective span has dimension three.

Over a field where one of the nodes is rational, project from it as in the Platonic note. Its curve of directions \(D\) is a reduced \((3,3)\) curve on a smooth quadric, with one ordinary node per other threefold node. A proper decomposition into two effective nonempty classes has intersection at least three, and equality only if one class is a ruling line: this follows by running \(0\le u,v\le3\) through \(u(3-v)+v(3-u)\). Consequently if \(D\) is reducible at all, the threefold has four nodes and \(D\) contains a line with all three singular directions on it. The plane spanned by this line and the projection vertex then contains all four nodes, impossible. So the normalization of \(D\) is still geometrically connected; at the four-node resonance it has genus one rather than splitting. The projective estimate \(q^3+q^2+O(q^{3/2})\) follows for every extension of size \(q\) in which there is a rational node. Smooth fibers have the same projective estimate by the smooth cubic-threefold Weil bound.

## Descent from the quadratic extension

A conjugate pair at \(\lambda=9,t=0\) need not supply a rational vertex. Nevertheless all geometric nodes are defined over \(\mathbf F_{p^2}\). Let \(r\) be their number and \(\widetilde X\) the smooth projective blowup at the reduced node scheme. Its exceptional components over the algebraic closure are smooth quadrics \(E_1,\ldots,E_r\). For every even \(n\), \(q=p^n\), projection and the blowup point count give
\[
 \#\widetilde X(\mathbf F_q)=q^3+(1+r)q^2+O(q^{3/2}).
\]
Purity for a smooth projective variety now gives \(H^5=0\) and \(\dim H^4=1+r\). Here is the inference: dividing the point count with its top term removed by \(q^{5/2}\), the normalized weight-five eigenvalue sum tends to zero along even \(n\). A finite tuple of unit complex numbers has a simultaneous recurrence to 1 along a subsequence of even powers, so a nonempty tuple cannot have that limit. With weight five absent, division by \(q^2\) and the same recurrence give the dimension of weight four.

In \(H^4(2)\) a basis is \(L^2,E_1^2,\ldots,E_r^2\), with \(L\) the pullback of the hyperplane class. Indeed \(L|_{E_i}=0\), the exceptional components are disjoint, and \(E_i^3=2\) since the normal bundle is \(\mathcal O_{E_i}(-1)\) in the quadric embedding. Intersecting with each \(E_i\) and then with \(L\) proves independence (\(L^3=3\)). Therefore the weight-four term over **any** \(\mathbf F_{p^n}\) is \(q^2(1+\#\{\text{rational nodes}\})\). On returning from the blowup to \(X\) each rational exceptional quadric removes \(q^2+O(q)\); no point lies over a nonrational node. The remaining error is \(O(q^{3/2})\) by purity. For a uniform constant, the even-extension estimate already bounds \(\dim H^3\) by its uniform error constant via the same normalized recurrence once the weight-four term is removed. In lower degrees \(H^1=0\), \(\dim H^2=1+r\) by duality, and \(r\le4\). This proves the point count even at primes without a rational projection vertex.

Subtracting the infinity surface gives the affine bound. All conductor-\(p^j\) contributions for \(j\ge2\) total \(O(p^{-2})\) by the same simple-critical-root stationary phase as in the [Platonic proof](pollock_unbalanced_four_uniform_cubic_threefold_20261210.md). That is why neither resonance changes the leading local record.

**Hostile comparison.** In a general four-nodal cubic a plane through the nodes can make the direction curve reducible. The sign-pattern calculation, not the mere node count four, is what excludes that mechanism here. A genus-one normalization at \(\lambda=4\) is compatible with an exact elliptic trace at the singular digit but not with a \(1/p\) enhancement.
