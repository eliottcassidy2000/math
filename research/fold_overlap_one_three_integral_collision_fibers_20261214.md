# Integral collision for the Pascal weights 1 and 3

The [two-weight rational collision theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/6a5fc8a2f1020d1c4b30b3576a99ea37b29cedc2/cards/marked-ray-escape/fold-overlap-two-weight-collision.md) explains why an unequal-weight exchange becomes an embedded cubic mode on collision. The third signed Pascal row has weights \(1,3\), and its integral comparison has *two different bad fibers*. The prime 2 makes the collision mode longer; the prime 3 instead thickens the ordered diagonal even away from collision.

Use the [integral virtual-multiset overlap](https://github.com/eliottcassidy2000/math/commit/16f44f7a8105bae15ecd1733988075a3006ffb59) for \(\{x,y,y,y\}\) and \(\{z,w,w,w\}\), with this actual multiplicity and no extra scalar prefactor. Eliminate the first coefficient by \(x+3y=z+3w\), set \(d=y-w\), \(t=z-w\), and \(s=t-2d\). Then the exact integral overlap ring is
\[
 \mathbf Z[w,s,d]/(3sd,\ 2d^3,\ d^4).
\]
As a module over the reduced ordered diagonal \(A=\mathbf Z[w,s]\), this is
\[
 A\ \oplus\ (A/(3s))d\ \oplus\ (A/(3s))d^2
       \ \oplus\ (\mathbf F_2[w])d^3.
\]
Here the last summand is annihilated by both 2 and \(s\); multiplication comes from the displayed polynomial quotient. In particular, \(d^3\) is a genuine vertical comparison direction, not obtained by exchanging the two locations.

## Direct integral derivation

Shift the polynomial variable by \(w\). Since \(y=w+d\) and \(x=w+t-3d\), equality of the two monic polynomials is equality of
\[
 (X-t+3d)(X-d)^3 \quad\text{and}\quad (X-t)X^3.
\]
The nontrivial coefficient differences are
\[
 f_2=3d(t-2d),\qquad
 f_1=d^2(8d-3t),\qquad
 f_0=d^3(t-3d).
\]
One has \(d f_2+f_1=2d^3\) and \(d^2 f_2-3 f_0=3d^4\). Multiplying the first relation by \(d\) and subtracting then gives \(d^4\) integrally. Also \(s d^3\) follows from \(d^2 f_2=3sd^3\) and \(s(2d^3)\); conversely \(f_1=2d^3-df_2\) and \(f_0=sd^3-d^4\). Hence the displayed ideal is exact. Its \(d\)-degree splitting immediately gives the module and multiplication.

The fibers are:
- At primes other than \(2,3\) (and over \(\mathbf Q\)), the ideal is \((sd,d^3)\); nilpotence is supported at the collision \(s=d=0\).
- At \(2\), the ideal is \((sd,d^4)\); the transverse situation is still reduced away from collision, but the collision has one additional direction.
- At \(3\), the ideal is \((d^3)\); the ordered diagonal is cubically thick **everywhere**, not only at coincidence of the locations. Indeed in characteristic three the two triple factors are \(X^3-y^3\) and \(X^3-w^3\), so the scheme sees \(x=z\) and \(y^3=w^3\), not an ordinary equality of \(y\) and \(w\).

Thus a characteristic-zero exact comparison and even its radical do not recover either bad-fiber multiplicity. For this example the reduced support stays the same ordered diagonal in every fiber.

## General off-collision thickness

For any two distinct positive multiplicities \(a,b\), let \(a=p^\alpha a'\) and \(b=p^\beta b'\) with \(a',b'\) prime to \(p\). In characteristic \(p\), in the completed neighborhood of a matched point with distinct locations \(x=z\), \(y=w\), \(x\ne y\), the overlap ideal is
\[
 \big((x-z)^{p^\alpha},(y-w)^{p^\beta}\big).
\]
To justify separation of the two factors without assuming they are simple roots, work in the completed local ring of the overlap. At the point the two location factors are coprime, even with their repetitions. Hensel uniqueness for the two **monic coprime blocks** forces \((T-x)^a=(T-z)^a\) and \((T-y)^b=(T-w)^b\) separately. Conversely the two equalities plainly imply the original coefficients agree. In characteristic \(p\), \((T-x)^a=(T^{p^\alpha}-x^{p^\alpha})^{a'}\). Its first nonconstant coefficient in \(T^{p^\alpha}\) forces equality of \(x^{p^\alpha}\) and \(z^{p^\alpha}\), since \(a'\) is invertible; that equality also suffices for all coefficients. The same argument handles the other block. This determines off-collision Frobenius thickness for all two-weight examples; it does not classify collisions with three distinct multiplicities or simultaneously glue dependent chambers.

## Archive transfers

- [Metrized Tate integral comparison](../05-knowledge/results/elliptic_integral_comparison_tate_isogeny_20261209.md): a matched reduced or rational observable can hide a prime-specific multiplicity.
- [Habiro component-nerve localization](../05-knowledge/results/gauss_habiro_cech_global_torsion_and_localization_20261210.md): distinguish the ideal of the entire special fiber from torsion supported only on a smaller seam.
- [Ternary ports and golden defects](../05-knowledge/results/ternary_ports_golden_defect_20261018j.md): a change of coordinates can expose a mixed comparison element that scalar outputs merge.
