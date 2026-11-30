# Splitting all six marked Weierstrass points on the cubic

Let \(d^2=2\), \(C_d=D'(d-1)/8=2952d-4176\), and write
\[
             36/C_d^2=l_0+l_1d,\qquad
             l_0=1121/96,\quad l_1=1189/144.
\]
The cubic of [CUBICS.md](CUBICS.md) has a fourth rational elliptic factor on its compact-type boundary. Its two additional Weierstrass points in each chosen cubic fiber can be interchanged by Galois. Here they split on the smooth curve over the quadratic field of the original branch point.

**PROVED.** Put \(v=z^4\) and define
\[
  N=u^3+6u-v(l_0u-2l_1),\qquad Q=3u^2+2+v(l_1u-l_0),\qquad
  H_z=-1+N/Q.
\]
The identity underlying the construction is
\[
 N-dQ=(u-d)\left(u-d-6z^2/C_d\right)\left(u-d+6z^2/C_d\right).
\]
Taking its conjugate gives the other three points at once. Equivalently with \(F_d=N-dQ\), one has \(H_z=-1+d(F_{-d}+F_d)/(F_{-d}-F_d)\). For every rational \(z\ne0\) at which the map has degree three, each triple consists of three distinct, unramified preimages defined over \(\mathbb Q(d)\). Consequently the hyperelliptic double cover \(y^2=D(H_z(u))\) has all six marked Weierstrass points over that field. The sign of the chosen short displacement \(6z^2/C_d\) is retained under conjugation by using the same formula at \(-d\). This addresses the global obstruction which swapped the two noncentral marks in the original deformation.

For every integer \(z\ge265\) the map is non-Galois even over algebraic constants. Up to nonzero constants, its resultant is
\[
 (841v-288)(1681v-576)(v^2-15496704v+5308416).
\]
The discriminant of \(N'Q-NQ'\) has those three factors times \(v^2(1413721v^2+968544v-497664)\) up to a nonzero constant. All are nonzero at the stated heights. Thus the degree-three map has four simple critical points, inducing transpositions. Their critical values are distinct since a cubic fiber cannot contain two points of multiplicity two.

**What survives at 5 and 53.** For \(p\mid z\) and \(p=5,53\), the reduction of the cubic has degree three and two triple fibers at \(\pm d-1\). In the chart \(u=d+z^2s\), write \(y=z^3Y\). The reduction on the corresponding elliptic tail is
\[
 Y^2=C_d s\left(s^2-36/C_d^2\right),\qquad
 (X,Y_E)=(C_ds,C_dY)\in E_6.
\]
Indeed \(H_z-(d-1)=(N-dQ)/Q\), with limiting denominator 8 at \(u=d\). The three split generic marks specialize to \(X=0,6,-6\), respectively with signs taken according to the displayed formula. The same statements hold in characteristic zero at the stable fiber \(z=0\); outside the small collision disks all other old branch preimages are still simple. The normalized main component and the two conjugate tails are exactly those computed in [CUBICS.md](CUBICS.md). Their product Jacobian has precisely four rational copies of \(E_6\). The fourth boundary map has degree two and is orthogonal to the first three. Its marked sections on each tail can now be distinguished over the quadratic branch field in the smooth family. Its small-degree obstruction on smooth genus-17 members still applies.

**FINITE-EXACT.** I tested 192 smooth rational members after enforcing the split labels. Each carries the old three maps and has rank exactly three.

| Rational specialization | First smooth primes excluding a fourth copy |
|---|---|
| \(z=265n,\ 1\le n\le128\) | 11 excludes 93, 13 excludes 22, 19 excludes 11, 23 excludes 2 |
| \(z=265\cdot7\cdot11\cdot13\cdot17\cdot19\,n,\ 1\le n\le64\) | 23 excludes 35, 29 excludes 24, 31 excludes 3, 37 excludes 2 |

Here a smooth reduction includes verification of genus 17. The screen divides out the full characteristic polynomial of the old genus-five Jacobian and computes the multiplicity of \(X^2-a_p(E_6)X+p\) in the resulting degree-24 quotient. For example \(z=265\) fails at 11, while its three marked sections on each tail and the extra local elliptic factors at 5 and 53 are retained. The second family has the same local elliptic-tail construction at all seven imposed primes. The [local lifting theorem and unit tests](NODES.md) additionally exclude every nonzero integer parameter and every rational parameter integral at 53.

**PROVED for the rational generic fiber.** Its group of rational homomorphisms to $E_6$ has rank three over $\mathbb Q(z)$. At the smooth characteristic-zero specialization $z=265$, homomorphisms between the Jacobian and the constant elliptic curve extend over the local discrete valuation ring by the Néron mapping property. Their specialization is injective by rigidity (equivalently, by smooth proper base change on their Tate modules). The fiber at 265 bounds the generic rank above by three, and the three inherited maps give the lower bound. A fourth map in this deformation would require an exceptional rational specialization or a change of base field.

Reproduce with `gp -s 192M -fq split.gp` in this directory. The replay checks the polynomial identities, ramification, exclusions and full histograms.
