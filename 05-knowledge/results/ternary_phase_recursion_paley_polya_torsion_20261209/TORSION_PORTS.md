# A literal seven-port torsion model over the Ogg prime 7

## 1. The 27-site flag does not split

On \(V=\mathbb F_{27}\) viewed over \(\mathbb F_3\), let \(\sigma\) be Frobenius. In the normal basis of [the main note](README.md) its action cycles three coordinates. Thus
\[
 (\sigma-I)V=H=\ker\operatorname{Tr},\qquad
 (\sigma-I)^2V=\Delta=\mathbb F_3,\qquad(\sigma-I)^3V=0 .
\]
Here \(\Delta\subset H\), precisely because \(3=0\) in the field. There is no Frobenius-equivariant choice of a height section \(V/H\to V\): a fixed lift would lie in the fixed line \(\Delta\), whose trace is zero. This is the algebraic counterpart of keeping the sign/height mark instead of trying to reconstruct it by averaging the three directions. The plane \(H\) is a single length-two Jordan block. Frobenius fixes three points on it; it cycles its other six in two triples. Negation exchanges those two cosets of \(\Delta\).

## 2. An elliptic curve shares the nine-site plane exactly

Use \(E:y^2=x^3+1\) over \(\mathbb F_7\). A direct point count gives 12, so the Frobenius characteristic polynomial on geometric 3-torsion reduces to \((X-1)^2\) modulo 3. The map is not identity because nine rational 3-torsion points would force \(9\mid12\). It is therefore the same length-two Jordan block as \(\sigma|_H\), and all nine geometric 3-torsion points are defined over \(\mathbb F_{343}\). Remove the two nonzero points of the rational fixed subgroup. The remaining set has one fixed point (the origin) and two cyclic triples, and negation swaps them. There is an equivariant marked bijection to the seven Paley completion ports, and hence to the marked local Moore chart. Choose one point in the first triple, match its Frobenius orbit, and then use negation for the other triple.

This does not make all frame rebases group endomorphisms of \(E[3]\). In particular the two independent opposite rotations of the Paley port atlas generate a group of order 9, which cannot embed into \(\mathrm{GL}_2(\mathbb F_3)\) of order 48. On torsion one can implement the second rebase as a piecewise permutation using the two cosets; its failure to be a linear operation is exactly what the marking records.

## 3. The full 343 group and the higher 3-adic rungs

The curve is ordinary (trace \(-4\) is not divisible by 7). It has the order-three automorphism \((x,y)\mapsto(2x,y)\) defined over the base field. The ordinary endomorphism algebra therefore contains \(\mathbb Q(\sqrt{-3})\) and is exactly that field; the automorphism also generates its maximal order. In this ring Frobenius is one of \(-2\pm\sqrt{-3}\), since the trace is −4 and the norm is 7. Thus
\[
 \pi^3-1=9(1\pm\sqrt{-3})=18u,\qquad u\text{ a unit}.
\]
Consequently \(E(\mathbb F_{343})=E[18]\cong(\mathbb Z/18)^2\), not merely an unidentified group of size 324. At higher ternary field-extension degrees, write \(\pi^{3^r}-1=3^{r+1}u_r\) for r≥1. Cubing gives \(u_{r+1}=u_r+3^{r+1}u_r^2+3^{2r+1}u_r^3\); every \(u_r\) remains a unit at 3. Hence the 3-primary group over \(\mathbb F_{7^{3^r}}\) is exactly \((\mathbb Z/3^{r+1})^2\). The base field has just a single rational 3-axis. This is an actual change from one torsion axis to a joint two-axis tower, distinct from the affine q=27 tournament itself.

## 4. What the Ogg label does and does not predict

The marked prime 7 is in the [Ogg supersingular/Monster list](https://celebratio.org/Ogg_AP/article/1173/). The local mechanism does not use that membership. For the same \(j=0\) curve at any prime \(p\equiv1\bmod3\), other than 3, the 3-division polynomial has the x-roots \(0\) and \(x^3=-4\). The latter roots have \(y^2=-3\), and \(-3\) is a square because a primitive cube root lies in the field. Thus Frobenius is identity on \(E[3]\) iff \(-4\) is a cube mod p, and otherwise it is the same nontrivial unipotent. Indeed \((0,1)\) is always a rational point of order 3, so the trace and determinant mod 3 force the two eigenvalues to be 1 even in the nonidentity case.

At the Ogg primes 7, 13, 19 the curve has 12 points and this seven-port deck occurs. At the Ogg prime 31 all nine 3-torsion points are fixed. The same nontrivial deck also occurs at 37, outside the Ogg list. This cleanly distinguishes the user's earlier Ogg/15-torsion **coding** correspondence from an actual elliptic Frobenius condition.
