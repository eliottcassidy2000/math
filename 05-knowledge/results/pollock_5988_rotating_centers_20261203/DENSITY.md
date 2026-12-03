# How frequently can a complete three-phase rotation occur with a fixed singleton?

**PROVED.** Among positive integers through \(X\), only \(o(X)\) are four-tetrahedral core heights that admit a complete nonzero offset orbit under an order-three rotation of two reflected index pairs. Both centers, both offsets, their ratio and the rational rotation itself may vary with the height. Consequently, for any one fixed singleton, the starting heights attainable by this method have natural density zero. The same holds for any fixed finite set of permissible singletons. This conclusion concerns fully rotating cores; allowing the singleton index to range with \(X\) in the five-row problem is a different counting problem.

Write \(F(x)=(x^3-x)/6\). The four-row height is
\[
 2F(c)+2F(d)+cu^2+dv^2 .
\]
Allow index one as padding. As shown in [the parity proof](CENTERS.md), a complete orbit of integral rows forces both centers and both offsets to be integral. For a nonzero rational vector, the rotation itself is rational if it carries that vector to a rational one and preserves the rational positive diagonal form: the images of the vector and its perpendicular determine it uniquely after choosing orientation. Equivalently, its matrix has trace \(-1\), hence diagonal entries \(-1/2\), and off-diagonal entries determined from either nonzero coordinate of the vector and its image. The rational isometry criterion gives
\[
 d/c=3s^2/t^2,\qquad s,t\ge1,\quad(s,t)=1.
\]
Up to inverse the action is \((u,v)\mapsto((-u-3sv/t)/2,(tu/s-v)/2)\). The rotated orbit being integral implies \(s\mid u\) and \(t\mid3v\). These two divisibilities control the apparent number of independent rational ratios. [Isometry criterion](../marked_simplex_rotation_20261203/ROTATION.md)

All four positive indices, both centers and both offset magnitudes are at most \(M=O(X^{1/3})\). Fix the ratio \(s/t\) for the moment. There are \(O(M)\) center pairs of that ratio. At each pair the possible values of the quadratic contribution inject into the integers \(0\le n\le C_{s,t}M^2\) represented by \(n=(tu)^2+3(sv)^2\), by multiplying by \(t^2/c\). The set of integers of the form \(x^2+3y^2\) has density zero: for every odd prime \(p\equiv2\pmod3\), a divisible value is divisible by \(p^2\). Otherwise a root of \(z^2=-3\pmod p\) would produce a nontrivial cube root of unity via \((-1+z)/2\). Excluding residues of valuation one modulo each such \(p^2\) gives upper density at most \(\prod_p(1-1/p+1/p^2)\), taken over any finite collection. This tends to zero. For completeness, if \(\chi\) is the nontrivial character modulo 3, the Euler products give \(\log\zeta(\sigma)-\log L(\sigma,\chi)=2\sum_{p\equiv2(3)}p^{-\sigma}+O(1)\) for real \(\sigma\downarrow1\); the paired series for \(L\) stays bounded and bounded away from zero. Hence the reciprocal prime sum diverges. The contribution of each fixed ratio is therefore \(o_{s,t}(M^3)\), uniformly over its center translations in this count.

It remains essential to bound the infinitely many ratios. Put \(g=\gcd(t^2,3s^2)\in\{1,3\}\). All center pairs are \((c,d)=j(t^2/g,3s^2/g)\), so there are at most \(3M/\max(s,t)^2\), and any occurring \(s,t\) are at most \(\sqrt{3M}\). For each pair the offset divisibilities above bound the number of offset choices by \(O(M^2/(st))\), including zeros, with an absolute constant. Thus the number of heights divided by \(M^3\), for ratios with \(\max(s,t)>K\), is at most
\[
 O\left(\sum_{m>K}\frac{1+\log m}{m^3}\right).
\]
First take \(M\) large for the finitely many remaining ratios, then take \(K\) large. This proves the theorem.

There is a different conclusion for *unrestricted* four-row cores. Hua's four-value density theorem applies to the positive tetrahedral subfamily verified in the [five-row proof](../pollock_middle_axes_20261203/FIVE.md). For any fixed singleton and any fixed length \(L\), almost every starting height admits five positive rows throughout \(n,n+1,\dots,n+L\) retaining that singleton. The exceptional starts lie in a union of \(L+1\) translates of a density-zero set. Combining the two results, almost all these fixed-mark starts require a construction outside the complete two-pair three-phase rotation. Sparse families of unit edits and Zariski-dense families on an algebraic surface can coexist with this obstruction.

## A quantitative bound uniform over all center ratios

**PROVED using Bernays' theorem.** At most \(O(X/\sqrt{\log X})\) distinct rotating core heights occur through \(X\), with an absolute implied constant. In particular an inventory of \(o(\sqrt{\log X})\) external singleton indices, chosen even after seeing \(X\), still covers a vanishing proportion of targets through \(X\) by this rotation.

Use the same reduced fraction \(s/t\). Write \(u=s a,\ v=(t/g)b\), where \(g=\gcd(t,3)\). After scaling by a fixed rational factor for the given centers, the variable part of the height is \(a^2+3b^2\) when \(g=1\), and \(3a^2+b^2\) when \(g=3\). Thus only one fixed primitive positive definite binary quadratic form, of discriminant \(-12\), needs to be counted, even as the rational center ratio varies. Its values lie below \(Y=30 M^2/\min(s,t)^2\), which is at least \(10M\). Bernays' theorem gives \(O(Y/\sqrt{\log Y})\) distinct values, including zero after increasing the constant. Multiply by the bound \(3M/\max(s,t)^2\) on center pairs. The total over \(s,t\) is bounded by
\[
 O\!\left(\frac{M^3}{\sqrt{\log M}}\sum_{s,t\ge1}\frac1{s^2t^2}\right)
 =O\!\left(\frac{X}{\sqrt{\log X}}\right).
\]
One may take \(M=\lceil 2+(6X)^{1/3}\rceil\). For any singleton, adding its height translates the same set, so the bound per singleton is uniform. [Bernays' representation theorem as stated by Brink, Moree and Osburn, equation (2)](https://researchrepository.ucd.ie/bitstreams/154aa230-645b-4a76-b2eb-65d9ffc58ace/download#page=2)
