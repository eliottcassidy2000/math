# Rational Farey-clock elliptic aliases are Eisenstein reflections

The [Heron–elliptic dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/7e3b37cebb7374cb7b442d2725ef8efa38466e51) reconstructs a split from the normalized squared radii of the three centered exits \(a,b,a+b\), \(0<a<b\), but its \(j\)-invariant forgets one sign. On the rational locus the other split is always rational, with the explicit involution up to scale
\[
(a,b)\ \longmapsto\ (b-a,\;2a+b).
\]
It is the only different positive split up to overall scaling and exchanging the two parents. In the unnormalized rational reconstruction, the two elliptic curves are quadratic twists by \(-3\) (up to the square used to reduce the new pair). **No** nondegenerate rational split has integral \(j\). In particular the \(j=2304\) real example is not a rational parent-width example, but there are infinitely many rational aliases.

## The reflection on the radii

Let \(P=a^2+b^2+(a+b)^2\). The three identities are
\[
2P/3-a^2=(a+2b)^2/3,\qquad
2P/3-b^2=(2a+b)^2/3,\qquad
2P/3-(a+b)^2=(b-a)^2/3.
\]
The last two smaller radii of the new triple sum to \(a+2b\). Its sum of squared radii is \(3P\). Thus relative to normalization by the sum, the multiset of squared radii is reflected by \(x\mapsto2/3-x\). This is exactly the sign change on the depressed cubic's constant term. The dictionary's expression \(j=4/[D(1/2-27D)]\) shows there are no further splits in an equal-\(j\) fiber, since it is quadratic in the normalized product \(D\), and the roots of the reconstruction cubic determine the radii. The linear map squares to \(3I\); its unique positive fixed ray has \(a/b=(\sqrt3-1)/2\), so it has no rational fixed split. The quadratic form \(a^2+ab+b^2\), the Eisenstein norm on this chart, is multiplied by 3.

For positive coprime integer widths \(a,b\), the new pair has gcd \(g=\gcd(b-a,3)\), since \(2a+b- (b-a)=3a\). After reducing by \(g\), the centered **unnormalized** squared radii of the new curve are the old ones multiplied by \(d=-3/g^2\), in reversed order. Thus if the old depressed model is \(Y^2=X^3+A X+B\), the other is \(Y^2=X^3+d^2 A X+d^3 B\). At a prime \(\ell\nmid 6\) of good reduction for both, the substitution \(X=dZ\) in the quadratic-character point count gives \(a_\ell^{\rm new}=(\frac{-3}{\ell})a_\ell^{\rm old}\). This is a precise local trace comparison of the reconstructed curves, not a claim that point counts equal clock statistics.

## Integral j is impossible on the rational split locus

The three rational roots give a rational Legendre parameter \(0<\lambda=u/v<1\) in lowest terms; translate the smallest root to zero and divide differences by the full span. Directly computing the invariants of the resulting cubic gives
\[
j=256\frac{(u^2-uv+v^2)^3}{u^2v^2(v-u)^2}.
\]
The numerator factor \(u^2-uv+v^2\) is coprime to each of \(u,v,v-u\). Hence an integral \(j\) requires each of those three positive, pairwise coprime integers to be a power of two. Their sum relation forces \((u,v-u,v)=(1,1,2)\), so \(j=1728\). This would be the fixed ray of the reflection, already shown irrational. It also follows that the nontrivial quadratic twist in each rational alias is not a rational isomorphism (the extra automorphism values \(0,1728\) do not arise).

## Actual Farey parents behind the integer widths

The [fair reset law](https://github.com/eliottcassidy2000/math/commit/c9ffee0a54a1502190da3f0a8b0f0cab9e789690) uses parent widths equal to numerator plus denominator. Conversely every coprime positive pair \(a<b\) is realizable: choose adjacent fractions \(p/a,r/b\) in \([0,1]\) with \(ar-bp=1\), by modular inversion (if \(a=1\), take \(p=0,r=1\)). They cannot strictly straddle \(1/2\) because their distance is \(1/(ab)\), whereas strict straddling gives at least \(1/(2a)+1/(2b)>1/(ab)\). Reflect both across \(1/2\) if necessary. Now \(p/(a-p)\) and \(r/(b-r)\) are adjacent Farey fractions in \([0,1]\), with exactly the desired widths, and are the parents of their mediant. For instance widths \((2,5)\) come from parents \(1/1,2/3\) of driver ratio \(3/4\); their alias is \((3,9)\) reduced to \((1,3)\), from parents \(0/1,1/2\) of driver ratio \(1/3\). Both give \(j=19307236/11025\), while their standardized skewness differs.

Method draws: the [Heron clock](https://github.com/eliottcassidy2000/math/commit/c22c5c604fbbe0babf1611adcebb77a23c2cd51d) supplies an actual reconstruction cubic, the [Eisenstein trace aliases](https://github.com/eliottcassidy2000/math/commit/bf2021d9341dbb0b8e35e7c38d12a097f15ae1ab) motivate tracking twist data beyond the unmarked trace, and the [Gaussian-square Farey geometry](https://github.com/eliottcassidy2000/math/blob/481c78238c693803b359f8afa797e34d98fcdfff/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) suggests testing parent-width realizability by a unit determinant. This is a comparison of random-model limits and reconstructed cubics; no assertion is made about prime-gap randomness or an absolute shtuka.
