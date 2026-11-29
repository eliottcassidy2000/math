# The unique prime sum-and-product switch and three hyperelliptic ranks

**PROVED.** The first four primes admit a unique characterization without any perfect-power condition. They are the only four distinct primes that can be partitioned into two pairs so that the pair with larger sum by one has smaller product by one. Keeping the four individual summands then gives a genus-one double cover of rational rank one. Three explicit genus-two covers have Jacobian ranks one, two and three over \(\mathbf Q\). One of their branch fields recovers the quadratic extension from 32 to 1024.

## A prime quartet with two opposite unit gaps

Suppose two pairs of distinct positive integers have sums differing by \(+1\) and products by \(-1\), measured in the same direction. Write the higher-sum pair as \(\{a,b\}\) with \(a<b\). It must contain both extremes: if its smaller entry were at least the smaller entry \(c\) of the other pair, then at the higher sum \(S\) its product would be at least \(c(S-c)>c(S-1-c)\), by monotonicity up to \(S/2\). Thus the other entries are \(a+r,a+s\), where \(0<r<s\), and \(b=a+r+s+1\). The product condition is exactly
\[
 (a+r)(a+s)-a(a+r+s+1)=rs-a=1 .
\]
This parametrizes every such pair of pairs by \(a=rs-1>0\). If all four entries are prime their sums have opposite parity, so the smallest entry must be 2. Then \(rs=3\) forces \(r=1,s=3\). Conversely,
\[
 (2+7)-(3+5)=9-8=1,\qquad (2\cdot7)-(3\cdot5)=14-15=-1 .
\]
The extra fact that the two sums are themselves perfect powers gives precisely the values in Mihăilescu's theorem. On its fixed-exponent elliptic curve \(y^2=x^3+1\), \((2,3)\) generates the six rational points and the rank is zero. [Mihăilescu, 2004](https://doi.org/10.1515/crll.2004.048) · [LMFDB 36.a4](https://www.lmfdb.org/EllipticCurve/Q/36/a/4)

The [inherited monomial torus calculation](../catalan_carmichael_torus11_runner_20261129/README.md) puts the sums in the two rows of the exponent matrix. Its determinant depends on the column placement. With the same two row sums, the placements \((2,7),(3,5)\) and \((2,7),(5,3)\) give absolute determinants 11 and 29. Permuting all four primes allows just the three absolute diagonal-product differences \(15-14=1,21-10=11,35-6=29\). In every case the entries have gcd one, so Smith reduction gives a cyclic kernel \(\mu_D\) for \(D=1,11,29\). The nontrivial kernels in characteristic two first split completely in degrees 10 and 28 respectively, and their inverse pairs in degrees 5 and 14. Indeed \(2^5=-1\bmod11\) and \(2^{14}=-1\bmod29\); for the latter, \(2^7=12\bmod29\) and \(2^4\ne1\bmod29\), ruling out all proper candidate orders after the minus sign. Exchanging the two winding numbers preserves the individual unmarked torus knot, while the absolute determinant is the minimal intersection number of the two slopes on the marked ambient torus. The genera of \(T(2,7)\) and \(T(3,5)\) are three and four, since \(2g=(u-1)(v-1)=uv-(u+v)+1\). The two opposing unit gaps account for this unit genus difference.

## The additive quartet gives an elliptic point of infinite order

Taking a common translate retains both elementary symmetric data:
\[
 P(t)=(t+2)(t+7),\qquad Q(t)=(t+3)(t+5),\qquad P(t)-Q(t)=t-1 .
\]
They meet only at \(t=1\), with \(P(1)=Q(1)=3\cdot8=4\cdot6=24\). Asking when their ratio is a rational square gives the double cover \(w^2=P(t)Q(t)\) away from the roots. It has four distinct rational branch points and genus one. The substitution
\[
 x=3+\frac{15}{t+2},\quad y=\frac{15w}{(t+2)^2}
 \quad\Longrightarrow\quad E:\ y^2=x(x+2)(x+12)
\]
is birational, with \(t=-2\) as group origin. The equal-product point \((t,w)=(1,24)\) gives \(P=(8,40)\). The tangent slope at \(P\) is \(11/2\), and \(2P=(1/4,21/8)\). We show below that
\[
 E(\mathbf Q)\cong \mathbf Z\oplus C_2\oplus C_2.
\]
In particular \(P\) has infinite order: the only nonidentity torsion points have ordinate zero. There are infinitely many positive rational translations giving a square ratio. Indeed in the compact real elliptic group an infinite sequence of distinct multiples of \(P\) approaches \(P\), where \(t\) is continuous and positive. Only the translate \(t=1\) makes the two products equal.

## Three genus-two curves with a common rank-one quotient

Take rational \(d\ne0\), \(k\notin\{0,-2,-12\}\). The smooth projective model of
\[
 C_{k,d}:\quad w^2=(ds^2+k)(ds^2+k+2)(ds^2+k+12)
\]
has genus two, because its six finite roots are distinct. The quotient by \(s\mapsto-s\) is \(E\) via \(x=ds^2+k,\ y=w\). The quotient by \((s,w)\mapsto(-s,-w)\) is an elliptic curve \(B_{k,d}\) with
\[
 B_{k,d}:\quad Y^2=X\bigl(X+12d(k+2)\bigr)(X+10dk).
\]
Indeed with \(D=k(k+2)(k+12)\), use \(X=D/s^2+dk(k+2),\ Y=Dw/s^3\). The pullbacks of the invariant differentials are multiples of \(s\,ds/w\) and \(ds/w\). They form a basis of the two regular differentials, so the map from the Jacobian to \(E\times B_{k,d}\) is an isogeny over \(\mathbf Q\). The Mordell–Weil ranks add. In particular the rational rank can lie strictly below, equal to, or strictly above the genus while the first elliptic quotient stays unchanged.

| \(k,d\) | Second quotient up to rational isomorphism | Its rank | Jacobian rank |
|---|---|---:|---:|
| \(3,30\) | \(Y^2=X^3-X\) | 0 | **1** |
| \(3,1\) | \(Y^2=X^3-30^2X\) | 1 | **2** |
| \(-1,1\) | \(Y^2=X(X+12)(X-10)\) | 2 | **3** |

For \(k=3\), translating \(X\) by \(30d\) puts the quotient in the form \(Y^2=X^3-(30d)^2X\). At \(d=30\), the rational rescaling by \(30^2,30^3\) gives \(Y^2=X^3-X\). At \(d=1\), the rational right triangle \(5,12,13\) of area 30 supplies the point \((45,225)\). These are concrete quadratic twists of one congruent-number curve.

**Rational points of the first genus-two model.** Its second quotient \(Y^2=X^3-X\) has just the identity and its three rational points of order two, as also follows from the descent below. A finite rational \(s\ne0\) on \(C_{3,30}\) would have \(w\ne0\) because all three factors are positive, giving a point on that quotient of nonzero ordinate. The leading coefficient \(30^3\) is nonsquare, so the two geometric points at infinity are conjugate. It follows that the entire rational-point set of the smooth curve consists of \((s,w)=(0,\pm15)\).

## A branch point supplies the lost quadratic field

The rank-three example is
\[
 C_{-1,1}:\quad w^2=(s^4-1)(s^2+11).
\]
Its six branch coordinates are \(\pm1,\pm i,\pm\sqrt{-11}\). The quadratic Gauss sum of conductor 11 squares to \(-11\), giving the quadratic subfield of \(\mathbf Q(\zeta_{11})\). Consequently adjoining either of the last two branch points to \(K^+=\mathbf Q(\zeta_{11}+\zeta_{11}^{-1})\) recovers the full cyclotomic field. The quintic fixed field and this imaginary quadratic subfield have coprime degrees. [Quadratic Gauss sums, Conrad](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf)

At 2 one must use the integral coordinate \(u=(1+\sqrt{-11})/2\), which satisfies \(u^2-u+3=0\). Its residue polynomial \(u^2+u+1\) is irreducible over \(\mathbf F_{32}\) because \(3\nmid31\), and splits over \(\mathbf F_{1024}=\mathbf F_{32}\mathbf F_4\). This is an assertion about the number fields of branch points. The displayed model of the genus-two curve is in characteristic zero.

More explicitly, for any of the five nontrivial inverse-pair traces \(m=z+z^{-1}\in\mathbf F_{32}\) of an eleventh root, \(z/m\) satisfies \(h^2+h=1/m^2\). The latter polynomial is irreducible over \(\mathbf F_{32}\), as neither individual root lies in that field. Hence \(\mathrm{Tr}(1/m^2)=1\). Put \(b=1+1/m^2,\ a=b+b^4+b^{16}\) so \(a^2+a=b\) by the trace-zero identity. A single choice of the quadratic branch coordinate orients all five pairs:
\[
 z_m=m(u+a),\qquad z_m^{-1}=m(u+1+a).
\]
The change \(u\mapsto u+1\) reverses all five choices simultaneously. Frobenius squaring sends \(z_m\) to the inverse of \(z_{m^2}\), since \(a(m)^2=a(m^2)\) and \(u^2=u+1\). Thus after five steps the pair labels return and the points are inverted, and after ten the oriented lift returns. This uniform choice singles out two complementary rules among the 32 arbitrary sign lists realized by [the square-sum circuits](../quintic_pollock_29_20261129/REROUTES.md).

Applying the Frobenius identity twice gives \(z_{m^4}=z_m^4\). Thus the five selected representatives form one orbit of exponent multiplication by 4, which generates the quadratic residues modulo 11. The two branch choices select exactly the residue and nonresidue Paley rules. In characteristic zero their classical sums of roots are the two Gaussian periods \((-1\pm\sqrt{-11})/2\), again the branch coordinates shifted by one. Both orientation rules give the same [eleven-site tournament of height 95,095](../elliptic_point_tournaments_4_10_11_20261129/README.md). The other thirty labeled rules require individual choices beyond the single quadratic branch.

**Three distinct fields of definition.** More generally suppose 2 generates \((\mathbf Z/p)^\times\) for an odd prime \(p\), and write \(p-1=2^s m\) with \(m\) odd. A root orientation is a subset of \(\mu_p\setminus\{1\}\) choosing one root from each inverse pair. Over \(\mathbf F_{2^k}\) such a subset is a rational *set* exactly when it is stable under exponent multiplication by \(2^k\). Stable orientations exist if and only if \(2^s\mid k\). Indeed the acting subgroup must have odd order, since its unique potential involution is negation of exponents. In that case the \(\gcd(k,p-1)\) orbits come in disjoint opposite pairs and exactly \(2^{\gcd(k,p-1)/2}\) orientations descend.

| Kernel degree | First extension degree over \(\mathbf F_2\) carrying a stable orientation | Number there | First degree defining every inverse pair separately | First degree defining every point |
|---|---:|---:|---:|---:|
| 11 | 2 | 2 | 5 | 10 |
| 29 | 4 | 4 | 14 | 28 |

The fields defining an orientation and defining every inverse pair need not contain each other. For 11, adjoining \(\mathbf F_4\) to \(\mathbf F_{32}\) supplies the oriented labels. For 29, the field of each of the fourteen pairs already contains \(\mathbf F_4\). It takes the quartic constant field \(\mathbf F_{16}\) to supply the missing orientation via that compositum. The 32 size-eleven labeled rules form a combinatorial set of possibilities; two of them descend as sets of kernel roots over the much smaller field of four elements.

## Rank certificates

Write \(E_{a,b}:y^2=x(x^2+ax+b)\). The standard descent by the rational point \((0,0)\) gives
\[
 2^{r+2}=|\alpha(E_{a,b}(\mathbf Q))|\,
 |\alpha(E_{-2a,a^2-4b}(\mathbf Q))|.
\]
The homomorphism \(\alpha\) records the square class of \(x\), assigning class \(b\) to \((0,0)\) and 1 to the identity. A squarefree class \(d\) in its image divides \(b\) and admits coprime integers \(u,v\) with \(d u^4+a u^2v^2+(b/d)v^4\) a square. We use this necessary condition only for the upper bounds, and give actual points for the lower bounds. [Dixit, Murty and Pathak, §2](https://www.imsc.res.in/~anupdixit/rankproblem.pdf)

* For \(E=E_{14,24}\), all eight permitted classes on the first curve are generated by the classes \(6,-2,2\) at \((0,0),(-2,0),(8,40)\). On the dual \(E_{-28,100}\) the ordinate equation forces \(x\ge0\); the only nontrivial candidates \(2,5,10\) are excluded modulo \(16,32,16\) respectively. This gives rank one. The good reductions at 7 and 11 have 8 and 12 points, bounding the rational torsion by four, attained by the split cubic.
* On \(E_{2,-120}:y^2=x(x+12)(x-10)\) the classes \(-3,10,-1,-2\) at \((-12,0),(10,0),(-1,11),(-8,24)\) generate all sixteen possible classes. The dual \(E_{-4,484}\) has \(x\ge0\), and the three candidates \(2,11,22\) fail modulo \(64,16,16\). Thus the rank is two.
* On \(E_{0,-900}\), the torsion points at \(x=\pm30\) and the point \((45,225)\) generate eight square classes. The maximum possible group has sixteen elements, supported on \(-1,2,3,5\). Class 10 fails modulo 25, hence the image has order eight. The dual \(E_{0,3600}\) admits only positive classes, and \(2,3,5,6,10,15,30\) fail respectively modulo \(16,9,27,16,16,9,16\). Thus the rank is one.
* For \(E_{0,-1}\) the two possible classes \(\pm1\) occur. On \(E_{0,4}\) the two possible classes \(1,2\) occur, the latter at \((2,4)\); every point has \(x\ge0\). Thus the rank is zero. Its good reductions at 3 and 5 have orders 4 and 8, giving exactly four rational torsion points.

Each listed modular failure tests all primitive residue pairs, allowing a zero coordinate, and excludes every square. Run [additive_descent.py](additive_descent.py) to reproduce the certificates, point counts, and marked tangent calculation.
