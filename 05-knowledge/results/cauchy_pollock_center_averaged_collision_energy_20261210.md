# Almost-linear distinct integer coverage at Pollock’s critical balance scale

**Initial theorem (sharpened below).** Every sufficiently large dyadic interval \([X,2X]\) contains \(\gg X^{5/6}\) distinct integers that are exact sums of five distinct positive tetrahedral values, with all indices \(5\bmod6\) and the five values differing from the equal split by \(O(X^{5/6})\). The exponent has no epsilon loss. This improves the [explicit injective-box lower bound \(X^{3/4}\)](https://github.com/eliottcassidy2000/math/commit/fc1f3892549de35a413b4ac63c68f348d1fad7d9) by counting energy in the full square-root-radius family, not by making a thinner box injective. It remains a lower bound, not a density-one or pointwise result at this critical width.

Put \(P=X^{1/3}\), \(R=P^{1/2}\), \(F(t)=36t^3-t\). Choose a compact center interval in which \(5F(M)\in[1.1X,1.8X]\), with \(\asymp P\) integer centers \(M\). Use the same offset box \(\mathcal Y\) for every center: integer five-tuples \(y\) with \(\sum_i y_i=0\), all \(|y_i|\le\eta R\), and all entries distinct, where \(\eta>0\) is a sufficiently small constant. There are \(\asymp R^4\) such tuples, by choosing the first four in an interior box and discarding the \(O(R^3)\) repeat hyperplanes.

Write \(Q(y)=\sum_i y_i^2\), \(C(y)=\sum_i y_i^3\). Our actual integer is
\[
 N_M(y)=5F(M)+108M Q(y)+36C(y).
\]
For small enough \(\eta\), the bands of possible totals from different centers are disjoint. Indeed convexity keeps them above \(5F(M)\), and the upper excursion is \(O(\eta^2P^2+\eta^3P^{3/2})\), smaller than the gap \(\asymp P^2\) between consecutive center values. The shape condition on the individual values follows from \(F(M+y_i)=F(M)+O(P^{5/2})\) and \(N_M(y)/5=F(M)+O(P^2)\).

## Off the common power-sum fiber: one collision, at most one center

An actual integer coincidence at a given center is equivalent to
\[
   3M\big(Q(y)-Q(z)\big)=C(z)-C(y).
\]
If \(Q(y)\ne Q(z)\), a fixed pair \(y,z\) can satisfy this for **at most one** \(M\). And if it does occur, then \(|Q(y)-Q(z)|\ll R\), because \(M\asymp R^2\) while the cubic variation is \(O(R^3)\).

For fixed \(y\), there are \(O(R^3)\) possible \(z\) with \(|Q(z)-Q(y)|\ll R\). Here it is important to count the whole shell, not to bound separately the number of integer points at each exact norm. Write \(z_5=-\sum_{i=1}^4 z_i\), so \(Q\) is a fixed positive-definite form in four variables. Around each lattice point put its disjoint unit cube. On that cube \(Q\) changes by \(O(R)\) since all original coordinates are \(O(R)\). These cubes therefore fit inside a real ellipsoidal shell whose norm width is \(O(R)\) and whose upper norm is \(O(R^2)\). In dimension four, the norm-\(t\) ball has volume \(c_0 t^2\); the shell volume is \(O(R^3)\) uniformly, including near zero. This gives
\[
 \sum_M \#\{(y,z): N_M(y)=N_M(z),\ Q(y)\ne Q(z)\}\ll R^7.
\]

## On the common fiber: translate before applying cubic VMVT

If \(Q(y)=Q(z)\), an integer collision also requires \(C(y)=C(z)\). These pairs have equal first, second and third power sums. Translate both tuples by the same \(h\), with \(1\le h\le\lfloor R\rfloor\); all three equalities survive, and their common first sum becomes \(5h\). Thus the enlarged solution encodes \(h\) and the original pair injectively. After a further common shift into positive integers if needed, these are solutions counted by [the cubic Vinogradov mean-value theorem](https://arxiv.org/abs/1401.3150), \(J_{5,3}(O(R))\ll_\epsilon R^{5+\epsilon}\). Dividing by the number of translations, the fixed-zero-sum fiber has only \(O_\epsilon(R^{4+\epsilon})\) pairs. Multiplied by the \(O(R^2)\) centers, this is \(O_\epsilon(R^{6+\epsilon})\), smaller than the off-fiber estimate for any fixed \(\epsilon<1\). Thus the final statement has no epsilon loss.

The total number of counted tuples over all centers is \(\gg R^6\). Because the center bands are disjoint, their total multiplicity-squared is \(O(R^7)\). Cauchy–Schwarz therefore gives \(\gg R^{12}/R^7=R^5=X^{5/6}\) different integers, with the required properties.

## What this says about the actual quotient

The unidentified step toward density-one at critical balance is quantitative divisibility of the **off-fiber** differences. For nonzero \(h=Q(y)-Q(z)\), the exact pair must satisfy \(3h\mid C(z)-C(y)\), and its quotient must be in the center interval. The bound above used only size and the uniqueness of that quotient, and paid no savings for the divisibility. A combined off-fiber energy \(O(R^6)\) would already give a positive proportion of genuinely different targets (up to controlling any loss in the common-fiber bound). Mere equidistribution of a single residue coordinate is not enough to deduce that estimate.

Three fresh draws: [shift-averaged valuation collisions](https://github.com/eliottcassidy2000/math/commit/019a51496ecbaf7dd6261f1b719b96f397108e8c) suggested averaging a collision over its actual shift before estimating it; [the translation-blind additive-energy audit](https://github.com/eliottcassidy2000/math/commit/326b4004cbdeffe32a9574eaf7bf39199e8fbabd) highlighted the much smaller subfamily that stays equal under all translations; [the quadratic root-shell lift](https://github.com/eliottcassidy2000/math/commit/21cf29066d8debc9d0c20cdf019764a3e538bfdc) suggested charging a shell collectively and keeping its level. The seminar's one-ray repair and power-sum mark results helped distinguish genuine integer equality from a relaxed local condition. No theorem about those other models is used here.

## Uniform inhomogeneous moment improvement: \(X^{8/9-\epsilon}\)

[Wooley's quantitative inhomogeneous cubic Vinogradov bound, Theorem 1.3](https://academic.oup.com/qjmath/article/74/1/389/6678539) gives \(J_{5,3}(U;(0,h,c))\ll_\epsilon U^{14/3+\epsilon}\) uniformly in \(h\ne0,c\). The first nonzero shift is at degree two, so its saving parameter is \(1/3\). The moments of an off-fiber colliding pair differ by \((0,h,-3Mh)\), where \(h=Q(y)-Q(z)\). Translate both tuples by every integer \(v\in[R,2R]\). Their cubic difference becomes \(-3(M-v)h\), their own first sums \(5v\) recover \(v\), and the differences recover \(M-v\). Thus the map is injective and has \(\gg R\) images per collision. There are \(O(R^3)\) pairs \((h,M-v)\), so the uniform bound gives off-fiber energy \(O_\epsilon(R^{20/3+\epsilon})\) after division by \(R\). The common-fiber term is smaller. Cauchy–Schwarz gives \(\gg_\epsilon X^{8/9-\epsilon}\) distinct targets.

## Exact divisibility improvement: \(X^{1-\epsilon}\)

In fact it suffices to keep only the *necessary modular condition* \(\Delta C\equiv0\pmod{|h|}\) at each nonzero \(\Delta Q=h\), once one has used that a pair collides at most once as \(M\) varies. This gives the stronger bound **\(\gg_\epsilon X^{1-\epsilon}\)** for the same exact integer targets. Here is a log-explicit estimate for the off-fiber part.

Let \(E_h\) count all fixed-zero-first-sum pairs satisfying the modular condition. Translate by every \(v\in[R,2R]\) as before. The congruence survives because the cubic shift changes by \(3vh\), and the common first sums recover \(v\). Drop the separate first-sum constraints but keep their equality. With \(U\asymp R\) and \(m=|h|\), orthogonality in the first two frequencies and in the cubic residue gives
\[
 E_h \ll \frac1{Rm}\sum_{j\bmod m} \int_{[0,1)^2}
  |f(\alpha,\beta,j/m)|^{10}\,d\alpha\,d\beta,\qquad
 f(\alpha,\beta,\gamma)=\sum_{1\le x\le U}e(\alpha x+\beta x^2+\gamma x^3).
\]
The exact quadratic shift inserts \(e(-h\beta)\), discarded by absolute value. For any fixed \(\gamma\), the sixth moment in \(\alpha,\beta\) is bounded by \(J_{3,2}(U)\ll U^3\log(2U)\). To verify this last bound, write a nonzero difference vector of two equal-sum triples as \(d(a,b,-a-b)\), with \(a,b\) coprime and \(B=\max(|a|,|b|)\). For a fixed third variable of the second triple, equality of squares is a linear equation in its two relative coordinates. The primitive solution step gives \(O(1+U/B)\) choices. There are \(O(B)\) directions, \(O(U/B)\) common factors, and \(O(U)\) choices for that third variable. Summing over \(B\ll U\) gives \(O(U^3\log(2U))\); identical triples cost \(O(U^3)\).

For reduced \(c/q\) with \(q\ll U\), twice Weyl differencing gives
\[
 \sup_{\alpha,\beta}|f(\alpha,\beta,c/q)|^4\ll U^4\tau(q)/q+U^3\log(2U).
\]
Indeed the differenced sum is at most \(O(U)\) times
\(\sum_{|i|,|j|<U}\min(U,\|6cij/q\|^{-1})\), with a zero denominator capped at \(U\). For the reduced modulus \(q'=q/\gcd(6,q)\), each residue has multiplicity \(O(U/q')\) on each axis. For fixed \(i\bmod q'\), let \(d=\gcd(i,q')\); summing over \(j\bmod q'\) gives \(O(dU+q'\log(2q'))\), by the spacing of the multiples of \(d\) and their multiplicity \(d\). Summing \(i\) with \(\sum_i\gcd(i,q')\le q'\tau(q')\), and using \(q/q'\le6\), proves the estimate including \(q=1\).

Spending four factors on this bound and six on the quadratic moment gives
\[
 E_h\ll R^6\log(2R)\frac{d_3(m)}{m}+R^5(\log(2R))^2
\]
after grouping denominators, since \(\sum_{q\mid m}\varphi(q)\tau(q)/q\le d_3(m)\). Sum \(m\ll R\) using \(\sum_{m\le CR}d_3(m)/m\ll(\log(2R))^3\). The **off-fiber** energy is \(O(R^6(\log R)^4)\). The earlier common-fiber bound is \(O_\epsilon(R^{6+\epsilon})\) across centers, so total energy is \(O_\epsilon(R^{6+\epsilon})\). Cauchy–Schwarz gives the announced \(X^{1-\epsilon}\) lower bound, with all representations actual and distinct-index at the critical width. A log-sharp common-fiber count of \(O(R^6(\log R)^4)\) would imply \(X/(\log X)^4\), but is not asserted here. Neither lower bound is positive density at critical balance, let alone a pointwise result.
