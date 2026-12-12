# Plane factorization rules out every Möbius pencil cover

**Theorem.** Let \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) be étale and polynomial. If a nonconstant rational function \(h\) satisfies
\[
h\circ F=\phi\circ h \quad\text{for some }\phi\in\mathrm{PGL}_2(\mathbb C),
\]
then \(F\) is a polynomial automorphism. There is no nonresonance assumption on \(\phi\), and no regularity requirement on \(h\) at its base points. The argument works over any algebraically closed field of characteristic zero.

This closes the resonant branch left in [the moving-pencil residue test](https://github.com/eliottcassidy2000/math/commit/878a02053461471ba954dcbc28542a38c4668d5e) by using the fact that the ambient ring is the polynomial plane. It extends [Shannon's fixed rational pencil result](https://github.com/eliottcassidy2000/math/commit/23547ad38896d7e6e20f6e7cfaab341e61334d6d). It is not a proof that a general Keller map preserves such a pencil, or that it is invertible without that hypothesis.

## 1. Choose the primitive pencil

Let \(M=\mathbb C(x,y)\) and \(L\) be the relative algebraic closure of \(\mathbb C(h)\) in \(M\). It is a finite extension of \(\mathbb C(h)\). The map \(F^*\) restricts to an automorphism of \(\mathbb C(h)\), and hence restricts to an automorphism of \(L\): the image subfield has the same degree over \(\mathbb C(h)\) as \(L\).

The field \(L\) is rational. The rational map from the plane to the smooth projective curve with function field \(L\) restricts nonconstantly to some affine line (take a line through two points of definition with different images). It then extends from the line to a nonconstant map from \(\mathbb P^1\). Riemann–Hurwitz gives genus zero, and over the algebraically closed ground field the curve is \(\mathbb P^1\). Choose \(t\) with \(L=\mathbb C(t)\). In this coordinate the induced base action is another Möbius transformation. After moving one fixed point to infinity, it has the form \(\psi(t)=at+b\), \(a\ne0\).

Write \(t=A/B\) with coprime polynomials. As in the [relative-pencil calculation](https://github.com/eliottcassidy2000/math/commit/878a02053461471ba954dcbc28542a38c4668d5e), the identity \(t\circ F=at+b\) gives
\[
 B\circ F=cB,\qquad A\circ F=c(aA+bB)
\]
for a nonzero constant c. Indeed a common nonconstant polynomial factor of \(A\circ F\) and \(B\circ F\) would collapse a curve into the finite base locus \(A=B=0\), contradicting quasi-finiteness.

## 2. The geometric torus must split over the pencil field

Put \(K=\mathbb C(t)=L\). The generic fiber C on the affine chart \(B\ne0\) is smooth and geometrically integral (characteristic zero and K algebraically closed in M). Its coordinate ring is
\[
D=(\mathbb C[t]\setminus\{0\})^{-1}\mathbb C[x,y,B^{-1}],
\]
with \(t\) evaluated as \(A/B\). This ring is a UFD by localization. The generic map is étale over the field automorphism \(\psi^*\); its degree is \([M:F^*M]\). Applying [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) to the geometric generic map, as in the moving-pencil proof, forces degree one except possibly when C has genus zero and two geometric punctures. Indeed if the puncture number is r and the genus g, preimages of punctures contribute at least \(r(d-1)\) to total ramification \((2-2g)(d-1)\); for the remaining affine line case an étale polynomial has degree one.

In the two-puncture case the projective completion of C is a K-conic and is \(\mathbb P^1_K\) by [Tsen's theorem](https://stacks.math.columbia.edu/tag/03RD). If the two punctures were conjugate, they would form a single degree-two closed point. Its removal would give
\[
 \operatorname{Pic}(C)=\operatorname{Pic}(\mathbb P^1_K)/\langle [\text{deleted point}]\rangle=\mathbb Z/2\mathbb Z.
\]
Here divisors on the open curve are exactly divisors on the projective curve modulo the deleted point, and the rational equivalences come from the same function field. This contradicts factoriality of D. Therefore the punctures are separately K-rational, \(C\cong\mathbb G_{m,K}\), and
\[
 D^\times/K^\times\cong\mathbb Z.
\]
On this infinite cyclic group the generic map acts by multiplication by \(d\) or \(-d\), where \(d=[M:F^*M]\). This follows from the Laurent-polynomial description \(u\mapsto c_0u^{\pm d}\); the field automorphism affects scalars only.

## 3. Only finitely many vertical factors can act on the unit

For a finite value \(\lambda\) let \(n(\lambda)\) count distinct irreducible factors of \(A-\lambda B\) (zero if it is a nonzero constant). It is 1 except for finitely many \(\lambda\): the generic fiber is geometrically irreducible, and all but finitely many specializations remain so. Equivalently, homogenize to the maximal total degree. The generic form has no factor at infinity and is absolutely irreducible. Reducible forms of fixed degree are closed, being the union of the projective multiplication images over degree splits, so only finitely many fibers of the projective pencil can enter that locus or drop degree.

Pulling back the target polynomial \(A-\psi(\lambda)B\) gives \(ca(A-\lambda B)\). Distinct prime factors of the target pull back to disjoint sets of prime factors: a common source curve would be collapsed into the finite intersection of two target curves. Each target factor pulls back to at least one prime factor, since dominance makes its pullback a nonconstant polynomial. Hence \(n(\lambda)\ge n(\psi(\lambda))\).

On a finite orbit these inequalities round the orbit are equalities. On an infinite orbit, in both directions all but finitely many values have \(n=1\), so the whole sequence is 1. It follows that the finite list of reducible fibers, those with \(n(\lambda)>1\), is invariant under \(\psi\). The distinct factors on these fibers are permuted under pullback up to constant multiples. To see multiplicity one, the pullback of each reduced prime divisor is reduced by étale base change. The same permutation statement holds for factors of B by \(B\circ F=cB\).

Every unit of D is a product of powers of factors of B and of \(A-\lambda B\), times a constant: these are exactly the primes inverted in the indicated localization of the UFD \(\mathbb C[x,y]\). For a fiber with sole prime factor p of multiplicity m, the equation \(A-\lambda B=B(t-\lambda)\) gives \(m[p]=[B]\) in \(D^\times/K^\times\). Thus the factors of B and of the finitely many reducible fibers generate the unit group modulo scalars **rationally** (their classes span after tensoring with \(\mathbb Q\)); no squarefreeness of an arbitrary one-factor fiber is needed. They cannot all be trivial since the torus has a nonconstant unit. The finite permutation of these classes makes \(F^*\) have finite order on their span, which is the full one-dimensional rational vector space. The only possibilities for \(\pm d\) are then \(1,-1\), so \(d=1\).

The plane map is birational and étale, hence an open immersion by [Zariski's Main Theorem](https://stacks.math.columbia.edu/tag/05K0). The image cannot omit a curve, since its defining polynomial would be a nonconstant unit there. The coordinate ring is unchanged on removing finitely many points from the normal plane, so the open immersion is surjective and is an automorphism.

**Controls.** For the pencil \(xy\), the unit is witnessed by the two factors of its zero fiber. For \(t=x/y\), the finite fibers are irreducible; the necessary unit instead comes from the pole factor y. For \(h=(xy)^2\), using h itself overlooks the primitive generic component field \(\mathbb C(xy)\). These three cases explain why both the pole factors and the primitive-penciling step are needed. The noninvertible torus model \((t,u)\mapsto(t/d,u^d)\) from the prior note does not contradict the theorem: its unit u is not generated, even rationally, by factors of plane fibers.

Archive cues: the [graphic component rank](https://app.slack.com/archives/C0CR5PHT4LR/p1797040146531829) prompted reducing to a finite generator list before estimating degree; [Keller boundary jets](https://github.com/eliottcassidy2000/math/commit/a266aebf13789e69731d51b20d64f43a8537f621) prompted keeping the separate exceptional fibers rather than just the generic formal model; [elliptic halving and its quadratic twist](https://github.com/eliottcassidy2000/math/commit/f806282b4e8d1162b147a0bfdb7b53fd06a53580) prompted checking whether the two geometric ends split over the actual base field. The last point is settled here by the Picard group of the generic affine curve, not a comparison of point counts.
