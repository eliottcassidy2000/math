# Nonabelian embedding problems distinguish the actual Habiro scalar realization

Fix odd \(p\), and write \(X=\operatorname{Spec}R\) for the ordinary scalar affine of the actual analytic Habiro chart of [Scholze, *Gestalten*, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). It is the scalar affine of [the cyclic Witt gap](https://github.com/eliottcassidy2000/math/commit/1c6b8cb83d7294c6bab2cc823dd3fa3ac825e134). Let
\[
 K=\ker\bigl(H^1(G_{\mathbf Q},\mathbf F_p)
              \xrightarrow{\kappa_1}H^1_{\rm et}(X,\mathbf F_p)\bigr).
\]
If \(K\) is finite-dimensional, the actual ordinary scalar affine has infinitely many pairwise distinct marked \(U_3(\mathbf F_p)\)-torsors not extracted from any arithmetic \(U_3(\mathbf F_p)\)-torsor. Here \(U_3\) is the upper-unitriangular Heisenberg group, of order \(p^3\) and **exponent \(p\)**, so this is independent of replacing cyclic order \(p\) by cyclic order \(p^2\). If \(K\) is infinite-dimensional, the same comparison already loses infinitely many mod-\(p\) arithmetic characters. We do not decide which alternative holds.

## 1. The marked finite \(p\)-group functor

By the [connective-unit argument](https://github.com/eliottcassidy2000/math/commit/276ddfcf6392efed4344f68be176ecc0b5f3b93b), every finite \(p\)-group representation becomes a finite sum of units additively. The [normal-basis extraction](https://github.com/eliottcassidy2000/math/commit/61e1166020120cdfa7720e1f15beee4f98529cba) sends its marked torsor to an ordinary finite étale torsor with the same group, commutes with products, and commutes with quotients by normal subgroups. This applies to an arbitrary homomorphism to a finite \(p\)-group, not only a surjection, by using the full regular deck set.

For a connected scalar \(X\) with a geometric base point, the regular markings of all finite \(p\)-quotients of \(G_{\mathbf Q}\) form a compatible system of finite étale scalar torsors. Choose a compatible point in their geometric fibers, possible by compactness since all the transition maps of these finite fibers are onto. The monodromy maps assemble to
\[
                   \rho:\pi_1^{\rm et}(X)^{(p)}
                      \longrightarrow G_{\mathbf Q}^{(p)}
\]
up to conjugation in the target, where superscripts \((p)\) denote maximal pro-\(p\) quotients. Pullback along \(\rho\) on finite markings is the extraction above. The map is onto exactly when \(\kappa_1\) is injective: a proper closed image has proper image in some finite \(p\)-quotient and is contained there in a maximal subgroup of index \(p\), giving a nonzero character killed by pullback. A section cannot exist: a saturated tame cyclic character without an arithmetic \(p^2\)-lift would acquire one by scalar lifting and composition with that section. The remainder of the proof does not require \(X\) connected.

## 2. Local arithmetic obstruction with independent tame and unramified marks

Assume \(K\) finite-dimensional. Choose an arithmetic \(p\)-character \(\psi\notin K\), and take the finite abelian \(p\)-extension cut out by \(\psi\) and a basis of \(K\). Its compositum with \(\mathbf Q(\mu_p)\) allows a Frobenius that annihilates \(K\), is \(1\) under \(\psi\), and is trivial on \(\mathbf Q(\mu_p)\): the first two conditions are compatible by linear independence and the last field has prime-to-\(p\) degree. Finite Chebotarev gives infinitely many unramified primes \(q\ne p\) with these specifications. In particular \(q\equiv1\bmod p\), \(\psi|_{G_{\mathbf Q_q}}\) is nonzero unramified, and every character in \(K\) restricts to zero locally at \(q\).

Let \(\chi_q\) be a nonzero degree-\(p\) conductor character at \(q\). Its local inertia value is nonzero, so \((\chi_q,\psi)\) has independent local inertia and Frobenius images in \(\mathbf F_p^2\). The same holds for every pair of arithmetic characters \((\chi'_q,\psi')\) with the same scalar images as \((\chi_q,\psi)\), since their differences belong to \(K\).

None of those arithmetic pairs lifts locally to \(U_3(\mathbf F_p)\) under the quotient by its center. Indeed wild inertia at \(q\ne p\) has trivial image in a finite \(p\)-group. In the tame presentation, Frobenius conjugates a generator of prime-to-\(q\) inertia by the \(q\)-th power; see [the local tame presentation](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/lifting-gvalued-galois-representations-when-ell-neq-p/1A84232602F99426E2C6AFE012A1632C). Since \(U_3(\mathbf F_p)\) has exponent \(p\) at odd \(p\) and \(q\equiv1\bmod p\), the two images must commute. In the Heisenberg group the commutator of two lifts is the determinant of their respective quotient vectors, so independent quotient vectors cannot commute.

## 3. The same embedding problem always lifts on the scalar affine

The central extension \(1\to\mathbf F_p\to U_3(\mathbf F_p)\to\mathbf F_p^2\to1\) has an obstruction in \(H^2_{\rm et}(X,\mathbf F_p)\) to lifting a marked \(\mathbf F_p^2\)-torsor, namely the [class of the gerbe of central lifts](https://www.math.umd.edu/~atma/Heisenberg.pdf). On \(X\) that group is zero by [the affine Artin–Schreier theorem](https://stacks.math.columbia.edu/tag/0A3K). Thus the scalar pair \((\kappa_1\chi_q,\kappa_1\psi)\) has a Heisenberg torsor lifting it. If one such torsor came by extraction from arithmetic, its marked quotient would give an arithmetic lifting pair with the same scalar images, contrary to the local obstruction.

The scalar pairs are different for different selected \(q\): the difference \(\chi_q-\chi_{q'}\) ramifies at \(q\), while every character in \(K\) is unramified there. Each pair is also independent in scalar \(H^1\), since a combination in \(K\) would restrict to zero at \(q\), contradicting the independent local pair. Therefore the lifted marked torsors are pairwise distinct. In the connected case they are connected covers, because their quotient monodromy is onto \(\mathbf F_p^2\) and no proper subgroup of the Heisenberg group surjects onto its Frattini quotient.

This comparison is only for ordinary finite étale scalar torsors on the actual chart. It does not determine \(K\), identify \(R\) with a curved ring, or assert that a chosen conductor's scalar marking is nontrivial without the stated finite-kernel hypothesis.
