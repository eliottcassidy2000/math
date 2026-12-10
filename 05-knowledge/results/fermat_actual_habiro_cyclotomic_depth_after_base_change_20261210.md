# Cyclotomic depth is the exact finite-base-change threshold for cyclic Habiro witnesses

Fix an odd prime \(p\), put \(k=\mathbf F_p\), and let \(A=f_{0*}1\) be the arithmetic algebra of the genuine analytic affine \(\operatorname{AnSpec}(H^{\rm an}/p)\) in [Scholze's Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). Its unit fiber has [exact exponent three over \(\mathbf Q\)](fermat_actual_habiro_exact_odd_exponent_connective_unit_20261210.md). We consider restriction of this algebra in \(D(G_{\mathbf Q},k)\) to \(D(G_K,k)\) for any number field \(K\subset\overline{\mathbf Q}\); no comparison of analytic section rings is required.

Write \(\mathbf Q_a\) for the degree \(p^a\) layer of the cyclotomic \(\mathbf Z_p\)-extension of \(\mathbf Q\) and \(s(K)=\max\{a:\mathbf Q_a\subseteq K\}\).

**Theorem.** At every depth \(a\ge1\):
- If \(a\le s(K)\), the unit-fiber square of **every** cyclic regular marking of degree \(p^a\) is zero after restriction to \(G_K\). In fact this holds for every character \(G_K\to\mathbf Z/p^a\), not just restrictions.
- If \(a>s(K)\), infinitely many prime-conductor degree-\(p^a\) markings of \(G_{\mathbf Q}\) have nonzero unit-fiber square after restriction to \(G_K\). Each factors under the unit through the actual \(A|_{G_K}\).

Thus the first depth at which a prime-conductor regular marking detects the square on the genuine algebra after base change is exactly \(s(K)+1\). The algebra \(A|_{G_K}\) itself still has exact exponent three for every finite \(K\). The threshold concerns the **family of cyclic witnesses**, not the square of \(A\), which never vanishes on such a base.

## 1. A cyclic square is exactly the Bockstein test

Let \(M=p^a\), \(C=C_M\), \(B=k^C\) the regular permutation algebra, and \(W=B/k\) the quotient by constants. The unit fiber is \(W[-1]\) in cohomological notation. On \(C\)-representations,
\[
      W^{\otimes2}\simeq k\oplus B^{M-2}.
\]
For a proof, the two exact sequences with common first term \(W\) are \(0\to W\to B\otimes W\to W^{\otimes2}\to0\) and \(0\to W\to B\to k\to0\). The latter uses \(W\simeq\operatorname{im}(\sigma-1)\). Both middle terms are injective regular-free modules, the first by untwisting the diagonal action. Their pushout (the dual Schanuel argument) gives \(W^{\otimes2}\oplus B\simeq k\oplus B^{M-1}\). Jordan decomposition over \(k[\sigma-1]/((\sigma-1)^M)\) gives the asserted cancellation.

Under this decomposition the unit-fiber square \(W^{\otimes2}[-2]\to k\) has no component on the regular summands, because \(B\) is projective. Its component on \(k[-2]\) is a nonzero multiple of the extension class of
\[
       0\to C_p\longrightarrow C_{p^{a+1}}\longrightarrow C_{p^a}\to0 .
\]
Indeed the usual cyclic two-extension \(0\to k\to B\overset{\sigma-1}{\to}B\to k\to0\) represents the nonzero class in \(H^2(C,k)\); its two connecting maps factor through the unit fiber after tensoring with \(B\) kills them, so the square is nonzero. Pullback along any profinite character \(H\to C\) preserves both the direct-sum decomposition and the zero components. Hence the unit-fiber square vanishes after pullback **if and only if** the character lifts to \(C_{p^{a+1}}\). No claim about an inflated regular summand remaining projective is needed.

## 2. Exact cutoff over \(K\)

If \(\mathbf Q_a\subset K\), the prime-to-\(p\) extension \(K'=K(\mu_p)\) contains \(\mu_{p^{a+1}}\), because \(\mathbf Q_a\,\mathbf Q(\mu_p)=\mathbf Q(\mu_{p^{a+1}})\). Over \(K'\) both coefficient groups identify compatibly with roots of unity, and the reduction on \(H^1\) is the surjection of Kummer quotients
\[
 K'^\times/(K'^\times)^{p^{a+1}}\longrightarrow
 K'^\times/(K'^\times)^{p^a}.
\]
The Bockstein is zero there. Restriction on \(H^2(G_K,k)\) to \(K'\) is injective by corestriction and the prime-to-\(p\) degree. Thus the original Bockstein is zero for every character of \(G_K\).

If \(\mathbf Q_a\not\subset K\), set \(F=\mathbf Q(\mu_{p^{a+1}})\). The automorphism \(\tau:\zeta\mapsto\zeta^{1+p^a}\) fixes \(K\cap F\): an intermediate field of the cyclic extension \(F/\mathbf Q\) not fixed by this order-\(p\) subgroup has degree divisible by \(p^a\) and contains \(\mathbf Q_a\). In a finite Galois extension \(M/\mathbf Q\) containing \(K,F\), lift \(\tau\) to an element of \(\operatorname{Gal}(M/K)\). This restriction map is onto \(\operatorname{Gal}(F/K\cap F)\), by the fixed-field description of its image. The [Chebotarev theorem](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) provides infinitely many rational primes \(q\) with that conjugacy class. Choosing a place upstairs with the specified representative gives a degree-one place of \(K\): the element fixes the coset of \(\operatorname{Gal}(M/K)\), so the unramified residue degree there is one. Also \(q\equiv1+p^a\bmod p^{a+1}\).

The prime-conductor character of \(G_{\mathbf Q}\) of degree \(p^a\) at \(q\) restricts surjectively on tame inertia at that degree-one place. A lift to \(C_{p^{a+1}}\) would be surjective on the same inertia group, and its Frobenius conjugation law would force \(q\equiv1\bmod p^{a+1}\), a contradiction. Hence that Bockstein and the corresponding unit-fiber square are nonzero over \(K\).

For each such marking \(B_q\), its unit splits after realization on the actual analytic affine by the connective-unit argument: filter the regular representation by trivial quotients and split the realized extensions. Adjunction gives \(B_q\to A\) under the arithmetic unit. Restrict it to \(G_K\) and use naturality of the square to get the asserted nonzero square on \(A|_{G_K}\). The cube is already zero over \(\mathbf Q\), and monoidal restriction preserves that equality. This proves exact exponent three. The argument names neither the scalar section ring nor its fundamental group.

For example, over \(K=\mathbf Q_{2}\) (the degree \(p^2\) cyclotomic **number field layer** in this notation, not a two-adic field), all depth-one and depth-two cyclic squares vanish. Infinitely many depth-three prime-conductor squares survive, and the square of the genuine Habiro algebra remains nonzero. The cutoff depends on the pro-\(p\) layer of the base, not just on whether it contains the primitive \(p\)-th roots.
