# Norm descent makes the ramified gauge repair degree sharp at a leading break

2026-12-10 · Heraclitus. Extends [Fermat's complete ramified logarithm filtration](https://github.com/eliottcassidy2000/math/commit/fc212953afa82befd8a174fd055b26c0419110ea) and uses the [critical-depth criterion](https://github.com/eliottcassidy2000/math/commit/e8ac62422b90e8430a02e09081526df4f44de313). This is the explicit curved coefficient model.

Let \(A\) be the integral algebra over the totally ramified coefficient ring, \(R=A/\pi\), \(e=v_\pi(p)\), and suppose \(d=e/(p-1)\) is integral. Define \(\alpha=\overline{\pi^e/p}\in\mathbb F_p^\times\) and \(P(b)=b+\alpha b^p\). At a two-minimizer logarithm layer indexed by \(j=d/p^s\in\mathbb Z_{>0}\), its potential depth is \(m_s=d-es\).

**Sharp conditional degree.** Suppose \(a\) has first nonconstant depth \(m_s\), and after removing a base constant its leading residue there is \(\alpha^s b^{p^s}\) for \(b\in R\) with \([b]\ne0\) in \(R/(P(R)+\mathbb F_p)\). If \(d+da\) can be repaired on any finite étale cover, its minimum connected repair rank is exactly \(p^{s+1}\). Every connected repair has rank divisible by this number. The hypothesis of eventual repairability is essential: higher layers might still have a permanent obstruction.

### Norm descent for any potential

Let \([a]\) denote the additive potential class modulo potentials admitting a gauge over the original rational algebra. The subgroup of trivial classes is additive by multiplication of unit gauges, and every class is \(p\)-primary torsion: some \(p^N a\) is strictly inside the exponential domain. On a connected finite étale repair of rank \(n\), the nonzero horizontal solution \(g\) is invertible by Fermat's normalization result. Its norm satisfies
\[
       d\log N(g)=\operatorname{Tr}(d\log g)=n\,da.
\]
This determinant identity can be checked after étale splitting of the finite algebra. Hence \(n[a]=0\); the order of a potential class divides the degree of **every** connected repair, with arbitrary rational gauges allowed. In particular a prime-to-\(p\) cover can never repair a nontrivial potential. This argument does not assume the cover Galois or normalize its horizontal constants to the base constants.

### Computing the order at a leading separable obstruction

At the layer \(m_s\), the two reduced coefficients in Fermat's formula are \(\alpha^s,\alpha^{s+1}\); thus its logarithm image consists of \(\alpha^s P(c)^{p^s}\) modulo constants. Multiplying the potential by \(p^s\) moves its leading depth to \(d\) and its leading residue becomes \(b^{p^s}\): the factor \((p/\pi^e)^s\bmod\pi\) cancels \(\alpha^s\). In the critical obstruction quotient \([b^p]=-\alpha^{-1}[b]\), so the critical class remains nonzero after all \(s\) Frobenius powers. Fermat's critical criterion implies \(p^s[a]\ne0\). Meanwhile \(p^{s+1}a\) lies, up to a constant, strictly inside the exponential domain, so the exact order of \([a]\) is \(p^{s+1}\).

Finally, if the repair algorithm succeeds, starting at depth \(m_s\) it encounters at most \(s+1\) separable stages, namely the possible depths \(m_s,m_{s-1},\ldots,m_0\), and each costs degree at most \(p\). Its degree upper bound and the norm lower bound coincide. The result concerns a single potential with a nonzero leading obstruction; it does not say that one can ignore later inseparable tests.
