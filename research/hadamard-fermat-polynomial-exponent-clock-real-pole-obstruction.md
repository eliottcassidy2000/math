# Polynomial exponent dependence and real-pole denominators do not escape the Fermat fixed-clock obstruction

Extend [Weil's arbitrary fixed algebraic rational-clock theorem](https://github.com/eliottcassidy2000/math/blob/5bd23c866262bfe44da19ec47636e9a37b14a17d/research/weil-fermat-arbitrary-algebraic-rational-clock-obstruction.md), which explicitly leaves coefficients polynomial in the exponent open.

Put T_n=2^(n−1), M_n=2^T_n, F_n=M_n²+1. Let A_n,B_n be fixed Laurent polynomials in arbitrary nonzero algebraic clocks α_i^T_n with coefficients rational functions of T_n over algebraic numbers. Assume a common polynomial denominator D(T) (always possible) has gcd(D,conj D) with only real roots. In particular this allows ALL polynomial coefficients in T and arbitrary rational functions with only real poles.

**Theorem.** If A_n,B_n are integers with A_n²+B_n²=F_n for infinitely many n, all but finitely many norm hits are canonical (M_n,1) up to signs and interchange. More generally without the real-pole condition, on any phase containing infinitely many norm hits the only possible exponent dependence is a scalar rational norm-one rotation R(t) multiplying the *fixed* Laurent polynomial clock solution; no exponent polynomial can mix different toric directions in the orientation.

## Torsion-phase norm identity, including the exponent variable

As in Weil's proof, take the finitely generated multiplicative group of the clocks, their conjugates and 2, and split T_n=q t+r into finitely many phases removing torsion. Let Γ be the resulting free abelian root group and Λ=C[Γ], a Laurent polynomial domain stable under conjugation τ. The two coordinate expressions lie in Λ[t,1/D(qt+r)], with τ fixing t.

For every integral norm hit, A=τA and B=τB. Clearing the polynomial denominators makes each of these differences an exponential polynomial in integer t. The Skolem–Mahler–Lech theorem in its recurrence form (e.g. Theorem 1.3 of [Bell, A Skolem–Mahler–Lech theorem for iterated automorphisms of K-algebras](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D9C84E8CB2844B8570210A9F9CC896FF/S0008414X00002753a.pdf)) implies any nonzero such element has only finitely many zeros on a torsion-free root group: distinct roots have no root-of-unity ratio. Polynomial coefficients in t are permitted in this recurrence theorem. Uniqueness of exponential polynomial expansion identifies the resulting zero sequence with the zero element of Λ[t]. Thus A and B are conjugation-invariant fractions on each infinitely hit phase, not just numerically real at the selected n.

For Z=A+iB, the same argument gives in Frac(Λ[t])
    Z τZ = c² X^(2e)+1,
where c=2^r, X marks the primitive generator of the saturated 2^q ray, and e is its positive index. This is a nonzero Laurent polynomial independent of t.

## All exponent-polynomial dependence vanishes

If D=1, Z∈Λ[t]. Conjugation preserves degree in t, and Λ is an integral domain, so degree of ZτZ is twice degree of Z. The right side has degree zero. Therefore Z∈Λ, and both A=(Z+τZ)/2 and B=(Z−τZ)/(2i) have no remaining t dependence. Apply Weil's fixed-clock Laurent theorem, with the same phase preserved (or just its ray factorization and descent from sections 2–4). The polynomial coefficient escape is closed.

## Real-pole and unpaired-pole rational coefficients

Because A and B are fixed by τ, their reduced denominators in Λ[t] divide both D(qt+r) and its conjugate. We may therefore replace their common denominator by the polynomial gcd, which under the hypothesis has only real roots. For any such linear factor t−a, conjugation fixes its valuation. Since the right side of the norm identity contains no t factor,
    0=ord_(t−a)(ZτZ)=2 ord_(t−a)(Z).
Hence Z has no pole or zero at that factor. Cancelling every denominator gives Z∈Λ[t]. The degree argument again forces exponent independence. In particular a denominator whose nonreal poles are all unpaired under conjugation cannot help either.

## Exact surviving rational dependence in the general case

Now allow arbitrary D. Write Z=N(t,X_1,...,X_s)/D(t) with N∈Λ[t]. Factor in the UFD Λ[t]. The relation
    N τN = D τD (c² X^(2e)+1)
has only factors of two kinds: polynomials t−a and Laurent primes X−b on the primitive 2-ray, together with monomial units. Every nonunit irreducible in N is among these; therefore
    Z=R(t) η^t f(h^t)
in evaluated notation, i.e. Z=R(t) times one toric monomial times a polynomial supported on the one primitive 2 direction. Normalize f so f τf=c² X^(2e)+1. Then R τR=1 and the monomial unit η τ(η)=1, as in Weil's original factor allocation. All exponent dependence is in the scalar rational rotation R, and its finite poles must occur at nonreal conjugate-paired denominator roots. A simple allowed example is R(t)=(t−i)/(t+i); that algebraic norm condition alone does not guarantee integrality of the rotated Fermat coordinates. There remains a genuinely new arithmetic denominator problem in this case. No exclusion of general rational functions mixing t with the clock variables in their denominator is claimed.

## Fresh archive mechanisms

- [THM-3070 C3 leading cancellation gate](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/01-canon/theorems/THM-3070-polynomial-c3-one-face-escape-leading-cancellation-gate.md) motivates inspecting the maximum polynomial degree before any numerical specialization. Here the leading product cannot cancel because the Laurent ring is a domain.
- [Cyclotomic real-target norm ideal walk](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/cyclotomic-real-target-norm-ideal-walk-and-seventeen-step.md) separates conjugation-fixed valuation gates from split-pair choices. The real t-poles are exactly the fixed factors; their norm valuations double and cannot occur.
- [Rational three-cycle Mersenne norm involution](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/rational_three_cycle_mersenne_norm_involution_20261205/README.md) illustrates preserving the explicit rational involution rather than conflating a square relation with integrality. The remaining nonreal rotation factor is such a named rational degree of freedom.

This is a genuine exclusion of a larger second-orientation search grammar, not a proof that all Fermat numbers beyond the first five are composite.
