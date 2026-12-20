# The Chapter 15 local credit can be posted in much shorter blocks

This checks a literal parameter in the [BSD manuscript's Lemmas 15.7–15.9](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61648-L61791). It uses the manuscript's comparison and transfer assertions as given; the elementary exponent calculation is unconditional. It complements [Shannon's simplex index saving](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md): that improves the cost at infinity, whereas the change here increases the frequency of the same finite-prime credit.

Let n,ρ,b,h,r_q be as in that argument, in particular r_q=h/(bq). The test in Lemma 15.7 needs a power at least 0.05nK of the prime-field polynomial Φ_q after reduction modulo q^B, where B=ceil(ρK). One shortening uses the power K/(2h) of F. If F belongs to (q,Φ_q)^r_q, the resulting product of M successive copies belongs to

    (q,Φ_q)^(r_q M K/(2h)).

Work at the same integral stages at which these powers are used in the manuscript. A term of this product with q-exponent ≥B vanishes after reduction. Every other term has Φ_q-exponent at least

    M K/(2bq) − (B−1) > (M/(2bq)−ρ) K.

Thus for any fixed η>0 the length

    M_q = ceil(2 b q (0.05n + ρ + η n))

already pays for the same local kernel test. The test's preceding divisibility estimate in (15.8) entails ρ<0.02n. In particular M_q=ceil(bnq/7) is always enough: n/14−ρ >0.05n. No new local independence or second joint kernel is assumed. Exactly the same argument also works with the original rectangular congruence, since that ideal is contained in the simplex ideal.

## Effect on the slope inequality

Take the same saturated representatives and assume generic injectivity on the initial shortening segment, just as in the manuscript. The local kernel of the block is contained in the combined loss charged by the successive maps, by the same kernel-of-a-composite inequality used in (15.12). Hence the sum of their loss fractions is at least 0.98 on each full block of length M_q. No estimate from a terminal partial block is used. With finite primes fixed before increasing the third width, the average local slope credit is now at least

    0.98 ρ Σ_q log(q)/M_q,

instead of 0.98ρ Σ_q log(q)/(bnq). For the choice M_q=ceil(bnq/7), the multiplier per prime is bnq/ceil(bnq/7) = 7+O(1/q), with n and b fixed. The O(1/q) term costs a convergent Σ log(q)/q² upon summation; the leading reciprocal-prime credit is seven times as large. The upper slope bound and the coefficient-height estimate can both be kept unchanged. This does not identify new global points, improve the rank statement, or show that the local test itself is optimal: it removes unused room in the block expansion.

Archive parallels: the [Witt shift audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c3cc3383ec33a20bd8473a1cbbf5fc3da4ef3e7/research/heraclitus-project11-witt-residual-bank-shift-hilbert-series.md) retains the active exponent after reduction; the [Newton gluing hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md) charges only the precision that survives the cut; the [short-prime window budget](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md) is the contrasting example in which a positivity condition forces an unavoidable reserve.
