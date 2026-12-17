# Narcissistic numbers by base: an exact quadratic overlap analogue of the twin deficit

The sequence is a list of **base-by-base counts**, not a list of fixed points. Counting the rows in Winter’s table gives the supplied list with one correction: **base 15 has 202 positive fixed points, not 203**. Including zero would give 203 there, but would change every other base as well. The positive convention includes the b−1 single-digit fixed points. Source: [Dik Winter's original computation](https://www.deimel.org/rec_math/dik2.htm), independently indexed by base in [OEIS A161953 and cross-references](https://oeis.org/A161953/internal). The earlier [Armstrong/Farey chart](https://github.com/eliottcassidy2000/math/blob/445ab57eb84b820699ab9d70bfacb432b61546f6/05-knowledge/results/armstrong_farey_divisor_chart_20261201/README.md) gives the exact two-digit count τ(b²+1)−2. No high-digit census is being rerun here.

| Base b | Total | Total factored | Multi-digit | Gaussian norm b²+1 | Exactly 2 digits | At least 3 digits |
|---:|---:|---|---:|---|---:|---:|
| 2 | 1 | 1 | 0 | 5 = 5 | 0 | 0 |
| 3 | 5 | 5 | 3 | 10 = 2·5 | 2 | 1 |
| 4 | 11 | 11 | 8 | 17 = 17 | 0 | 8 |
| 5 | 17 | 17 | 13 | 26 = 2·13 | 2 | 11 |
| 6 | 30 | 2·3·5 | 25 | 37 = 37 | 0 | 25 |
| 7 | 59 | 59 | 53 | 50 = 2·5·5 | 4 | 49 |
| 8 | 62 | 2·31 | 55 | 65 = 5·13 | 2 | 53 |
| 9 | 58 | 2·29 | 50 | 82 = 2·41 | 2 | 48 |
| 10 | 88 | 2·2·2·11 | 79 | 101 = 101 | 0 | 79 |
| 11 | 134 | 2·67 | 124 | 122 = 2·61 | 2 | 122 |
| 12 | 87 | 3·29 | 76 | 145 = 5·29 | 2 | 74 |
| 13 | 201 | 3·67 | 189 | 170 = 2·5·17 | 6 | 183 |
| 14 | 103 | 103 | 90 | 197 = 197 | 0 | 90 |
| 15 | 202 | 2·101 | 188 | 226 = 2·113 | 2 | 186 |
| 16 | 293 | 293 | 278 | 257 = 257 | 0 | 278 |

## What is structural in the ledger

* The apparent equality of the base-13 and base-15 multi-digit totals (189 and 189) was a mixed zero-convention artefact. The corrected counts are 189 and 188; their two-digit strips have sizes 6 and 2, and the higher layers are 183 and 186.
* 62→58 and 134→87 show why totals should not be fitted by a monotone recurrence. Even the nontrivial subtotal can decline (55→50 and 124→76 respectively). A change of base changes the whole digit equation.
* Bases 2,4,6,10,14,16 are exactly the empty two-digit charts here, because the displayed norms are prime. Bases 4 and 16 are consecutive powers along the Fermat ladder, not standalone numerical coincidences. Base 16's 293 is thus 15 one-digit and 278 from higher ranks, with no two-digit contribution.
* Base 11's 134 has a **122** high-rank subtotal, equal to its norm b²+1. The counts have distinct definitions and the identity does not persist across bases. Decimal 88 has its own meaning as the complete positive census; it is not a claim that the value 88 is an Armstrong fixed point.

## The numerals can be read in two different ways

Fixing the *digit string* fixes the exponent and power sum, so solve one increasing base polynomial. In contrast, fixing the *integer value* asks to convert it afresh in each base; it is enough to check 2≤b≤N to require at least two digits. This is a finite exact screen not tied to Winter’s upper base limit.

| Displayed numeral | Literal decimal digit string as fixed point (base → integer value) | Bases where its integer value is a multidigit fixed point |
|---:|---|---|
| 1 | all b≥2 | none |
| 5 | all b≥6 | 3 |
| 11 | none | none |
| 17 | base 43 → 50 | 3, 13 |
| 30 | none | none |
| 59 | none | none |
| 62 | none | 4 |
| 58 | none | 17 |
| 88 | base 15 → 128 | none |
| 134 | base 8 → 92 | 7 |
| 87 | none | none |
| 201 | none | none |
| 103 | base 5 → 28 | none |
| 203 | base 4 → 35 | none |
| 293 | none | 138 |
| 202 (corrected count) | none | none |

Examples: literal 103 works in base 5 as 28, but integer 103 is never a multidigit fixed point. Literal 203 works in base 4 as 35, even though it is not the correct positive base-15 census. Integer 293 **is** a fixed point, but in base 138: its digits are (2,17) and 2·138+17=2²+17². Integer 17 works in both bases 3 and 13. Literal (88) in base 15 gives 128=8²+8², while integer 88 has no multidigit base witness. Crossovers between the two columns are exact; they are not assertions about prime distribution.

## Exact mean at rank two

Let ρ(d) count the roots of x²+1 mod d. For b≥1 the norm b²+1 lies strictly between b² and (b+1)², so the small-divisor half contains exactly the divisors d≤b. Therefore
```
Σ_(2≤b≤X) N₂(b) = (3/π)X log X + O(X).
```
Indeed ρ is multiplicative: ρ(2)=1, ρ(2^j)=0 for j≥2, odd split prime powers have two roots, and inert prime powers have none. Hence its Dirichlet series is ζ(s)L(s,χ₄)/ζ(2s). The elementary hyperbola argument gives Σ_(n≤Y)(1*χ₄)(n)=(π/4)Y+O(√Y) since χ₄ has bounded partial sums. Convolving by μ on squares gives Σ_(d≤Y)ρ(d)=(3/(2π))Y+O(√Y log(2Y)). Partial summation and counting b∈[d,X] in each residue class give the formula after doubling and subtracting two per base. This is the digit specialization of the classical [quadratic divisor problem](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5961-11511_2006_Article_BF02391856.pdf), not a new divisor asymptotic.

## A different overlap exponent for pairs of empty two-digit charts

Define C_f=∏_p (1−ρ(p)/p)/(1−1/p) in increasing prime order; it is finite and positive by the [Mertens theorem in arithmetic progressions](https://arxiv.org/abs/0906.2132). For h≥1 define S_f(h) for the pair of polynomials f(b)=b²+1 and f(b+h): at each prime the numerator is one minus the fraction of residues hit by either root set, and the denominator is (1−1/p)². This is the local factor for **both bases having empty two-digit charts**. The Bateman–Horn prediction for actual pairs is not used or proved.

**Theorem.** Uniformly in T≥0 as H→∞,
```
Σ_(T<h≤T+H) S_f(h) = C_f² H + o(H) + O(log log(T+H+e^e)).
```
The o(H) is uniform in T. At every fixed multiple of the log-log scale there are intervals whose mean has a positive excess. This is one power less than the [linear twin–twin moving-window law](https://github.com/eliottcassidy2000/math/blob/a25c77b424784904239e9d234599cb801bc18f35/research/parallel-prime-shift-local-singular-series-uniform-threshold.md), even though both models have two marked roots wherever they split.

**Exact local dictionary.** At odd inert primes there are no roots. At split primes the root pair is ±i, i²=−1, and its translate has overlap 2 at h=0, overlap 1 at h=±2i, and no overlap elsewhere. Equivalently the single overlap lies on h²+4=0 modulo p. These are three distinct rows for odd p. At 2 both local roots agree if h is even, and exhaust the field if h is odd. A uniform h at a single prime again gives the square of the single-polynomial local factor: with uniform (b,h), b and b+h are independent.

**Moving-window proof.** Set Q=H+6, and truncate at Q. The generic factors at odd primes are (1−2ρ(p)/p)/(1−1/p)². Their partial products stay bounded above and below, by Mertens in the two classes modulo 4, and the generic tail after Q tends to 1. At split primes the multiplier above the generic factor is 1+j/(p−4), where j is the overlap. For fixed moment order r, expand the truncated residual as a squarefree divisor sum with nonnegative coefficients bounded by (C_r)^{ω(d)}/d. For each d the supporting shifts occupy at most 3^{ω(d)} CRT classes, hence at most 3^{ω(d)}(H/d+1) rows in a moving interval. The H/d part gives a uniformly bounded Euler product, and the +1 part divided by H is O_r((log Q)^O_r(1)/H), so the truncated products have bounded fixed moments. For a fixed cutoff y and primes y<p≤Q, the mean square of the sum of collision indicators weighted by 1/p is O(1/y²+(loglog Q)²/H): two distinct primes use at most nine CRT classes, a single prime at most three. By Cauchy–Schwarz, the medium-prime residual changes the mean by o(1) as first H and then y tend to infinity; fixed y is exact in the limit by CRT. This proves the truncated mean C_f²+o(1) uniformly in T.

For the large primes let V=∏_(T<h≤T+H) h(h²+4) and U=∑1/(p−4) over split primes p>Q dividing V. Each such prime sees at most three rows in the interval, with total overlap ≤4 and per-row overlap ≤2. As before, for the residual logarithms ell_h we get 0≤ell_h≤2U and ∑ell_h≤4U. Thus ∑(exp(ell_h)−1)≤2(exp(2U)−1). Put Z=max(Q,log V,3). Above Z the reciprocal-prime cost is O(1/log Z), since the prime product divides V. Below Z only split primes occur, so Mertens in progressions bounds 2U by loglog Z−loglog Q+O(1). The maximum truncated weight is O(log Q): only the split primes can add local overlap to the bounded generic product. Consequently the whole residual costs O(log Z), which is O(log H+loglog(T+H+e^e)). Absorb log H in o(H). The generic tail tends to 1 and costs o(H), including when H is on the critical scale.

**Sharpness.** Take h_y=∏_(p≤y)p. Every small prime then gives its maximum pair factor, whose product is asymptotic to C_f e^γ log y: the maximizing pair factor equals the single factor divided by (1−1/p). The generic tail tends to 1 and collision factors are ≥1. Since loglog h_y~log y, that one row gives at least (C_f e^γ−o(1))loglog h_y. Start an interval of length ~C loglog h_y there. The truncated mean is already C_f²+o(1), the named row originally carried only O(log(H+6)) in the truncated product, and the other rows lose at most the common generic factor 1+o(1). The full mean thus has positive excess over C_f².

## What transfers back to Hardy–Littlewood

The overlap mechanism is genuinely the same as in the twin deficit: mark two roots, distinguish one overlap from two, average over translations, and charge the exceptional mass only after enforcing the per-row cap. Which primes can see the overlap changes the power. For twin pairs every sufficiently large prime has two fixed roots; for the Gaussian chart only half the primes do. This makes the digit construction an independent stress test of the local-factor argument, not evidence for an equidistribution estimate on actual primes. The missing steps remain cancellation for real prime tuples in the twin rectangle and the prime-value asymptotic for b²+1 in the digit model.

[Exact replay](checks/narcissistic-base-census-quadratic-overlap.js) checks the two-digit columns, literal/converted numeral screens, and the local quadratic overlaps. Winter’s published table is the source for the full census.
