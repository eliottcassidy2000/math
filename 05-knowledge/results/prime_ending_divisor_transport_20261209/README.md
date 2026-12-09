# The decimal-20 boundary of the signed proper-divisor measure

This extends [the dyadic split](../signed_proper_divisor_dyadic_boundary_20261209/README.md) and [the marked reciprocity reader](../ferrers_reciprocity_aliquot_decimal_shtuka_20261209/TRANSFER_TEST.md). The four decimal endings by themselves do not carry the Hilbert sign. Keeping the co-divisor's mod-20 label does, and separates the change of measure from the one removed divisor.

## Complementary-factor theorem

Fix j≥0, restrict roots M≤X to M=2^j m, gcd(m,10)=1, optionally fix m in one of the four unit classes t modulo 10. Keep just proper A|M² with 5∤A, weighted by A. Record sign chi4(oddpart A) and odd part of its complementary divisor l=oddpart(M²/A) modulo 10. Set r(l)=product p^ceil(v_p(l)/2), and
\[
 F_\pm(d)=\sum_{\substack{l\equiv d\ (10)\\ \chi_4(l)=\pm1}}\frac1{l r(l)},\qquad B_j=\sum_{e=0}^{2j}2^{-e}=2-4^{-j}.
\]
Then the normalized limiting positive and negative weights in ending d are
\[
 B_jF_+(d)-[d=1],\qquad B_jF_-(d).
\]
Normalization is by the sum of M² over the conditioned roots. In the original divisor's odd-part label a, this row appears at a=t²d^{-1} mod 10. In particular fix t before interpreting a change of sign, or one is averaging different charts.

Proof. Write M²/A=2^e l. Then 0≤e≤2j and r(l)|m. Because r(l) is coprime to ten, this condition takes a fraction 1/r(l) of the quadratic weight of m≡t mod 10 in the limit. The weight factor is 2^{-e}/l. The square m² has sign +, hence both l and oddpart A give the same sign. The only excluded term is the positive e=0,l=1. Limit and sum may be exchanged: the cumulative quadratic weight of multiples of r is O(X³/r), also when r>X (the sum is zero), and ∑1/(l r(l)) converges since r(l)≥sqrt(l). For fixed j, the same power-sum argument with O(X²) residue-class error gives normalized O_j(log X/X), with l≤X². The limit is identical in each permitted t since all four root classes have equal limiting quadratic weight.

More generally a finite group character eta on (Z/20Z)^× has joint moment before the removal
\[
 B_j\prod_{p\nmid10}\frac{1+\eta(p)/p^2}{1-\eta(p)^2/p^3}.
\]
Subtract 1 for the proper moment. This is Fourier inversion on eight labels, not four; the quadratic mod-4 character does not descend to the mod-10 quotient. The same argument works for positive real weights A^u, replacing p^-2, p^-3 by p^(-u-1),p^(-2u-1), respectively, and B_j by ∑2^-eu. The signs and thresholds below are for u=1 only.

## Sign localization

Approximate negative fractions by complementary ending, with 5 excluded on both root and divisor:
| ending l | j=0 | j=1 | j→∞ |
|---|---:|---:|---:|
| 1 | 63.25% | 2.39% | 2.06% |
| 3 | 93.41% | 93.41% | 93.41% |
| 7 | 82.80% | 82.80% | 82.80% |
| 9 | 9.94% | 9.94% | 9.94% |

Thus **just one row changes majority sign**, and the other three do not merely preserve their sign: their exact conditional proportions are independent of j. More generally, for any odd radix factor b, fix roots coprime to b and keep odd complementary factors coprime to b. Every reduced ending modulo b other than 1 has an invariant sign ratio across all dyadic strata. The only exception to scalar multiplication of the table is the single positive line at 1. If the prime factors of b themselves are needed, stratify their valuations separately before reading the unit part.

The numerical signs have a simple absolute tail certificate. Write l=a b² with a squarefree; then r(l)=ab. For l>N discard squarefree and congruence restrictions in the remainder. For b≤sqrt(N) use ∑_{a>N/b²}a^-2≤2b²/N; for b>sqrt(N) sum ζ(2)b^-3. Together the tail is at most (2+log N+4)/N for N≥4. At N=2,000,000 the error per cell is <0.000011, enough to prove all strict comparisons (and the displayed percentages are approximate). In column 1 the majority criterion is B_j(F_+(1)−F_-(1))<1, so it suffices to compare B_0=1 and B_1=7/4. This explains why deeper even strata never flip back.

Pooled only across j, root quadratic-weight densities are proportional to 2^-j, and conditional on j≥1 the average B_j is 13/7. The entire negative fraction in the 5-free experiment is about 71.46% for odd roots and 23.05% for even roots. These are **new conditioned measures**, not revised values for the earlier 59.06% and 22.24% ensembles. All four t are odd, but t² is 1 on {1,9} and 9 on {3,7}; root parity alone cannot select the terminal chart.
