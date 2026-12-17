# Narcissistic radix census, carry channels, and the twin-prime triangle deficit

The supplied sequence is a census indexed by **base 2 through 16**, not a list of objects sharing one digit-power equation. In base b, a positive k-digit integer qualifies when it equals the sum of the kth powers of its base-b digits. [Dik Winter's complete table, hosted by Lionel Deimel](https://www.deimel.org/rec_math/dik2.htm) is the census source. I parsed it by base, checked every listed word by exact integer arithmetic, and checked uniqueness within each base. This verifies the entries and counts in that exhaustive catalog, not a new independent exhaustive search at the largest bases.

All supplied entries agree with the positive census **except 203 at base 15**. Winter and the [OEIS base-15 entry](https://oeis.org/A161952) give 202 positive entries. Adding zero makes 203 at base 15, but using that convention consistently also changes every other entry, for example 88→89 in base 10.

| Base | Positive count | Count factors | Largest occupied digit length | Factors of b²+1 | Two-digit count | Odd Rule 90 stencil entries at depth equal to the count |
|---:|---:|:---|---:|:---|---:|---:|
| 2 | 1 | 1 | 1 | 5 | 0 | 2 |
| 3 | 5 | 5 | 3 | 2·5 | 2 | 4 |
| 4 | 11 | 11 | 4 | 17 | 0 | 8 |
| 5 | 17 | 17 | 14 | 2·13 | 2 | 4 |
| 6 | 30 | 2·3·5 | 18 | 37 | 0 | 16 |
| 7 | 59 | 59 | 23 | 2·5·5 | 4 | 32 |
| 8 | 62 | 2·31 | 29 | 5·13 | 2 | 32 |
| 9 | 58 | 2·29 | 30 | 2·41 | 2 | 16 |
| 10 | 88 | 2·2·2·11 | 39 | 101 | 0 | 8 |
| 11 | 134 | 2·67 | 45 | 2·61 | 2 | 8 |
| 12 | 87 | 3·29 | 51 | 5·29 | 2 | 32 |
| 13 | 201 | 3·67 | 61 | 2·5·17 | 6 | 16 |
| 14 | 103 | 103 | 64 | 197 | 0 | 32 |
| 15 | 202 | 2·101 | 67 | 2·113 | 2 | 16 |
| 16 | 293 | 293 | 73 | 257 | 0 | 16 |

The last column is an exact cross-index, not a primality assertion: in F₂[x], the support size of (1+x)^N is 2^popcount(N) by factoring over the binary places. This is the [first-42 Rule 90 convention](https://github.com/eliottcassidy2000/numerology/blob/main/first-42-structural-cross-index.md). For example 134 and 88 both have eight odd Pascal entries at their respective depths, but they have different digit-census roles; the stencil does not predict either census. The supplied 203 would have 32 odd stencil entries; the corrected 202 has 16.

## A structural bridge to Fermat rungs and Pythagorean bookkeeping

For a two-digit invariant with leading digit a and last digit d, the equation a²+d²=ba+d is equivalent to
```
(2a−b)²+(2d−1)²=b²+1.
```
Every odd prime divisor of b²+1 is 1 mod 4 (b has order four there). If b is even, exactly one coordinate of a sum-of-two-squares representation is odd; selecting the odd one as the second coordinate and taking it positive retains one quarter of the signed ordered representations. If b is odd, b²+1 has 2-adic valuation one, both coordinates are odd, and taking the second positive retains half. In either case the classical two-square count leaves τ(b²+1) candidates. Exactly (±b,1) are invalid leading digits; all other candidates meet the digit bounds, and second coordinate −1 cannot yield a valid leading digit. Thus there are τ(b²+1)−2 two-digit solutions. This proves the two-digit column and explains the empty slots in bases 2,4,16 by Fermat primes 5,17,257. More generally at b=2^(2^(m−1)), m≥1, two-digit solutions exist precisely when F_m is composite. This is a literal reformulation of Fermat-rung factorization, not a faster test or evidence about a sixth Fermat prime.

The other number matches have to keep their carriers. For 88, the [radix/tournament archive](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) gives 88 unlabeled self-converse tournaments at seven vertices by the two Burnside terms 2^12/48+2^4/6=88. Unlike the digital count it does not change under radix recoding. In the [prepared four-mask result](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), 11 and 17 are minimum moduli for different error budgets, not counts. The first-42 atlas gives a separate arithmetic role for 30 (the squarefree Giuga relation). The factor columns give an explicit fingerprint for every requested entry without suggesting that shared primes determine the digit-count totals.

## What the histogram method can and cannot transfer

The old archive keeps a histogram of the digits to compute the candidate power sum, then **replays its positional digits**. Without the last step it is not an exact enumerator. The analogous missing data for Hardy–Littlewood are joint marks: whether the two selected integers are at separation exactly 2, not just how their separate histograms or residues are distributed.

There is a sharp elementary obstruction. Fix any radix b≥2, any finite wheel W, and any suffix length k. Put L=lcm(W,b^k). Choose i<j large enough that b^i≡b^j mod L: on prime powers dividing b both powers eventually vanish, and on the remaining factor their multiplicative orders suffice. Take i sufficiently large to choose 3≤r<b^i with b^(j+1)+b^i+r≡1 mod L. Put u=b^(j+1)+b^i+r, v=b^(j+1)+b^j+r, p=u−2. Then u,v have the same histogram, the same last k digits, and the same residue modulo W; both pairs pass the wheel because p≡−1 and u,v≡1 mod W. But only {p,u} has a separation-two pair. Indeed u and v merely swap the high 0 and 1; their distance can be made arbitrarily large. This is an exact obstruction to recovering the paired count from these marginal marks in general integer models.

Even the small samples can consist entirely of real primes: {179,181} versus {179,811} give the same decimal histogram data, last digit, and mod-210 data, with one twin pair versus none. Likewise {10889,10891} versus {10889,80191} preserve the last two digits and residue modulo 23100 of the exchanged point. Trial division through the square roots verifies all entries. This compares selected sets of primes, not two alternative descriptions of the full prime sequence.

## A genuine reduction: discard deep carries at a known price

For any fixed even base b and block modulus B=b^k, p→p+2 changes the **high** block only from the terminal suffix p≡−1 mod B, apart from a possible bounded small-prime exception (p≡−2 mod B is even). The carry pairs are Bm−1,Bm+1, with m≤(X+1)/B. Let ν_ℓ=1 for ℓ=2 and 2 otherwise, and μ_b=∏_(ℓ|b)(1−ν_ℓ/ℓ). The two forms have two forbidden classes at all primes not dividing b and none at those dividing b. Consequently the local constant for the m-sieve is s₂/μ_b. The [classical Selberg interval bound, Theorem 32](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) gives, for fixed b,k and X→∞,
```
limsup (discarded carry pairs)/(s₂ X/log²X) ≤ 8/(B μ_b).
```
Primes as small as the sieve level contribute negligibly (or simply omit m≤√(X/B) before sieving). The expected no-carry fraction is 1−1/(B μ_b), since precisely one of the B μ_b allowed suffixes is the carry class. Thus to settle the twin asymptotic it suffices to prove the **joint no-carry** main term for an unbounded sequence of fixed suffix lengths k, taking X→∞ first. All retained p,p+2 are inside one high-digit block. This is a concrete simplification of the [near-diagonal program](https://github.com/eliottcassidy2000/math/blob/10e0493228510af4852f2552e20665a35696b263/research/weil-hardy-littlewood-polylogarithmic-near-diagonal-blocks.md), not a proof that the required prime correlation holds in those blocks. In particular the histogram and wheel data alone cannot certify the no-carry main term.

AI-assisted analysis, with historical catalog entries checked exactly and the reductions proved separately.
