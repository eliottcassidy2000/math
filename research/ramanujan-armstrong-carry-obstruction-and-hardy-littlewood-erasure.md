# Armstrong counts, carry obstructions, and the Hardy–Littlewood twin deficit

## Census and convention
Dik Winter's [original digit table](https://deimel.org/rec_math/dik2.htm) is a census of positive fixed points: an integer with k base-b digits is fixed when it equals the sum of their kth powers. I parsed the headers and checked each listed numeral by exact integers, against its own base, digit count and power-sum identity, also checking distinctness within each base. This replays and summarizes the published census, not an independent exhaustive search across all digit histograms. The largest digit length below is observed, not the crude length bound. The base-15 positive total is **202**, not 203, as confirmed by the [base-15 list](https://oeis.org/A161952). Including zero would change *every* row, not just that one. The positive census has 1,351 entries across the 15 bases (counted separately per base), 1,231 of them multidigit.

| Base | Positive total | Factorization of total | Two-digit fixed points | Max length | Multidigit gap-one pairs | Two-digit fixed points when the total itself is used as base |
|---:|---:|---|---:|---:|---:|---:|
| 2 | 1 | unit | 0 | 1 | 0 | not a base |
| 3 | 5 | prime | 2 | 3 | 0 | 2 |
| 4 | 11 | prime | 0 | 4 | 1 | 2 |
| 5 | 17 | prime | 2 | 14 | 1 | 6 |
| 6 | 30 | 2·3·5 | 0 | 18 | 4 | 2 |
| 7 | 59 | prime | 4 | 23 | 4 | 2 |
| 8 | 62 | 2·31 | 2 | 29 | 4 | 2 |
| 9 | 58 | 2·29 | 2 | 30 | 10 | 2 |
| 10 | 88 | 2³·11 | 0 | 39 | 8 | 2 |
| 11 | 134 | 2·67 | 2 | 45 | 10 | 0 |
| 12 | 87 | 3·29 | 2 | 51 | 6 | 6 |
| 13 | 201 | 3·67 | 6 | 61 | 12 | 2 |
| 14 | 103 | prime | 0 | 64 | 4 | 6 |
| 15 | 202 | 2·101 | 2 | 67 | 10 | 2 |
| 16 | 293 | prime | 0 | 73 | 19 | 22 |

In that last column, 203 (the alternative count including zero in base 15) would instead give **14** two-digit fixed points in base 203, since 203²+1=2·5·13·317. Base 202 gives 2 since 202²+1=5·8161. This amplifies a one-unit convention change into a real arithmetic change, but is not a law for the *total* numbers in those bases.

Notable number sightings, with type distinguished:
- **Literal fixed-point values, not just counts:** 5=(12)₃; 17=(122)₃=(14)₁₃; 62=(332)₄; 134=(251)₇. All are multidigit. Of the others in the requested list, none occurs as an actual multidigit fixed point in Winter's bases. The numeral strings give distinct matches: (103)₅=28, (203)₄=35, (134)₈=92, and (88)₁₅=128; all four are fixed in those bases.
- **Literal Gaussian/Farey bridge:** [the old Armstrong, Farey, and tournament-switch session](https://github.com/eliottcassidy2000/math/commit/445ab57eb84b820699ab9d70bfacb432b61546f6) gives the two-digit equation a(b−a)=c(c−1) and count τ(b²+1)−2. This is exactly the mechanism behind the final column. The prime 17 is a two-digit fixed point in base 13. The archival [13–293 Pell splice](https://github.com/eliottcassidy2000/math/commit/7f44f31319a6a665aabd7352a5d2e5fc6d8ecd78) has 293=17²+2² and 293=21·13+20. Used as a base, 293 gives 293²+1=2·5²·17·101, adjoining a parity factor to the older p²qr chart and yielding 22 valid two-digit points. The Pell equation does not predict Winter's count.
- **Shared integers, different predicates:** 5 is the cycle size of the degree-two diameter-two Moore graph; 11 reappears in the [level-11 area-ratio archive](https://github.com/eliottcassidy2000/math/commit/3b75ff0060317a0aa43720bb223095e7388345d3); 30 is the wheel 2·3·5; 59 is the Collatz-27 dyadic first-descent certificate depth (not a number of ordinary steps); 62 is the order of the [Erdős #600 large-fiber page lift](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-erdos600-order62-large-fibers-two-singletons-exact-617.md); 58 and 87 share the factor 29 (as does the mixed-convention 203); 88 is 8·11 and also the retained positive decimal count, not a cutoff; 134 and 201 share the factor 67 but mark different things in the [actual-prime retirement](https://github.com/eliottcassidy2000/math/commit/8b71db5036e88ab6fb101ad2ecd0bb5002e9f9e2) and [Moore crown-boundary](https://github.com/eliottcassidy2000/math/commit/db4ac013b36d616446d5b608da89b3969e9d4226) research; 103 and the factor 101 of 202 are the [mixed wheel-collision](https://github.com/eliottcassidy2000/math/commit/a8d7f77fabcdf3198926a62c142944db76124bbf) primes. None of these shared numbers counts prime pairs.
- All 93 observed multidigit gap-one pairs are terminal 0→1 switches, as in the archival carry proof; not a single multidigit gap-two pair occurs in the published bases. The next lemma applies to all bases, though it need not exclude composite gap-two pairs in all bases.

## An exact carry obstruction in every base

Suppose two same-length fixed points x and x+2 have k≥2 digits in base b. If b=2, no multidigit fixed point exists: its value is at least 2^(k−1) while its power sum is at most k, with k=2 impossible by digit inspection and k≥3 strictly impossible. For b≥3, if the units digit does not carry, it contributes an increase (d+2)^k−d^k≥2^k>2, impossible. Otherwise the units digit d is b−2 or b−1, and after the carry becomes d'=0 or 1. One higher digit a≤b−2 increments and, if the carry travels past any intervening maximal digit, at least one (b−1)^k term is lost. Since the increment (a+1)^k−a^k is less than (b−1)^k and the units contribution strictly decreases, a propagated carry is impossible. With the first (units-only) carry and d=b−1, the power-sum change is at most (b−1)^k−(b−2)^k + 1−(b−1)^k ≤0. Thus d=b−2, d'=0, and any such pair satisfies
```
(a+1)^k − a^k = (b−2)^k + 2,        x+2 ≡ 0 (mod b).
```
The two endpoints cannot both be prime. At a length boundary x+2 is b^k or b^k+1, for k≥1. The former is never fixed (its power sum is 1), and the latter can be fixed only if b^k+1=2, impossible. This proves no twin-prime pair of fixed points if either endpoint is multidigit. It extends the earlier **even-base** result to an all-base obstruction for **prime** pairs. A supplementary odd-k exclusion: since d^k≡d mod 3 for odd k, the displayed one-carry equation forces b≡1 mod 3.

The two-digit Farey map gives an independent prime diagnostic. With a=su, c=ru, and ru−sv=1 as in the archive, the complementary fixed values are u²(r²+s²) and r²(u²+v²). If both were prime, u=r=1, contradicting sv>0. In particular the *only* two-digit prime values in Winter's bases are 5, 13, 41, 61, 29, 17, 113 (bases 3, 5, 9, 11, 12, 13, 15 respectively). One infinite family of candidates is v=1, base b=2a+1, with one candidate a²+(a+1)²=(b²+1)/2. Infinitude of primes along that quadratic is not proved by the chart. This is a concrete point where exact orbit reconstruction stops and prime-correlation questions begin.

## What transfers to the real prime deficit

The literal transferable mechanism is **retaining marked adjacency and carries through a projection**: a digit multiset determines a power sum but forgets the actual terminal positions, just as separate Goldbach counts forget which prime q is shared. There is a narrow way to make the negative example exact on the real prime data: discarding all narcissistic entries in a growing bank of bases leaves the [sharp-cutoff three-prime estimate](https://github.com/eliottcassidy2000/math/blob/5c6260c0ed73013adf6d47e9a97de2d8b72cbf85/research/ramanujan-hardy-littlewood-sharp-near-diagonal-three-prime-sandwich.md) unchanged at its required scale.

Fix 0<c<1 and erase any position narcissistic in any integer base 2≤b≤B, where B= floor(c log X / log log log X). Call the size of the union U. The length bound b^(k−1)≤k(b−1)^k implies k=O(b log b) with an absolute constant: b k exp(−k/b) is already <1 at k=ceil(4b log b) for b≥2 and decreases thereafter. A histogram gives at most one fixed point, so for a given base there are at most
```
O(b log b) · binomial(O(b log b)+b,b) = exp(b log log b+O(b))
```
candidate fixed points. The binomial bound follows from binomial(n,b) ≤ (en/b)^b. Summing over bases gives U ≤ exp(B log log B+O(B+log B)) ≤ X^(c+o(1)). In the three-prime shell count of (p,p+2,q), where 0<q−p≤H, any single erased position occurs in at most 3H triples, even if primality is ignored. The erasure therefore costs O(HU)=o(XH/log³ X). It costs at most 2U=o(X/log² X) in the twin count itself. Thus neither the exact Armstrong carry obstructions nor all these growing-base exceptions can explain the leading Hardy–Littlewood triangle deficit. They tell us which data a proposed encoding must retain, and exactly which rigid sparse class it can omit. The missing estimate remains the three-prime asymptotic outside that class.

AI-assisted proof and source-table replay.
