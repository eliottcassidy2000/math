# Pure Petersen merger supports at 311 and 312 wraps

**Proved.** On infinitely many banks of actual distance-12 mergers, a common square supplies every Petersen edge as a single exact support at wrap cap **311** on the plus rail and **312** on the minus rail, improving the explicit 18,432-wrap upper bound of [Heraclitus](https://github.com/eliottcassidy2000/math/blob/e99c8c0dac1999de330e54d0f0578df6b53874be/research/heraclitus_collatz_petersen_explicit_bounded_wrap_product_banks_20261216.md). Two products per edge remove the baseline at the same cap (previously 55,296). The one-cell version realizes flip supports, not necessarily a common raw parity baseline. The [literal pure-edge exclusion through 34](https://github.com/eliottcassidy2000/math/blob/2881092391c139e2660000452e1b6cc0bcf1f6/research/collatz-full-petersen-exclusion-through-34.md) still leaves a gap.

## Move the shift inside the merger interval

On plus take consecutive coefficients a=297,…,306 and d(a)=a−297. On minus take a=298,…,307 and d(a)=309−a. Let M=UV with U=1 mod 1536 and V congruent to +1 on plus or −1 on minus. Set m(a)=aM−d(a). The smaller orders are 297 or 1227 mod 1536, respectively, so belong to the [actual named merger progressions](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md) once large. Crucially 0≤d(a)<12.

For endpoints with coefficients b,c, use P=bcM. At scale b the smaller quotient is c and the larger is c−1: P lies in [c m(b),c(m(b)+12)). The same holds at c. At another scale a the limiting quotient bc/a is not an integer, since its residue numerator is (b−a)(c−a), nonzero with absolute value at most 81<a. Consequently both floors agree there for sufficiently large M. As both orders are odd, a one-unit quotient change is exactly a parity change of the actual cell. This gives all 45 pure two-scale supports before the graph is used. Their products are distinct, since equal products for distinct unordered pairs would make a third a divide bc.

## Use two differently sized sides of the square

Index the outer cycle by 0,…,4, the inner star by 5,…,9, with spokes i to i+5. The set {2,4,5,6} is independent. Assign the largest four coefficients to it, so the smaller coefficient on every edge is at most a_5 (zero-based indices a_0,…,a_9). Factor each P as (bU,cV) with b>c. Take U=1536 a_5 T+1 and V=1536 a_9 T+h with h=1 or 1535 as needed. In particular V/U→a_9/a_5>1.

Also use the second product P'=bc(U+1)(V−1) at (b(U+1),c(V−1)). It is P+bc(V−U−1). This positive difference tends to infinity but is o(M), so at a selected scale a the quotient of P' is the same on both orders and is the quotient of P on the smaller order. Outside the edge, all four quotients agree by the nonintegral limiting quotient. XOR the parity reports of P and P' after removing their known product parities. The result is identically zero on every smaller table, and the incidence bit on each larger table. Distinct edges have distinct limiting product slopes; each paired product is strictly larger than its first. Thus all 30 cells really are distinct and a single product fault contaminates at most one derived edge receipt.

Everything fits within R=max(a_9(U+1),a_5 V), with valid coordinates for all sufficiently large T. We have
```
R²/min m(a) → a_9 a_5 / a_0.
Plus:  306·302/297 = 311.1515… .
Minus: 307·303/298 = 312.1510… .
```
These give strict caps P<(W+1)min m(a) for all square products. The proof does not bound the optimal *single-cell* calibrated cap, nor claim these constructions are optimal as pure supports. It uses the same Petersen perfect-match geometry, but the cost reduction comes from near-consecutive coefficients and a within-merger shift, not from changing what is counted as a report.
