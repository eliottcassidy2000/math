# All-scale literal merger class votes with linear wraps

**Proved on either signed rail.** With G hidden distance-12 merger scales chosen by the construction below, three distinct literal cells correct one wrong report; five correct two. The cells occupy an aperture just two or four beyond a single square, and all queried products use at most W ≤ 768G+700 wraps. Both report counts are optimal. For a single all-scale class bit at bounded wrap cap, W ≥ 2G−1 at large minimum order, so the linear dependence is optimal in order. Unlike a Petersen bank, this bank only decides the class and does not identify the hidden scale.

The [arbitrary query-matrix construction](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8a806fd1023525cc/research/collatz-literal-merger-products-realize-finite-query-matrices.md) uses a large CRT modulus. Here the global class-only row can be physically repeated in a small near-square strip without that wrap cost. The [actual merger progression](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md) is m≡297 or 1227 mod 1536, with companion m+12. All histories and their equal-time merger endpoints are inherited from that progression.

## Common square construction

Choose G distinct positive k_i from the indicated residue classes mod 768, with the indicated d_i:

| rail residue r | k_i class | d_i | (r+d_i)/2 |
|---|---:|---:|---:|
| 297 | 295 | 5 | 151 |
| 297 | 701 | 1 | 149 |
| 1227 | 67 | 11 | 619 |
| 1227 | 473 | 7 | 617 |

In every row k_i (r+d_i)/2 = 1 mod 768. Taking the first G terms of the two progressions for a rail gives j_i=2k_i≤W≤768G+700. Every k_i is a unit modulo 768. Let K be their product, take arbitrarily large Z with KZ≡1 mod 768, and put A=2KZ. Then
```
j_i=2k_i,
m_i=A²/j_i−d_i,
m_i ≡ 2 k_i^(−1) − d_i ≡ r mod 1536.
```
Divisibility by j_i is exact. For large A the m_i are positive, pairwise distinct, and in the actual merger progression. Beginning farther up the progressions makes all k_i arbitrarily close in relative ratio if desired; this changes the linear constant for the wrap cap but not the construction.

For a=0,1,2,3,4, use the literal cell (A−a,A+a) with product P_a=A²−a². At every scale:
```
P_a−j_i m_i = j_i d_i−a² ≥0,
P_a−j_i(m_i+12)=j_i(d_i−12)−a² <0.
```
For large A these imply the floor quotients in the smaller and larger tables are exactly j_i and j_i−1 respectively. Both moduli are odd. XOR the raw reported parity with the known parity of P_a: the result is zero on every smaller order and one on every larger order. A majority of the first three, or all five, corrects the corresponding fault budget. Distinct a yield distinct products (not just transposes), so this covers one or two independent whole-product faults. All coordinates are valid in all tables for large A, and the full square of radius A+4 also stays below wrap W+1 for large A.

## Lower bounds in the stated models

Any binary decision between a particular opposite-class pair needs at least 2e+1 worst-case queries to correct e errors even with adaptive no-reread queries: along a common transcript, answer a differing query in favor of whichever input has already spent more lies, keeping the two lie counts at most e for 2e steps. Respond truthfully to equal queries. Thus the three/five numbers are sharp.

For one all-scale class vote, at large order and fixed cap each pair's floor quotients differ by at most one; a vote requires every scale to be inside one of its wrap strips. Two distinct scales cannot use the same wrap j because their smaller orders differ by at least 1536 while each strip has width 12j. On the smaller orders the raw parity must be constant, so all these j have the same parity. Thus G distinct slots of one parity require W≥2G−1 (or 2G if that parity is even). This is a lower bound for a direct all-scale vote, not for all possible class decoders.

No claim about the least crop of a given fixed bank or an infinite Collatz trajectory is made.
