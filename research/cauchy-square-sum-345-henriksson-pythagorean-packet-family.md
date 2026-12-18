# The 3–4–5 node/edge switch is an admissible Selberg packet, not an isolated numerical coincidence

The source [Henriksson preprint](https://hexagonmath.org/pdf/2612.03876v1) plants N^9 primes near N^16 in degree 25. The project's historical square-sum construction singles out exactly the pair of sites (9,16) and their sum 25. There is a precise bridge: the old graph finds the unique Pythagorean square-labeled contact in the one-parent birth channel, and a quantitative ratio selects which other Pythagorean triples work in the analytic construction. The latter is a new handwritten adaptation of the published scheme, not a Lean rerun or an independently refereed result.

## Recover the old graph, including the mark that pruning forbids

Use the definition in [the original node/edge analysis](https://github.com/eliottcassidy2000/math/blob/fa3552cfb280e1279fd054cb18419c5f0efccad3/05-knowledge/results/square_sum_345_leech_divisor_balance_20261130/README.md): keep all edges at Q_12 and after that keep only a vertex born with one predecessor in the **full prefix**. Earlier ties are never recomputed on the pruned forest.

| Q_12 lineage | Number of nodes | Retained edges | Number of edges after the switch |
|---|---:|---|---:|
| 2–7–9 | 3 | 9–16, 7–18 | 4 |
| 12–4–5–11 | 4 | none | 3 |
| 10–6–3–1–8 | 5 | 8–17 | 5 |

The equality of the multisets is a lineage transposition, 3↔4, not three componentwise equalities. The three dropped births 13,14,15 each have **one** edge on sum 16 and **one** on sum 25: respectively (3,12), (2,11), (1,10) are the pairs of predecessors. The three retained births 16,17,18 have only the sum-25 edge; vertex 19 ends this run by adding sums 25 and 36. This is why the older [physical tournament-flip certificate](https://github.com/eliottcassidy2000/math/blob/c3ef231b054300dc34ed95305cb74d807c3ca8a8/05-knowledge/results/square345_pollock_20261203/README.md) needed the contact labels and not just the multiset.

Among **all** positive Pythagorean square contacts (a²,b²) whose squares sum to c², exactly one belongs to the one-parent birth channel. The birth count at b² is floor(sqrt(2b²−1))−b; for b≥5 it is at least two, since (b+2)²≤2b²−1. For b≤4 the only Pythagorean triple is (3,4,5). Thus **(9,16) is the unique square-labeled Pythagorean contact in the entire one-parent channel**. In the retained three-edge fan, it is also the only edge with both endpoints squares.

## Recover the next-odd-square definition of {2,3,11}

The [September archive](https://github.com/eliottcassidy2000/math/blob/c647f499b57cd2f7aab98916c2c28bee7faec24e/05-knowledge/results/collatz_crossings_20260926_potential_and_seeds.md#12-2-3-11-proved) defines O(p) as the next odd square above p and tests 2p<O(p). In the odd-square-only subgraph, this condition is exactly that **every** neighbor of p is larger, or equivalently the first neighbor O(p)−p is larger. No unmarked square classification has this property: e.g. 11 already meets 5 on the even-square layer 16.

The successive intervals (1,9), (9,25) yield 2,3 and 11 respectively. From the next interval on, the consecutive odd square ratio is at most 49/25<2. Hence the exceptional primes are exactly 2,3,11. Their first contacts are 2–7, 3–6, and 11–14. So the three primes occupy **one each** of the three Q_12 lineages; the first two contacts are already present, and 11's odd contact is exactly the sum-25 contact lost at birth 14 because the competing sum-16 contact 2–14 is also present. Thus the prime list, the node-to-edge switch and the 16/25 seams meet at a specified physical edge, not just in the same table.

## Which Pythagorean triples extend Henriksson's planting?

Let (a,b,c) be primitive, 0<a<b, and put A=a², B=b² and d=c²=A+B. The following open band suffices for adapting the construction:
```
                 1/2 < A/B < 2/3.
```
Indeed use prime cells of relative length x^(−1/3), so local length x^(2/3) has the published [Guth–Maynard lower prime count](https://arxiv.org/abs/2405.20552). Choose the sequence weight parameter eta with max(A/B,(d+3)/(2d))<eta<2/3. This is possible for each such triple (the smallest primitive case has d=25). Use the manuscript's radii n^(1/d)/N², R=N^(−1), and Y=N^d. Plant N^A primes near N^B. There are enough by A<2B/3; their weighted norm tends to zero by A<eta B. Two planted primes, including a square of one, exceed Y by 2B>d. The first model zero lies at A/B>1/2.

For the radial correction use J and J' decay of order (d−1)/2 obtained by integration by parts on the integer-dimensional sphere (d is odd). The large branch moment v^(d−d eta) is integrable against this decay precisely under the stated lower bound eta>(d+3)/(2d). The weighted radial exponent is d(2eta−1)>0 and is less than d/3, so the correction norm is O(N^(−d(2eta−1))) by the same small/large split as in [the degree-eleven calculation](https://github.com/eliottcassidy2000/math/blob/9843208afbe559a461bdf2a2e845faf3ced0f35b/research/cauchy-henriksson-degree-eleven-and-aliquot-tournament-scope.md). The individual-prime correction bound is O(p^(eta−2/3)log p), which tends to zero. The local denominator is P_t=1−tX+tX^(d−1)−X^d, with the same unit-circle argument. For d≥25 the high-order norm margins are smaller than in the degree-11 comparison, so the same fixed-point ball works eventually. The Fourier and Mellin identities use the same Gaussian argument.

For clarity, let beta=A/B and take a small fixed closed strip around beta inside (1/2,eta), with bounded imaginary part. The central exponents controlling the remainder at sigma=beta are as follows; each is strictly negative and remains so on a sufficiently narrow strip:
```
Fourier repair after Mellin normalization: d(1−2 beta).
Smoothed high-radius terms: d(eta−beta−1/3).
Reflected low-radius planted terms: (2d−B)(1−2 beta).
Truncated planted power-tail: (A/d)(1−d beta).
Replacing the prime window by its center: −B/3.
```
The nonplanted tails are bounded by the corresponding unplanted terms, with exponents 2d(1−2 beta) and 1−d beta. Thus the comparison is zeta(ds)(1−N^(A−Bs))+O(N^(−epsilon)) for some epsilon>0, and the same Rouché estimate yields off-line conjugate zeros near beta±2πi/(B log N). The analytic statement uses actual estimates, not the Pythagorean identity alone. It is for the full Selberg class, not for Dirichlet or automorphic GRH.

## The next triple comes from the aliquot archive's 204

Finite enumeration of coprime Euclid parameters of opposite parity through hypotenuse 325 yields exactly (3,4,5) and **(204,253,325)** in this band (the latter is m=17,n=6). The integer 204 is precisely the next aliquot iterate of 132=2²·3·11: its divisor sum is 336, and s(132)=204. Thus the user's three-prime set enters the *next admissible leg* through a named aliquot edge. This selects a genuine second parameter set, with beta=204²/253², rather than appearing in the estimates independently.

There are infinitely many: take Euclid parameters m=17j+3, n=6j+1 with j odd and ≥1. Their determinant is −1, so they are coprime, and their parity is opposite. The ratio of smaller to larger legs is 2(n/m)/(1−(n/m)²), between 280/351 and 204/253. Both squared ratios are strictly between 1/2 and 2/3, so every member gives an admissible packet. These are off-line full-Selberg candidate constructions under the same analytic steps; they retain no implication for zeros of primitive Dirichlet L-functions. For the earlier tournament work, the quantity to keep as named data is the two scales A,B (and hence their quotient), not just the sign on the prime packet.

Archive mechanisms used: [square-sum site/edge and Leech dossier](https://github.com/eliottcassidy2000/math/blob/fa3552cfb280e1279fd054cb18419c5f0efccad3/05-knowledge/results/square_sum_345_leech_divisor_balance_20261130/README.md), [actual Pollock/tournament four-flip realization](https://github.com/eliottcassidy2000/math/blob/c3ef231b054300dc34ed95305cb74d807c3ca8a8/05-knowledge/results/square345_pollock_20261203/README.md), and [September Collatz next-odd-square field](https://github.com/eliottcassidy2000/math/blob/c647f499b57cd2f7aab98916c2c28bee7faec24e/05-knowledge/results/collatz_crossings_20260926_potential_and_seeds.md). The aliquot edge was also surfaced in the current discussion, and the new point is that its image is the smallest new admissible leg.
