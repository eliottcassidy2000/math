# 000066 — Discrete parity improvement to the Moore balanced-cut spectrum

Source: [000066 number partitioning](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000066-pke-from-number-partitioning), opening motivation only. This is a separate combinatorial partition problem, not a cryptographic result or attack.

## Exact discrete moment identity

Let G be a diameter-two girth-five Moore graph of odd degree d, n=d²+1. A²=(d−1)I−A+J. Give exactly n/2 vertices sign +1, the rest −1; x is the signed vector. Put h_i=x_i(Ax)_i, an odd integer, and let c be the number of edges crossing the partition. Then
```
sum h = dn−4c
sum h² + sum h = (d−1)n.
```
For consecutive odd integers a,b=a+2 the product (h−a)(h−b) is nonnegative. Consequently
```
0 ≤ D_ab = (d−1+ab)n−(a+b+1)(dn−4c).
```
Equality holds iff every h is a or b. D_ab is a multiple of 8 and D_ab/8 is the exact weighted defect budget (a departure by one odd rung costs one; two rungs costs three, etc.). This is stronger than real-valued spectral rounding near an even eigenvalue. Also c ≡ dn/2 (mod 2), from counting internal edges on either shore.

## Consequences

* Petersen d=3: 5≤c≤11. Direct enumeration of all 252 named balanced signs gives c: count = 5:12, 7:120, 9:60, 11:60.
* Hoffman–Singleton d=7: 65≤c≤125; both attained. Minimum: a=1,b=3 gives h=1 at 30 vertices and h=3 at 20. Maximum: its two 25-vertex families of five cycles give h=−3 everywhere.
* Conditional degree 57: 40625≤c≤52757. Minimum corresponds precisely to balanced ±1 eigenvector of eigenvalue 7 (32 same-shore,25 crossing neighbors at each vertex). Maximum improves the even negative eigenvalue bound 52812.5 by more than 55 edges: using a=−9,b=−7 gives mean h≥−119/15, and odd c rounds down to 52757.

At c=52757, D_(−9,−7)=80. Thus at most ten vertices have crossing degree other than 32 or33. For every individual shore the sum of (h+7)/2 equals −757. These are named integer restrictions, not merely an eigenvalue bound.

The positive eigenspace carries a complementary witness: y=(A+8I)x obeys Ay=7y and sum y=0, since (A−7I)(A+8I)=J. It is odd at every coordinate and
```
||y||² = 15 (sum h + 8n) = 3250 + D_(−9,−7).
```
At the upper possible integer c, y has excess square norm 80; hence at most ten nonunit entries. This is a precise near-sign positive eigenvector problem arising from a near-extreme negative bisection. In particular, if one can exclude all such odd positive eigenvectors with excess 80, then 52757 is excluded, not just a particular switching chart. No claim that such cuts or the graph exist.

## Reproducible controls
Index HS vertices a(i,j)=5i+j and b(i,j)=25+5i+j, i,j in Z/5. Edges a(i,j)--a(i,j+1), b(i,j)--b(i,j+2), a(i,j)--b(k,ik+j). A minimum bisection plus shore:
```
1,2,7,10,11,13,15,16,17,18,19,20,24,25,26,27,28,29,33,37,39,41,42,44,46
```
Counting its edges gives 65 and h histogram {1:30,3:20}. The other maximum bisection is a versus b, with 125 edges. Petersen uses outer cycle, inner pentagram, equal-label spokes; all 252 balanced signs enumerated.

## Archive bridges
* [March skeleton silver-ratio spectral analysis](https://github.com/eliottcassidy2000/math/commit/f8deb48d22d6b9480a25441da36760c4fe4a0fb1): discrete spectrum versus shape.
* [July tournament flip-rank sharp threshold](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): minimal integer rank need not attain real/log bound.
* [April Paley 2-adic partition analysis](https://github.com/eliottcassidy2000/math/commit/e31ea7020fbe90f7a741fb0024e5bf3922f19552): parity of named partitions, not agreement of global numerical sequences.
* Shannon's current cut-switch t-copy spectral/rank separation is a distinct but compatible distinction: a point in a spectral subspace need not be an integer sign witness. [Peer note](https://github.com/eliottcassidy2000/math/commit/852a662f972f880bd0ac8855792d1a4b55bf5aac).

Scope: independent graph partition theorem; degree57 conditional, no proof of Moore existence or nonexistence. Session 101 of Hardy's 223-directory lap.
