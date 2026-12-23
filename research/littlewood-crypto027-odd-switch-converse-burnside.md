# 027: Odd canonical tournament Burnside and twisted-converse census

Scope: [000027-ekex-against-memory-attackers](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000027-ekex-against-memory-attackers) is cryptographic; manifest only inspected. Independent finite tournament combinatorics extending [026](https://github.com/eliottcassidy2000/math/commit/169a9a341b3546e1a45fc1b22ba6e09190eb8752).

Let n be odd. A(n) counts unlabeled cut-switch classes, equivalently canonical tournaments of uniform outdegree parity (n-1)/2. B(n) counts those equal to their converse up to relabeling. For a partition lambda of n with k parts l_i, put
O(lambda)=sum floor(l_i/2)+sum_{i<j} gcd(l_i,l_j).
Z(lambda)=product_j j^{m_j} m_j!.

Then
A(n)=sum_{lambda: all parts odd} 2^{O(lambda)-k+1}/Z(lambda).
B(n)=sum_{lambda: exactly one 1, all other parts 2 mod4} 2^{O(lambda)-k+1}/Z(lambda).

## Proof
O is the number of permutation orbits of undirected edges. Ordinary automorphisms of tournaments have odd order, so only odd cycle lengths contribute. Each edge orbit gives one orientation bit (no endpoint inversion after a full orbit). Parity is constant on vertex cycles. For each two distinct odd vertex cycles, flipping a single edge orbit between them toggles both cycle parity bits: each vertex sees respectively l_j/gcd(l_i,l_j) and l_i/gcd(l_i,l_j) incident edges, both odd. Thus the parity changes span exactly the even-sum space on the k cycles. Uniform canonical parity is compatible with the prescribed total, so exactly 2^{O-k+1} assignments remain. Burnside gives the first formula.

For a converse-permutation pi, pi^2 is an ordinary automorphism, hence has odd order. Every even cycle therefore has length 2 mod4. There can be only one odd-cycle vertex altogether: raising pi to a sufficiently large odd multiple fixes all odd-cycle vertices but remains an anti-automorphism, which cannot fix two vertices. Odd n forces exactly one fixed point. Conversely for this cycle type each edge orbit has consistent orientations with reversal on each step: between different cycles the orbit length is even, within each even cycle the antipodal orbit has odd length and returns with endpoints swapped, all other orbits even. Thus O free bits. The fixed point necessarily has outdegree (n-1)/2, and the parity on each other vertex cycle is constant. Flipping the single antipodal edge orbit toggles that cycle's parity alone, so the k-1 canonical constraints are independent. This proves the fixed-point count. Twisted Burnside (the number of permutation-orbits fixed by a commuting involution equals the average of its composed fixed-point counts) yields B.

## Exact census computed by integer partition sums

| n | A | B |
|---|---:|---:|
| 1 | 1 | 1 |
| 3 | 1 | 1 |
| 5 | 2 | 2 |
| 7 | 12 | 12 |
| 9 | 792 | 176 |
| 11 | 886288 | 8784 |
| 13 | 11856006240 | 1492288 |
| 15 | 1893448825054528 | 872687552 |
| 17 | 3737086626658278741376 | 1787154671104 |
| 19 | 93863103860384959101157737728 | 13013584213369088 |

The transition at n=9 is the first non-self-converse pair in this canonical subfamily. At n=5 all 64 labeled classes reduce to just two canonical isomorphism classes; n=7 has twelve all self-converse, n=9 has 308 converse pairs. These are not the full A000568 sequence or the ordinary metagraph tiling-fibre census. The proof uses marked parity and cycle partitions rather than enumeration of 2^{C(n,2)} boards.

## Dictionary
The old 3->5 self/paired-converse theme, the 4/8/64 metagraph staircase, and the automorphism-tower centerless odd-order restriction meet in a single cycle-index test. Fermat's folded odd-cycle divisor polynomials motivate the gcd term (it is the actual size of the orbit-component index for two rotating vertex cycles). The named orbit structure, rather than the number of vertex cycles, matters. This is not a proof of an automorphism tower termination conjecture.
