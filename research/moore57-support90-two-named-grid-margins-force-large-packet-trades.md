# Two named grid margins force a 360-edge trade in the 90-site equality layout

Assume the 90-site equality setup of [the mod-five eigenword bound](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). Fix both named support cycles and both packet incidence matrices N+, N−, with 45 support rows and 90 packet columns each. Each packet is a five-set, and distinct five-sets on one side meet in at most one point, by absence of squares.

Let X be the 90 by 90 adjacency matrix between the two banks of five-packets. The shared grid of two-packets gives the pooled read N+ X N−^T, as in [the joint grid proof](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md). Keep two sharper named margins: for each positive packet, mark the columns in which it has a grid neighbor, and for each negative packet mark its corresponding rows. These are exactly the two missing-support masks J−X N−^T and J−X^T N+^T. Indeed from a positive packet to a negative support point there is one two-step route, either through a negative five-packet or through a grid vertex in that column; there is no direct edge or other intermediary. The same reasoning works on the other side.

**Claim.** Two legal X with the same two named margins are identical or differ by removing at least 180 cross edges and adding at least 180. This does not decide whether any equality layout exists.

## Proof

Let D=X−X' and denote the 0–1 positive and negative parts by P,Q. They are each subgraphs of a square-free graph and have disjoint edges. Every row and column of D is an integer packet trade: the two lists of five-sets cover each support point the same number of times. A nonempty list on either side needs at least five blocks to match the five distinct points of the first block on the opposite list, because any two distinct blocks meet in at most one point. Thus P and Q have minimum degree at least five on the same active rows and columns. Let their sizes be r,c.

Any two column packets that share a support point cannot share a row neighbor in P: this would form a four-cycle through the two column packets, their support point and the row packet. Put m_i for the number of active column packets containing the i-th support point. The number of intersecting column pairs is exactly SUM binom(m_i,2) because two packets meet in at most one point. Since SUM m_i=5c, Cauchy gives at least 5c²/18−5c/2 such pairs. On the other hand each row of P accounts for at least ten distinct disjoint column pairs; no pair can be counted twice because P is square-free. Consequently
```
10r ≤ c(c−1)/2 − (5c²/18 − 5c/2) = 2c²/9 + 2c.
10c ≤ 2r²/9 + 2r.
```
Take the smaller of r,c, and use the corresponding inequality with the larger on the left. The smaller is at least 36. Each of P and Q therefore has at least 180 edges, as claimed.

## Equality is a rank-26 screen

If both trades have 180 edges, both active sides have 36 packets and both sign matrices are 5-regular. The counting inequalities are tight. Every support point is covered by exactly four active packets on either side; every disjoint pair of active packets on a fixed side has exactly one common neighbor in P and exactly one in Q. Thus, writing N for the 45 by 36 active incidence matrix on the column side,
```
P^T P = Q^T Q = 9I + J − N^T N .
```
On the complement of ker N, the maps P,Q agree by the named margin. On ker N both are 3 times an isometry; their images there agree, because their common images on (ker N)^perp agree, and P P^T=Q Q^T by the row-side formula. Put k=dim ker N. Since P,Q have disjoint entries, tr(P^T Q)=0. The common sector contributes 180−9k, and the remaining trace is at least −9k. Hence k≥10.

The Gram N^T N has trace 180, constant eigenvalue 20, and trace of its square 1,440 (36 diagonal entries 5 and 270 intersecting pairs of unit weight each in two orders). The nonconstant spectrum has sum 160 and square sum 1,040. Cauchy therefore forces at least 25 nonconstant nonzero eigenvalues, giving rank N≥26 and k≤10. Both banks have rank exactly 26. Trace equality also forces Q=−P on the corresponding kernel, so D has rank ten and all its nonzero singular values are six. Equivalently D^T D/36 is the orthogonal projector onto ker N, and analogously on the other bank. This is a necessary endpoint test, not a claim the endpoint is attainable.

Archive transfers: [pinned-end seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pinned-end-seams-project-before-pooling.md) keeps two named arms before pooling, [ordered pooled boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) prices a hidden change instead of only its report, and [Fermat tight traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/two-tight-traces-integer-saturation.md) distinguishes a lattice lift from a physical binary trade.
