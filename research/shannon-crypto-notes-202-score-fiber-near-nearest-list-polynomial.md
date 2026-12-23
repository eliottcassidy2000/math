# Exact near-nearest list polynomials on complete-graph score fibers

Circular pass 31/223. [Source 202](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000202-random-codes-optimal-list-decoding): read intro, agreement-pattern idea, flag partitions and one-position potential. Here the list is not random; it is the fixed-score tournament fiber, with an exact small-excess combinatorial census. No decoding algorithm or general coding bound is claimed.

Take any binary edge word y and target score-parity fiber C. Let S be the discrepancy of their incidence boundaries; |S|=2k. The distance from y to C is exactly k, since correcting the boundary means choosing a graph with odd-degree vertex set S, and every such graph has ≥k edges. At equality it is a perfect matching of S. Thus the number of nearest points is A_k=(2k−1)!!, with the empty matching counted as1.

The EXACT first excess shell is
```
A_(k+1)/A_k = k(n−2k) + 2k(k−1)/3.
```
Proof: total degree exceeds the minimum 2k by2. Either a single even vertex has degree2, giving a path with two S leaves and the rest matched, or a single odd vertex has degree3, giving a three-star on four S sites and the rest matched. The former count is (n−2k) C(2k,2)(2k−3)!!, and the latter 2k C(2k−1,3)(2k−5)!!, interpreted as zero when insufficient vertices. Dividing gives the displayed polynomial. Verified all boundary and weight counters through n6.

## Every fixed excess r
Remove each isolated one-edge component from any correction graph of k+r edges. The remaining active core has h even-numbered odd-degree vertices (h even, all from S), b positive even-degree vertices (from its complement), no isolated vertices or isolated edges, and h/2+r edges. Let c_(r,h,b) count such simple graphs on h+b named vertices with the first h designated odd. These are a FINITE catalog for fixed r. Then
```
A_(k+r)/A_k = Σ_(h,b) c_(r,h,b)· 2^(h/2)(k)_(h/2)/h! · C(n−2k,b).
```
Indeed choose h from S and b outside, put one named core there, and match the unused odd sites. Dividing by (2k−1)!! gives the falling factorial ratio 2^(h/2)(k)_(h/2)/h!. This proves an exact polynomial in k and n−2k for each fixed r, including endpoints via vanishing falling factorials.

Degree bound: mark a odd vertices of degree≥3 and all b positive even vertices as exceptional. Each consumes at least 2 of the total excess 2r, so a+b≤r. The sum of their degrees is at most a+2r; every nonexceptional core vertex has degree1 and is adjacent to an exceptional vertex (otherwise it forms an isolated edge). So h−a≤a+2r, and h/2+b≤a+b+r≤2r. Every term therefore has total degree ≤2r. Equality forces all exceptions have minimal excess2 and no edges between exceptional vertices, hence the core consists EXACTLY of r disjoint atoms, each a two-edge path centered outside S or three-edge star centered in S. Lower-degree terms are genuinely new interactions; leading polynomial is just
```
[(n−2k)k+(2/3)k²]^r/r!.
```
One way to count it is to multiply the r one-atom leading weights, then divide by r! for order; collisions of atom names remove at least one free vertex and contribute only lower degree. Equivalently use the exact core formula and multinomial allocation. 

For k/n→α in (0,1/2], this implies
```
A_(k+r)/A_k ∼ n^(2r)·(α−4α²/3)^r/r!.
```
For fixed positive r the cumulative list inside radius k+r has the same leading scale as its last shell. The exact nearest list can already be factorial when many vertex parities disagree. This contrasts with the source's low-list random code since the score code has growing rate and distance three.

Archive:
- [cyclotomic-stacked-saturation-central-phase.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-stacked-saturation-central-phase.md)
- [catalan-signed-bridge-prime-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-signed-bridge-prime-budget.md)
- [balanced-repunit-even-block-saddle-order.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-repunit-even-block-saddle-order.md)
Stacked saturation: price the base matching before the longer stages of defect; only r exceptional heads carry extra complexity. Signed bridge prime count: an equality of two odd vertices is a NAMED edge, while an internal even site is a different active shape, so the first shell splits into two independent tariffs. Row parity delayed correction: cancel the large baseline matching count exactly before estimating the first excess. Peer [pair-collision direction multiplicities](https://github.com/eliottcassidy2000/math/commit/87caa5abbe16883fa5adefff4fd092e00e78e62) similarly separates named coincidence structure from list size; here distinct active components provide an exact finite-core expansion.
