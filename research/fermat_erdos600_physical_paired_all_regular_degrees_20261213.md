# The actual paired chart table gives a sharp bound in every degree

Use the [certified four-center cap-two table](https://github.com/eliottcassidy2000/math/blob/b76f22bbe76ed6382bcebac356a62983490c1186/research/fermat_erdos600_physical_paired_cubic_defect_20261213.md) L=(0,8,11,14,12) in fifths of an edge. On every d-regular shore with normalized mass W mod 5, the exact strongest universal lower bound is
```
floor(d/2) L(2W) + (d mod 2) L(W).
```
For every d and W there is a triangle-free attaining shore. In odd degree at least three, there is one with **no perfect matching**. Previously the same odd expression was [proved assuming a matching](https://github.com/eliottcassidy2000/math/commit/518aaf1e5d20ef322c58075140a4135d4e676b80). For this actual table the extra charge follows instead from matching signatures in the double cover.

## An odd collection cannot use only its cheapest signature

In the [paired ledger](https://github.com/eliottcassidy2000/math/commit/a5cdb02cc5cbb64dca88407912c6aa0affa2acff), there are d rows. Each one has a signature S of labels occurring an odd number of times. Their XOR is empty. Write C_W(S) for the exact formal row cost, namely the total cost of the singletons in S plus twice the cost of the half-residue needed to reach 2W. For W≠0 the cheapest signature is uniquely {2W} and costs L(2W). Directly evaluating the sixteen masks gives:
```
W      1   2   3   4
L(2W) 11  12   8  14
C(∅)  16  22  28  24
next  16  22  23  19
```
Here next is the minimum over all signatures other than {2W}, including the empty signature. Thus if odd d has just one row differing from the cheapest signature it must be empty: all other rows are equal in an even number. If two or more rows differ, they pay at least twice the first gap, which in each column is at least C(∅)−L(2W). At least one row must differ because d is odd. So the sharp combined extra cost in the doubled ledger is C(∅)−L(2W)=2L(W)−L(2W). Divide by two. For even d the independent matching bound already gives the theorem, and W=0 is free. The argument needs not even find, much less price, a matching on the original shore.

## Physical attainment without a shore matching

For even degree take the [known even-degree construction](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2). For odd degree d≥3, take d disjoint lobes as in the odd-degree construction, each made by deleting one vertex from a d-regular bipartite graph without 4-cycles. Pair d−1 exposed neighbors, leaving one port. Join all d ports to one new hub. The graph is triangle-free and d-regular. Each lobe has odd order and just one bridge to the hub, so a perfect matching would need to use all d bridges, which is impossible. On just one lobe place +W on the larger former shore and −W on the smaller, and put zero elsewhere. Exactly (d−1)/2 internal pair edges pay L(2W) and the one bridge pays L(W). Widths lift by the marked model's central-chamber lemma. For d=1 an edge works; degree zero has no loss.

This is a fixed-projection rounding theorem, not an unconstrained asymptotic result for Erdős #600. The useful distinction is that on the *actual* local table, the previous matching-based price is universal even when no such matching exists.
