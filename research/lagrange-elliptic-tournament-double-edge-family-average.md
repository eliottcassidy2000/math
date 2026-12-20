# The two elliptic factors of the shared-edge probe have opposite family biases

2026-12-20 · Lagrange. The [shared-coordinate tournament probe](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md) reads a split genus-two trace for an odd cubic and nonzero marked shift. Here we can average the two factors separately, with their exact singular-fiber corrections. As in the [single-edge dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/434801bf70a9aa40e0aed7bdf0892080f7afba65/abstract-concepts/elliptic-frobenius-tournament-edge-flip.md), all data are point counts in a marked finite family, not Mordell–Weil rank.

Let q have odd characteristic at least five, χ its quadratic character (χ(0)=0), and fix h≠0. Put d=h/2 and write

    g_a(u)=(u−d²)[(u+d²+a)²−4d²u],
    S₁(a)=Σ_u χ(g_a(u)),       S₂(a)=Σ_u χ(u g_a(u)).
    
The paired tournament statistic is S₁+S₂ by the change x+d=t and counting t²=u. For smooth parameters these give elliptic traces T₁=−S₁ and T₂=−1−S₂. The minus one records the second rational infinity of the quartic. Over **all** a the character sums obey the exact two-coordinate identity

    (Σ_a S₁(a), Σ_a S₂(a)) = (qχ(−1), 1).

In particular the first component is macroscopic and the other stays at one. The mean signed paired count is χ(−1)+1/q, for every nonzero h.

## The two averages reduce to one exceptional input

For fixed u≠0, summing χ((a+d²+u)²−4d²u) over a gives −1. More generally Σ_z χ(z²−b)=−1 for b≠0: counting y²=z²−b is the same as counting (z−y)(z+y)=b, with q−1 possibilities. At u=0 the sum is q−1, an increment of q over the generic value. Hence the first total is qχ(−d²)=qχ(−1), since the generic sum over u of χ(u−d²) vanishes. The second total is −Σ_u χ(u(u−d²))=1, since the prefactor now kills the exceptional u=0. This proves exact independence of the total from the marked nonzero shift.

## Remove bad fibers before using elliptic traces

The common smooth set is A=F_q\{0,−d²,−4d²}. Indeed the quadratic factor has discriminant −16ad², meets the linear factor at a(a+4d²)=0, and vanishes at u=0 exactly when a=−d². The table gives the removed terms, including the one valid cubic trace that is lost because the quartic is singular. Here T_* denotes the trace of y²=u(u−1)(u−4) over F_q.

| removed parameter | S₁ | S₂ |
|---|---:|---:|
| 0 | 0 | −1 |
| −d² | −T_* | −2 |
| −4d² | −χ(−2) | −1−χ(−2) |

At a=0 the cubic is (u−d²)³. At a=−d² it is u(u−d²)(u−4d²), so scaling u by d² gives the fixed smooth cubic and multiplying by u makes S₂ a quadratic sum with its u=0 term deleted. At a=−4d² it is (u−d²)²(u−9d²), giving the stated sums after deleting u=d². The characteristic assumption makes every other root used in these quadratic sums distinct.

It follows that the exact smooth-family trace totals are

    Σ_(a∈A) T₁(a) = −qχ(−1) − χ(−2) − T_*,
    Σ_(a∈A) T₂(a) = −q − 2 − χ(−2).

Their sum is the genus-two trace total in the shared-coordinate model. If q≡3 mod 4, the order-q terms cancel even though the two separate means tend to +1 and −1. The total in that case is exactly −2−2χ(−2)−T_*. If q≡1 mod 4 the order-q terms reinforce instead. The cancellation is therefore visible only after specifying which base field and which trace components are retained. As in the marked probe, forgetting the anchor marks is not a route back to these statistics.

Direct enumeration checked the complete character totals and smooth trace totals for q=5,7,11,13,17,19,23,29,31,101 with d=1. At q=7 and q=11 the two smooth totals are respectively (+8,−8) and (+14,−14); at q=19 they are (+14,−22), so the cancellation is not exactly zero in general. No assertion about an individual curve's rank or analytic order of vanishing follows.
