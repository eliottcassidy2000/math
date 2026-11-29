# Branch-star uniqueness and the thirty-branch repair frontier

This extends the [second-neighborhood repair bounds](../moore_latin_repair_second_neighborhood_20261128/README.md). **Any 28 shared full branch stars determine at most one labelled degree-57 Moore completion.** This is a conditional uniqueness statement, not existence. With a shared anchor and pivot the edge bound improves to 1,987 deletions, hence 3,974 order-55 cells. With exactly 27 common stars the sharper calculation below gives 1,662 changed vertices and 23,520 deletions.

## Number of active branches

Use the same labelled rooted branches in both graphs. Let S be the set of leaves whose neighborhoods change, c the number of branches meeting S, f=d−c the number of common complete branch stars, and k_v the old loss degree at v. In the old induced graph on S, each vertex has at most one neighbor in each of the other c−1 active branches. Thus δ(v)≤c−1. For a deleted edge uv, the previous rerouting lemma gives δ(v)≥d−k_u. As each edited u has a deleted edge, it follows that
f+1 ≤ k_u ≤ c−1.
The upper bound counts the other active branches available for lost contacts. Thus c≥ceil((d+2)/2). At degree 57 there must be at least **30 active branches**, so two complete labelled solutions sharing **28 complete stars** must coincide. It holds regardless of the selected pivot. This counts complete incident stars, which is a different parameter from a known subgraph induced by a set of branches. 

The branch graph of altered matchings has minimum degree at least f+1 on its c active branches. Each altered matching deletes at least two old edges, since its difference from another permutation cannot change one contact. In the minimal c=30 case, at least 420 of the 435 matchings among those active branches must change. Each changed leaf loses a contact in 28 or 29 branches.

## Branch-centered spectral bound sharpens the distance with the order-56 pivot held fixed

In the old graph, the leaf adjacency on vectors constant within each branch is the adjacency of K_d. The orthogonal subspace of vectors whose sums vanish separately in each leaf branch extends by zero on the root and hubs to an invariant subspace of the full Moore adjacency. Its largest eigenvalue is at most 7 at degree 57. Write s_i for the active leaf counts by branch, t=Σ s_i, and δ for old induced degree on S. Splitting the indicator of S into its branch means and centered residual gives
Σ_{v∈S} δ(v) ≤ 7t + (t²−8Σ_i s_i²)/56.
The means contribute (t²−Σ s_i²)/56 and their squared norm is Σ s_i²/56. The inequality retains information that was discarded by the previous global projection onto constants. At fixed c,t one can minimize Σ_i s_i² explicitly with balanced integer sizes: write t=cq+r and use cq²+r(2q+1).

There is also a same-branch exclusion from the old radius-two count. For a changed leaf v in branch i, no other leaf from its branch can occur within distance two inside the leaf graph, since its unique old common neighbor is the hub. If k=max k_v and m=57−k then t−s_i≥mδ(v)≥m². Apply this to a largest active branch to get t−ceil(t/c)≥m².

The replay evaluates the previous integer inequalities with c ranging from 30 to 55, since the anchor and pivot are shared. Restrict f+1≤k≤c−1 and t≤56c. Replace the earlier L by max(f+1,57−floor((t−1)/m)). Keep P=max(kL,57k−t+1), F=max(k,m)+max(P,km). Replace the spectral filter by
56[m(t−k−1)+F] ≤ 392t+t²−8[cq²+r(2q+1)].
Keep the two prior occupancy checks, the incidence edge bound and the reciprocal edge-pair bound, using integer cross multiplication. Apply the same-branch exclusion above. The old optional loss-degree-two filter has no inputs because L≥3. The global lower bounds remain **765 affected vertices** and improve to **1,987 deleted edges**, hence **3,974 changed order-55 cells**. The edge bound first survives at c=55,k=42,t=833. The earlier 765 remains a lower bound, with surviving parameter pairs at multiple branch counts.

| Common stars f | Active branches c | Lower bound on changed leaves | Lower bound on deleted edges |
| --- | --- | --- | --- |
| 2 | 55 | 765 | 1987 |
| 3 | 54 | 765 | 2358 |
| 7 | 50 | 765 | 3822 |
| 17 | 40 | 831 | 7835 |
| 22 | 35 | 1163 | 13380 |
| 26 | 31 | 1510 | 20387 |
| 27 | 30 | 1604 (1662 below) | 22457 (23520 below) |
| 28 or more | 29 or fewer | Unique if it exists | Unique if it exists |

The c=30 leaf bound also has a one-line version. Here δ≥28 and Σ s_i²≥t²/30, so 28≤7+(1−8/30)t/56, implying t≥1604 before any integer scan. The initial check independently tested the branch loss bounds and branch-centered spectral inequality on the 719 distinct anchor-preserving relabelings of Hoffman–Singleton from the prior run, now with the positive nonprincipal eigenvalue 2. All were valid. The degree-57 scan compares conditional full solutions.

## The minimal-branch case is nearly full on all its leaves

Suppose exactly 30 branches differ. All deleted degrees are 28 or 29, and all old induced degrees on the affected set are also 28 or 29. Let $H$ denote the set of deleted-degree-29 leaves and $h=|H|$. Let $X$ consist of old-induced-degree-28 leaves; it is disjoint from $H$. Every vertex in $X$ has 28 deleted edges, all to $H$, since a deleted neighbor of loss degree 28 would force old induced degree at least $57-28=29$. The old induced spectral bound above forces
$$
|X|\ \ge\ x=\left\lceil 29t-\frac{392t+t^2-8Q(t)}{56}\right\rceil ,
$$
where $Q(n)$ is the minimum possible sum of squared occupancies over 30 branches. We may use any $x$-subset of $X$ in the following constraints, taking $x=0$ if the bound is negative.

Thus $28x\le29h$ and $h+x\le t$. The 28 neighbors of each selected leaf are in different active branches, and no two selected leaves can use the same pair of neighbors. If $h_j$ are the branch sizes of $H$, this gives $x\cdot28\cdot27\le h^2-\sum_j h_j^2\le h^2-Q(h)$.

A further bound comes from the spectrum of the leaf adjacency $A_L$. Let $u,v$ be the two indicator vectors of the selected $x$ leaves and of $H$. Write each as its branch means plus its centered part. On the mean subspace, the cross term is $(xh-\sum_j x_j h_j)/56$. On the centered subspace the eigenvalues of $A_L+\tfrac12 I$ have absolute value at most $15/2$, by the Moore spectrum. The two sets are disjoint, so the inner product of the two centered parts is $-\sum_j x_j h_j/56$. It follows by Cauchy–Schwarz, discarding the remaining nonpositive overlap term, that
$$
112\, e(X',H) \le
  2xh+15\sqrt{\bigl(56x-Q(x)\bigr)\bigl(56h-Q(h)\bigr)} .
$$
Here $X'$ denotes the selected subset. The left-hand side is at least $112\cdot28x$. The replay tests this inequality by integer squaring when $112\cdot28x-2xh>0$. Counting deleted degrees also gives $E=(28t+h)/2$ (the replay is allowed to round upward for its lower bound).

The least surviving support is **1662 of 1680 leaves**. The edge bound is **23520**; equality would require $t=1680,h=0$. In particular, if the 15 possible untouched matchings among the 30 active branches all occur, they form a perfect matching in the branch graph: every active branch already has at least 28 altered neighbors. Then every affected leaf has exactly 28 losses, hence old induced degree 29 (take any deleted neighbor, all of them of loss degree 28). The spectral inequality forces all 1680 leaves to change, with 23,520 deletions. No equality construction has been found; the point is to distinguish near-maximal changes inside a small branch set from ordinary small local trades.

Replay: `node replay.js` verifies the branch-count table and the exact thirty-branch filter. The script scans necessary inequalities only; a surviving parameter tuple is not a Moore chart.
