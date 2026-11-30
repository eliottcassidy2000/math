# Erdős 23: the sharp five-cut probability floor and a shared-class certificate

November 30, 2026. [Catalog statement](https://conjectures.io/problems/erdos23-erdos-23). This is a restricted theorem about triangle-free graphs with a dense pentagon core.

## 1. A sharp probability floor

For five nonnegative cyclic weights \(w_i\), let \(W=\sum_i w_i\), \(U=\sum_i w_iw_{i+1}\), and \(m=\min_i w_iw_{i+1}\). Then
\[
4U+5m\le W^2.
\]
Cut \(i\) places all consecutive type pairs on opposite sides except \(\{i,i+1\}\). For a full blow-up, its uncut weight is \(w_iw_{i+1}\). Give all five cuts probability \(4/25\) and a minimum-product cut the remaining \(1/5\). The expected uncut weight is at most \(W^2/25\). No larger floor works uniformly: put equal weights on two adjacent classes and zero elsewhere (or take a limit of positive weights).

**Proof.** Rotate a minimum-weight vertex to position zero and subtract its weight \(\alpha\) from all five weights. Let \(u\) be the residual weights, \(S=u_1+u_4\), \(T=u_2+u_3\). Write \(H(v)=(\sum v_i)^2-4\sum v_iv_{i+1}\). Expansion gives
\[
 H(w)=5\alpha^2+2\alpha(S+T)+H(u).
\]
The residual graph is bipartite (a path), so \(H(u)\ge0\). If \(S\le4T\), either edge incident to position zero gives \(m\le\alpha^2+\alpha S/2\) by taking the smaller neighbor. Thus \(5m\le H(w)\). If \(S>4T\), use the edge between positions two and three to get \(m\le\alpha^2+\alpha T+T^2/4\). The residual edge-product sum is at most \(ST+T^2/4\), giving \(H(u)\ge S^2-2ST\ge8T^2\). Since \(5T\le2(S+T)\), this proves the other case.

For a specific weight list the optimal floor is
\[
 \lambda_*=\min\left\{\frac15,\frac{W^2/25-m}{U-5m}\right\}
\]
when \(U>5m\), and \(1/5\) otherwise. Indeed, moving all mass above the imposed floor to a minimum-product cut minimizes the expectation. This is a guarantee for the full blow-up, not a requirement on how to choose the best cut of the actual graph.

## 2. Absorb satellites by charging their shared classes

Let the five core classes have size at least \(a>2\Delta\), and every core vertex miss at most \(\Delta\) neighbors in each adjacent core class. Let \(D\) be the maximum degree on satellites, with no bound on their number. The cut exists if
\[
 \frac{17D}{a}+\frac{59\Delta}{2(a-\Delta)}\le4.
\]
For equal **augmented** type sizes (with the assignment below), the sufficient inequality improves to \(3D/a+11\Delta/[2(a-\Delta)]\le1\). In particular the general criteria allow \(D\le4a/17\) for a complete core, or \(\Delta\le8a/67\) for independent satellites. These hypotheses do not assert that the graph maps to a pentagon.

Call a class heavy for a satellite \(x\) if \(x\) has more than \(\Delta\) contacts there. Two consecutive classes cannot both be heavy: a neighbor in one misses at most \(\Delta\) vertices in the other. Hence choose a type \(i\) for \(x\) whose neighboring pair contains every heavy class. In the augmented full blow-up, let \(L(x,k)=|V_k|-|N(x)\cap V_k|\) for each of the two core classes \(k\) adjacent to the assigned type of \(x\). The missing intended satellite–core edges contribute at least \((4/25)\sum L(x,k)\) in expected savings.

Core-only incompatible edges (same type or distance two) are impossible: their endpoints already share a core neighbor because \(a>2\Delta\). In the five-cut distribution each same-type edge costs 1, and a distance-two edge costs at most \(17/25\) because either of two cuts separates it. For a satellite–core incompatible edge, any shared neighboring core class \(k\) must be light for the satellite: its neighbors there must lie among the core endpoint's at most \(\Delta\) missing neighbors. **This applies to the shared class, not to both intended classes.** In particular a satellite with one heavy and one light class can have a distance-two incompatible edge through its light class.

For each ledger \((x,k)\), charge the distance-two edges through \(k\) to it (at most \(\Delta\) such edges, as the endpoint class is itself incompatible). Split the same-type core charges equally across the two ledgers (at most \(\Delta\) edges, and both ledgers then light). An affected ledger has \(L(x,k)\ge a-\Delta\). The charge is thus at most \(\frac{59\Delta}{50(a-\Delta)}L(x,k)\). For an incompatible satellite–satellite edge \(xy\), the two neighbor sets in any shared class \(k\) are disjoint by triangle-freeness. Thus \(L(x,k)+L(y,k)\ge |V_k|\ge a\). Charge \((17/25)L/a\) to the two endpoints' ledgers for each shared class. One class covers the price of a distance-two edge, and two cover the same-type price since \(2(17/25)>1\). Each ledger is used at most \(D\) times. Combining the two charges gives the stated inequality. For equal augmented sizes, replace \(4/25\) and \(17/25\) by \(1/5\) and \(3/5\).

This replaces the earlier blanket weak-satellite inference, which incorrectly required both intended classes to be light for an incompatible contact. The previous sufficient conditions still imply the new ones: under \(D/a\le1/15,\ \Delta/a\le2/39\), the new left side is at most \(17/15+59/37<4\).

## 3. A local flow test with no degree cap on compatible edges

Fix a type assignment and an admissible distribution \(p_i\) over the cuts. A ledger \((x,k)\) has capacity \(p_i L(x,k)\), where \(i\) indexes the pair consisting of the type of \(x\) and \(k\). Give each incompatible edge a demand equal to its actual uncut probability. A distance-two edge uses the unique shared class, and a same-type edge can use either class. Its eligible ledgers are those at its satellite endpoints in the shared classes.

If the demands can be sent to these ledgers without exceeding capacity, the cut exists. Equivalently, for every subset of ledgers the total demand of edges whose eligible ledgers all lie in the subset must not exceed its total capacity. This is the ordinary max-flow/min-cut condition: source to edges (demands), edges to eligible ledgers (unbounded), ledgers to sink (capacities). Missing core–core and satellite–satellite edges have been left out of the credit, so this is sufficient, not necessary. Compatible satellite degrees do not enter this test at all.

For instance, augment either example below by adding \(r\) satellites of each type, joined to all core sites in the two neighboring classes and joined completely between consecutive new satellite types, with no edges from these new satellites to the old ones. There are no new triangles or incompatible edges. Augmented sizes are still equal; the old ledger certificate still works, but the maximum satellite degree grows at least as \(2r\) with the core fixed.

## 4. Exact replay

Take five classes of 100 with two marked sites apiece. Delete the edges between consecutive marked sites of equal mark. Add 35 satellites of each mark, each adjacent to the five core sites of its mark. Across the two satellite groups join indices \(j,k\) when \((k-j)\bmod 35<D\). Use \(j\bmod5\) as satellite type in both groups. The graph is triangle-free; a transversal of unmarked core sites fixes five colors up to an automorphism of a pentagon, forcing all marked site colors too. A satellite meets all five colors, so a pentagon homomorphism is impossible.

At \(D=21\) the general hypothesis holds, and at \(D=30\) the balanced hypothesis holds. The two 570-vertex graphs have 51,075 and 51,390 edges, and every one of their five cuts leaves 10,579 and 10,726 edges, respectively, below 12,996. Their densities are between the two outer ranges of [Balogh, Clemen and Lidický](https://arxiv.org/abs/2103.14179). The calculation is not a claim that the known literature fails to cover these individual examples by other methods.

Run node verify_shared_classes.js for these graphs, the sharp floor over ordered weight lists of total at most 67, and the two anchored Sidon constructions linked from the README.
