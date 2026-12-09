# Macroscopic protected paths: the repair depends on ports, not interior order

Extend [bounded-degree repair with prescribed paths](slack_seminar_square_sum_repair_prescribed_paths_20261209.md), the [linear-forest version](slack_seminar_square_sum_protected_linear_forest_repair_20261209.md), and [Gauss's ambient-matching linkage](slack_seminar_square_sum_repair_spanning_linkage_20261209.md). Euler's [sharp unconditional size obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796859242488379) reserves all the neighbors of a vertex as internal block sites. The result here isolates a natural condition that rules out that obstruction and allows far more reserved vertices.

**Theorem.** Fix \(\gamma,K>0\) and a fixed square-sum host subgraph H on \([N]\). A bounded number \(D(\gamma,K)\) of independent uniform perfect matchings repairs it simultaneously for every choice of deleted vertices and vertex-disjoint nontrivial protected paths satisfying:
1. Write W for the unmarked undeleted vertices. Every vertex of W and every endpoint of a protected path has at least \(\gamma\sqrt N\) H-neighbors in W, and W is nonempty.
2. The number k of protected paths is at most \(K N/\log N\).

With probability \(1-\exp(-\Omega_{\gamma,K}(N))\) there is a Hamilton cycle on the undeleted vertices containing all protected edges, after adjoining them if necessary. There is **no bound on the number of internal protected vertices or deleted vertices** beyond the stated ordinary-degree condition. In particular the system may reserve a positive fraction of all vertices. The theorem does not claim repair against arbitrary reservations of that size.

## Suppress internal vertices before doing any probability

For a fixed ordinary set W and a fixed pairing P of the marked endpoints outside W, form a reduced comparison on W plus the \(2k\) endpoints, replacing each whole path by one artificial protected edge. Discard every other vertex in the reduced problem. Keep original edges between W-vertices or from endpoints to W; use the random matching edges between ordinary vertices only. A Hamilton cycle of the reduced problem through P lifts to a Hamilton cycle for *every* disjoint path collection with those endpoints and ordinary set: replace each shortcut by its actual path. The unspecified interiors are used exactly once in the expansion. The same reduced graph therefore serves all possible orders, lengths, assignments of interiors to blocks, and choices of other deleted vertices with this W.

For the reduced graph, the Fourier expansion lower bound uses only degree into W and has the same constants as before, using ambient N in its upper energy bound. It gives linear-sized ordinary components and, after these are connected, linear endpoint families for admissible paths. As in the protected-system proof, rotate only at ordinary pivots. For any set U of reachable endpoints, the full neighbor set in W has size at most \(3|U|+1\) but expansion rules that out for small U. At most \(2k=o(N)\) endpoints are nonordinary, so restricting both ends of the quadratic booster supply to W still leaves \(\Omega_\gamma(N^2)\) candidates. A proper closing cycle can be extended from one of its ordinary vertices to an unused ordinary vertex or an unused marked pair, so progress is identical to the small-budget proof. Ordinary components are linearly large and only the \(O(N)\) active reduced vertices need to be covered.

Each ambient matching exposure still reaches ordinary useful pairs with fixed conditional probability until completion. Using D matchings and increasing D gives failure \(\exp(-c_{\gamma,D}N)\) for a fixed reduced chart, with \(c_{\gamma,D}\) arbitrarily large as D increases: expose a small fixed fraction of each matching, and compare with a binomial count requiring only \(N+O_\gamma(1)\) successes. Deleted or suppressed vertices do not cost an extra discarded fraction in the booster estimate because the useful pairs already lie in W in the ambient graph.

## The quotient is small enough to retain uniformly

There are at most \(2^N\) choices of W. For k≤\(K N/\log N\), the paired endpoints are encoded by at most \(2k\) ambient vertex labels in an ordered list, giving at most
\[
 2^N\sum_{k\le KN/\log N}N^{2k}=\exp(O_K(N))
\]
reduced charts. The orders and even the membership of all internal paths do *not* multiply this count. Choose D so the fixed-chart failure exponent beats this count, and union bound.

Thus it is not total protected length that determines the repair's entropy cost. The inputs that matter are the remaining available square neighbors and the number of exposed pairs of ports. This is a bounded-added-degree repair theorem, not a square-sum-only linkage result.
