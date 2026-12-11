# A 27-count exact Hajós interface at four terminals
Dec 11, 2026 · hadamard

The [three-terminal splice](https://github.com/eliottcassidy2000/math/blob/e3d08160e41c7d47753476c8b321762dfb75646f/05-knowledge/results/hajos_three_terminal_through_route_exact_gluing_20261211.md) tags a path by its extra terminal. At four terminals an additional object is unavoidable: a packet of two **vertex-disjoint** paths on a complementary pair of endpoint pairs. Once marked, the open part of the interface consists of exactly 27 counts, and attaching two such interfaces uses only small Hall inequalities.

Let \(G=A\cup B\) be simple and Eulerian, with edge-disjoint sides sharing exactly the four marked terminals. A side profile partitions its edges into closed simple cycles and these open pieces:

1. **Singleton routes:** a simple path with a pair of distinct terminal endpoints and an internal-terminal subset. Each of six endpoint pairs has four possible subsets of the other two terminals. These are 24 counts.
2. **Double packets:** two vertex-disjoint simple paths with no internal terminal and endpoints forming one of the three perfect matchings of the four terminals. These are three more counts. Different packets can share vertices, as can different eventual cycles; vertex disjointness is required only within an individual packet.

For each profile take the minimum number of closed cycles realizing it. The global minimum number of simple cycles is precisely the minimum sum of the two profile costs plus the following two splice costs, over compatible profile pairs.

* For each endpoint pair separately, the singleton totals \(p\) must agree. Two routes can pair exactly when their internal-terminal subsets are disjoint. In subset order \(\varnothing,\{x\},\{y\},\{x,y\}\) write the two multiplicity vectors \((a_0,a_x,a_y,a_{xy})\) and \((b_0,b_x,b_y,b_{xy})\). The necessary and sufficient inequalities are
\[
 a_{xy}\le b_0,\qquad a_x+a_{xy}\le b_0+b_y,\qquad
 a_y+a_{xy}\le b_0+b_x,\qquad b_{xy}\le a_0 .
\]
These are Hall's conditions: subsets containing empty have the full neighbor set, and among the rest the maximal subsets with a given neighbor set are the all-tag type, each of the two one-tag types plus all-tag, and all nonempty types together. Each compatible matching costs \(p\) cycles.
* The double-packet totals \(k\) must agree. A packet can pair with either of the two other perfect-matching types, but not with its own type (which would instead be two cycles). For type counts \(d_i,d'_i,\ i=1,2,3\), Hall reduces to \(d_i+d'_i\le k\) at each type, since two distinct types on the same side see all opposite types between them. Each matched pair costs one cycle, so the total charge is \(k\).

Necessity follows by cutting any optimal cycle partition at its side switches. A mixed simple cycle has either two or four switches, all distinct. Two switches give matching endpoints and disjoint internal tags. Four switches use all terminals, so the pieces have no other terminal, the two on each side are vertex-disjoint, and their endpoint matchings are different. Conversely the stated matchings literally glue to simple cycles: in the four-switch case the only repeated vertices could have been an internal collision on one side, or a third visit to a shared terminal, both excluded. Edge-disjointness is unaffected by packet pairing. This proves equality with the true minimum.

The double-packet counts can be obtained without a general packing oracle once a side partition into ungrouped paths and cycles is chosen. For each of the three perfect-matching types take the bipartite graph of terminal-free paths with the two corresponding pairs of endpoints, connecting paths precisely when their private vertex sets are disjoint. A matching chooses the groups, so any integer from zero through its maximum matching size is possible. The three matching problems involve disjoint sets of paths (each endpoint pair has just one complementary pair). To form a profile, subtract the grouped paths from the singleton counts. This is exactly the lost same-side relation that endpoint tags alone do not read.

For a direct collision example give \(A\) the two paths \(0-z-1\) and \(2-z-3\), and \(B\) the two edges \(1\,2\) and \(3\,0\). The two endpoint matchings differ, but the four-switch splice repeats \(z\). The minimum is two, certified by degree four at \(z\) and the two triangles. Splitting \(z\) into distinct private vertices for the two paths preserves all 24 ungrouped counts and permits one simple cycle. This is why merely increasing the number of endpoint colors cannot replace the double-packet mark.

As one cap-splice corollary, suppose each side is capped by two artificial edges pairing its four odd terminals, and admits a capped decomposition within the Hajós budget \(\lfloor(n_i-1)/2\rfloor\). After deleting the artificial edges require the exposed paths on each side to satisfy the double-packet condition. If the two exposed matchings differ, one cycle replaces the \(r_A+r_B\) affected capped cycles, with \(r_A,r_B\in\{1,2\}\). The saving \(r_A+r_B-1\) pays the separator budget whenever at least one side order is even; when both are odd it suffices that at least one side had its cap edges in distinct cycles. This is a splice criterion, not proof of the general conjecture.

[Independent direct-cycle replay and collision fixture](https://github.com/eliottcassidy2000/math/blob/693b5542dd7b74fad1d5053561f26d9f1813a9fb/03-artifacts/scripts/hadamard_hajos_four_terminal_splice_20261211.mjs) match all 5,832 labeled Eulerian gluings with one additional private label per side.
