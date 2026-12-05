# The square-sum detours and tournament switches at 3–5, 15–17, 63–65

Builds on the [3,4,5 components at square-sum order 12](../square_sum_345_leech_divisor_balance_20261130/README.md), the [partial Moore prefix](../moore57_thirteen_20261125/MOORE-CHART.md), the [dyadic two-triangle boundary](../dyadic_square_summand_fermat_mersenne_20261205/README.md), and the [all-order 63→65 arc obstruction](../chanpak_collatz_edge_buckets_20261123/README.md). In this note \(Q_n\) is the simple graph on \(1,\ldots,n\) with square sums. A vertex label in \(Q_n\) is not a Hamiltonian path count until a separate tournament construction supplies it.

## 1. A square-sum fold of the 3–4–5 triangle

For \(d=2^r\) let \(t=d^2-1,\ e=2d,\ h=d^2+1\). The primitive triple \((t,e,h)\) always supplies the actual edges \(\{t,1\}\) and \(\{e,h\}\), since their sums are \(d^2\) and \((d+1)^2\). **Its two odd endpoints are never adjacent and never have a common neighbor**, even in the infinite integer-label square-sum graph: their sum is \(2d^2\), nonsquare, and two squares at a common neighbor would differ by 2. Their separation in the graph is at least three.

For \(r\ge2\), a scaled right triangle gives a canonical shortest route already in \(Q_h\):
\[
 d^2-1\ \to\ 1\ \to\ (3d/4)^2-1\ \to\ d^2+1.
\]
The three square roots along the edges are \(d,3d/4,5d/4\), in that order. It is precisely a fold of \(3,4,5\), not a straight line between the two nearby labels. For \(d=4\) the middle tested label is 8, so this route coincides with the stage's even leg; for \(d=8\) the middle tested label is 35, not 16.

In fact at birth \(Q_h\) this is the **only** length-three route through label 1. A route through 1 corresponds to \(b^2-a^2=d^2\) with middle label \(a^2-1\). Both factors \(b-a,b+a\) must be even powers of 2. Hence \(a=(d/2)(2^j-2^{-j})\), \(1\le j\le r-1\). Only \(j=1\) fits \(a^2-1\le h\); \(j\ge2\) already gives \(a\ge 15d/8\). Other routes, not through 1, may exist.

| board | first connection of endpoints | first three-edge route | first Hamiltonian cycle carrying that three-edge route |
|---:|---|---|---:|
| 2 | \(Q_{13}:\ 3,13,12,4,5\) | \(Q_{33}:\ 3,33,31,5\) | 46 |
| 4 | \(Q_{17}:\ 15,1,8,17\) | same | 36 |
| 8 | \(Q_{65}:\ 63,1,35,65\) | same | 65 |

For the first row \(3,5\) are in different components of \(Q_{12}\); they connect at 13, the same join event as the old \(3,4,5\) component inventory. Through 32 the neighbors of 3 are \(1,6,13,22\), and of 5 are \(4,11,20,31\); no cross sum is square, and the listed route at 33 supplies the first length-three path. For the middle row the route already sits in the [older \(Q_{17}\) spanning path](../square_sum_345_leech_divisor_balance_20261130/README.md), but it cannot be in a Hamiltonian cycle at any size through 35. Label 28 then has only neighbors 8 and 21; label 8 already has its two cycle contacts, 1 and 17. At 36, the new edge \(28-36\) has sum 64 and removes that block. Likewise in the first row label 18 has only neighbors 7 and 31 until 46, while the route fixes the two contacts of 31. The new neighbor 46 again comes from square 64. Explicit spanning cycles at 36, 46, and 65 are in [the replay](replay.js). The global Hamiltonian-cycle threshold is 32 [by Gerbicz](https://oeis.org/A090461/internal); global existence does not imply existence with a particular marked route.

## 2. Moore midpoint completion is forced to leave the arithmetic label space

A diameter-two Moore graph has girth five and exactly one common neighbor for a nonadjacent pair. Nevertheless the square-sum fold above has no arithmetic midpoint. If an induced copy of that four-vertex path occurs in a Moore graph, its two endpoints have a fifth vertex completing an induced pentagon. This fifth vertex cannot bear any integer label respecting the same square-sum edge rule at the two endpoints. The pentagon follows because a contact from that vertex to an internal path vertex would create a triangle. This is an obstruction to preserving the *arithmetic label chart*, not to an abstract graph embedding.

The same idea gives at least **six distinct exterior midpoint vertices** for any induced copy of \(Q_{29}\) in a Moore graph. Use the six pairs
\[
 (2,4),\ (3,5),\ (9,11),\ (12,14),\ (20,22),\ (27,29).
\]
Each pair is nonadjacent and separated by 2, so its common neighbor must be outside the copy. Any two of the six pairs have endpoints that are adjacent or already distance two inside \(Q_{29}\), as checked directly in the replay. A shared exterior midpoint would create a triangle or a four-cycle, so these six witnesses are different. Among **all 24** nonadjacent label pairs separated by 2 in \(Q_{29}\), six is the exact optimum of this pairwise-conflict test: the replay gives a partition into six bins with no pairwise conflict inside each. This does not show six actual Moore midpoints suffice, because global compatibility has not been checked.

There is also a residue-level filter for arbitrary integer square-sum labelings: two labels differing by \(2\bmod4\) cannot have a common neighbor. Thus no induced diameter-two graph can use both even residue classes; they would have neither an edge nor a common neighbor. Supposing a \(d_0\)-regular girth-five diameter-two graph, \(d_0\ge2\), uses both odd residue classes and one even class, the odd class forbidden to touch the even class consists of **one** label; it has as neighbors exactly the \(d_0\) vertices in the other odd class. Indeed the opposite odd classes must meet in a complete bipartite graph and cannot both have size two or more. This forces the usual Moore branch partition on the even labels. It does not generally rule out integer labelings of arbitrary Moore patterns. In particular this arithmetic obstruction does not replace the [spectral \(3,5,15\) filter](../fermat_pythagorean_moore_packets_20261204/README.md): that filter belongs to the one-shorter hypotenuse rail, not the swapped board flank. The known induced-prefix cutoffs \(3,5,14,29\) use arbitrary graph images, not arithmetic labels on all ambient vertices. The last remains conditional on existence of the [degree-57 Moore graph](https://aeb.win.tue.nl/preprints/3250.pdf).

## 3. The Chan–Pak side has a different, exact four-corner switch

Both \(t=d^2-1\) and \(h=d^2+1\) are actual tournament path counts at every dyadic side. At \(r=1\) use a directed triangle and the four-vertex reverse-extreme tournament. For \(r\ge2\), put \(k=2r\) and use the [Fibonacci fan and the one-back-arc theorem](../../../01-canon/theorems/THM-4748-two-reversed-arcs-exact-path-counts-the-seven-mod-eight-lines-and-the-mersenne-side-three-arcs-from-transitivity.md) on sites \(0,\ldots,k+1\). Keep \(k+1\to0\) fixed. Against otherwise increasing arcs, independently reverse \(0r\) and \(0(r+1)\). The four counts, ordered by which extra arcs have been reversed, are
\[
 H_{00}=h,\qquad H_{10}=h-d/2,\qquad
 H_{01}=h+d/2,\qquad H_{11}=t.
\]
The single extras are obtained by specializing the shared-endpoint formula for two arcs, \(H=1+2^{k}-2^{k-s}+2^{s-1}\), at \(s=r,r+1\). The doubly marked corner is exactly the fan. The two diagonal corners thus give a **literal two-arc route** at every dyadic scale, while the square-sum graph requires three edges. The lower intermediate dips by \(d/2-2\) below the lower endpoint; the upper overshoots by \(d/2\).

At \(d=4\) the lower intermediate coincides with 15, so an actual single arc joins 15 to 17. For \(3\to5\) a single flip on four sites also works: from the increasing order with \(02\) reversed, reverse \(03\); the counts are 3 and 5. At \(d=8\) the four values are \(65,61,69,63\), in agreement with the old bounded two-switch fold; the [prior complete arc-fibre calculation](../chanpak_arc_fiber_grammar_20261122/README.md) excludes a one-arc \(63\leftrightarrow65\) at **any** order. Thus square-sum route length does not predict tournament flip distance. The 63 height is independently the first attained member of \(7,21,63,189,\ldots\); ordered joins with directed triangles give the rest of that ray. This particular \(d^2\pm1\) construction cannot hit the two gaps 7 and 21 (neither is one away from an integral square on either side here). The geometry supplies a genuine family of switches, not unrestricted Chan–Pak coverage.


## 4. The older arithmetic-progression lift draws a triangle, not a detour

The [earlier AP construction](../ap_square_pythagorean_20261019.md) gives three square-sum vertices \(2(h^2-4te),2h^2,2(h^2+4te)\). Their pair-sum roots are \(2|t-e|,2h,2(t+e)\). On \(d=2,4\) the first vertex is negative; on \(d=8\) the three become **386, 8450, 16514**, with roots 94,130,158. This is the first positive AP lift *on this dyadic branch*, not a claim it is globally smallest. It is a triangle, and is therefore forbidden as even a subgraph in a girth-five Moore graph. This does not conflict with the induced four-vertex fold or its possible ambient pentagon completion. The same primitive triple has two square-sum interpretations with opposite consequences for the Moore-girth test.
