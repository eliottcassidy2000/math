# Growing Collatz graphs: exact tournament completion floors

This combines the [punctured Collatz completion work](../session266_fiber_radix_20261111/collatz/PROOF.md), the [Camion–Busch and gap discussion](../camion_busch_gaps_polyhedra_collatz_20261002.md), and the [single-arc gain spectra](../path_cycle_arc_gain_spectra_20261202/README.md). The useful statistic turns out to be which complete directed cycles have appeared, not how many leaves the graph has gained.

## There are two different minima

Use the finite subgraph on the selected Collatz integers, retaining an arrow exactly when both endpoints have appeared. Containment in a tournament means a subgraph, not induced containment: unprescribed pairs may get arrows.

* **Minimum order.** A partial orientation with neither loops nor opposite arcs can be completed on exactly its own vertices by orienting every missing pair. If it has a loop or reciprocal arcs, there is no literal embedding in any tournament. For a functional graph (outdegree at most one), the least number of extra vertices for a **subdivision** embedding is one for each directed 2-cycle and two for each loop. The internal vertices of subdivided arcs must be new and distinct. The bounds are forced by the forbidden 1- and 2-cycles; subdividing a direction in each 2-cycle and replacing each loop by a directed triangle achieves them.
* **Minimum Hamiltonian count.** For any finite oriented prescription \(G\), let \(S_1,\ldots,S_k\) be its strongly connected components. Minimize \(H\) over completions, with the original directed arcs fixed. Then
\[
H_{\min}(G)=\prod_{i=1}^k H_{\min}(G[S_i]).
\]
For the lower bound, in any completion use the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569), in which \(H\) is the sum of \(2^{|P|}\) over packs of disjoint odd cycles. Independent choices of packs on disjoint \(S_i\) contribute the product, regardless of how the cross arcs are filled. Conversely choose a minimizing tournament on each \(S_i\), topologically order the condensation, and put all cross arcs in that order. The required arrows agree, and Hamiltonian paths concatenate, giving equality. The same lower bound survives any extra unprescribed vertices, which may be appended as ordinal singletons without increasing the minimum.

For an oriented functional subgraph the nonsingleton strong components are precisely its complete directed cycles. The restricted minimum for a cycle on \(l\ge3\) vertices is Busch's minimum \(b(l)\) over strong tournaments: every completion is strong, and a minimizing strong tournament has a Hamiltonian cycle by Camion, so it can be relabeled to contain the prescribed cycle. By [Busch's exact floor](https://doi.org/10.37236/1141),
\[
 b(3q)=3\cdot5^{q-1},\qquad b(3q+1)=5^q,\qquad b(3q+2)=9\cdot5^{q-1}
\]
for orders at least three. Thus after the stipulated repairs, a loop or a 2-cycle pays the triangle factor 3, and every other complete cycle pays \(b(l)\). A newly inserted vertex that finishes no cycle cannot increase this **minimum**; when a cycle finishes it multiplies the minimum by its own factor. This is valid for arbitrary insertion orders and does not require any convergence or classification of Collatz cycles. In particular every floor from a partial functional graph is \(3^a5^b\). **Minimum completions of functional graphs cannot by themselves give all odd target counts**, no matter which insertion order or functional variant is chosen.

For comparison, the minimum number of spanning directed cycles over completions of an oriented functional prescription is zero if its condensation has at least two components, by the same ordered join. If the prescription is itself one spanning cycle, the minimum is one: relabel a transitive order with its extreme arc reversed. This is why the two minimum problems do not track one another.

## Positive and negative nodes on the same clock

For the ordinary map \(x\mapsto x/2\) on evens and \(x\mapsto3x+1\) on odds, take all nonzero \(|x|\le B\). The signs never mix. The unique possible nonzero reciprocal pair is \(-1,-2\): a reciprocal pair would have to join an odd \(x\) and even \(2x\), with \(3x+1=2x\). Subdivide one of its arcs as soon as the pair is present. There is no loop among nonzero integers for this map. Exact finite data:

| Magnitude bound | Completed ordinary cycles by original length | Least order after repair | Minimum \(H\) |
|---:|---|---:|---:|
| 1 | none | 2 | 1 |
| 2–3 | 2 | \(2B+1\) | 3 |
| 4–19 | 2, 3 | \(2B+1\) | 9 |
| 20–271 | 2, 3, 5 | \(2B+1\) | 81 |
| 272 | 2, 3, 5, 18 | 545 | 759,375 |

Here 81 is the exact floor for a triangle on the positive side and a repaired triangle and pentagon on the negative side: \(3\cdot3\cdot9\). The length-18 negative cycle first fits at 272, multiplying the floor by \(3\cdot5^5\). For the positive magnitude filtration alone the floor through bound 272 is 1 until bound 4, then 3. In the different insertion order that follows the forward orbit of 27, the floor remains 1 until the 111th step first inserts 1 and finishes the positive triangle. In a reverse-frontier ordering starting with complete prescribed cycles, adding the incoming trees changes neither the cycle list nor the floor.

The result depends on the clock. For the shortcut that uses \((3x+1)/2\) on odd steps, the same signed sample through magnitude 272 has completed cycle lengths \(1,2,3,11\), including a loop at \(-1\) and a reciprocal pair at \(1,2\). The least subdivision order is 547, and the floor drops to \(3^3b(11)=6{,}075\). This compares two precisely specified prescriptions; it is not a claim that the tabulated cycles exhaust the infinite functional graphs.

## Why gain universality still falls short

The preceding work proves all one-arc path gains \(2\mathbb Z\) and all one-arc cycle gains \(\mathbb Z\), even using strong tournaments. The [cycle spectrum](../../../session212/cycle-bridge/PROOF.md) also attains every nonnegative cycle count. None of these assertions assigns a common absolute path baseline. For a scalar countermodel, choose any prime \(p>23\) and take
\[
S_p=\{h>0:h\text{ odd},\ p\nmid h\}\setminus\{7,21\}.
\]
This includes every expected height below \(p\), is closed under multiplication, and has difference set \(2\mathbb Z\): for each even difference pick a large odd baseline avoiding the two forbidden residues \(0,-g\bmod p\), so that both endpoints lie in \(S_p\). Yet it misses infinitely many heights. Pairing this arithmetic model with cycle values \(\mathbb Z_{\ge0}\) and cycle differences \(\mathbb Z\) satisfies the bare scalar assertions simultaneously. This is not a model of the tournament structure, but it shows what cannot be inferred from only those assertions.

A genuinely useful next step must allow nonminimal completions, and prescribe *which* completion at an insertion becomes the baseline for the next gain. The exact floor above gives a check on such an algorithm and rules out the tempting minimum-only route. It does not decide the remaining Chan–Pak targets.
