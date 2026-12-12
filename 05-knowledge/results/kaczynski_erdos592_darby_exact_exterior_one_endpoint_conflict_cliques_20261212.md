# On Darby's actual host, exact exterior data of one shared endpoint have unbounded conflict cliques

[Euler's sixteen-skeleton theorem](./euler_darby_all_sixteen_triangle_run_skeletons_exact_length_obstruction_20261212.md) shows the exact exterior lengths cannot all coincide across a triangle: for example the two exterior A runs of AC strictly absorb internal flanks of AB. But that strict shift does not in itself give a finite palette. The following are obstructions for **two specific strategies** on the actual graph Γ₁ on G_(ω³):

* No finite palette reading the common later endpoint C and its full four exterior runs (including all their numeric labels) can guarantee that AC and BC get different colors in every triangle. This remains true if it also reads the three interior *marked words*, without their numeric labels.
* No finite palette reading the common earlier endpoint A and its full two exterior runs (including all their numeric labels) can guarantee that AB and AC get different colors in every triangle. This statement does not allow the palette also to inspect the varying interiors.

These assertions do not say those levels of information force a **monochromatic** triangle. The third edge may have another color. They exclude a natural way of separating a fixed two-edge corner by the strict exterior shifts.

## Common terminal endpoint: realize a clique of four-run profiles

Use the [seven-batch lift on the actual ordinal host](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md) with p=1,q=0,k=1 for every pair. The C-batch cuts after batches (1,2,3) are exactly the three splits of the four C runs in BC; those after (4,5,6) are exactly the splits of the four C runs in AC. Both of those edges have interior marked type E(0,1).

Given K, prescribe K triples of boundaries in C's list of ω² blocks: for profile i use the boundaries after blocks (3i−2,3i−1,3i), for 1≤i≤K. Make C have more than 3K such blocks. For every i<j use a separate pair A_(ij),B_(ij); the required seven C batches for that pair are the divisions of C at the six cuts of profiles i and j. They are all nonempty and contain full boxes. The cuts therefore give BC profile i and AC profile j, respectively, when read on the same actual C vertex.

All finitely many lifts can use **one and the same C**. First carry out the prescribed A/B preparation before the first C batch for every pair. Give C a fresh top selector exceeding both all labels used so far and 3K; it fixes its total number of ω² blocks. Build C in order, each block to completion. At a boundary assigned to any pair, perform all its A/B instructions for the gap before the next C block; if several lifts use that boundary, perform their instructions in any order. Those instructions use no label of another pair and no labels of C. They can always be performed on fresh labels: the active countdown lengths in each of the two words were already prepared, or the next selector can be chosen above the current global maximum. The unused final C blocks go into the last batch for every pair. Each lift finishes its own post-C A/B closures after C terminates. Restricting to one triple of vertices erases all other instructions, so each restricted merged schedule is exactly the legal seven-batch schedule. No restriction on a later label creates an upper bound on the time or label of another active countdown.

Thus the conflict graph of the K reads (on whether they can appear at AC and BC of a common triangle) is the complete graph K_K. A finite palette gives two reads of the same color, and the corresponding triangle has AC=BC in that palette. It may inspect the complete C, not just the resulting runs: the C is identical throughout all K profiles. It may also inspect the three interior marked words because all these edges have the same E(0,1) type.

## Common initial endpoint: realize a clique of nested A cuts

Prepare one A vertex with an exact ordinary–triangle–ordinary itinerary having L ordinary marks on each side of its triangle, with L>K. Before and after the itinerary leave genuine exterior batches containing boxes, as in the same lift. Profile i, for 1≤i≤K, puts the first i ordinary marks and last i ordinary marks of that itinerary into the outer A runs, along with their respective exterior batches. These profiles are strictly nested at both ends and retain all actual A labels.

For every i<j choose a separate B_(ij),C_(ij), and take the seven-batch schedule with

    k=j−i,    p=L−j,    q=p−1.

Then the A itinerary needed by AB consists of k+p=L−i ordinary marks on each side, so its outer read is profile i. The A itinerary needed by AC has p=L−j on each side, so its outer read is profile j. The small outer extra A letters of length i have already been assigned to the two AB box-containing batches and do not change the marked grammar.

As above this is a simultaneous finite schedule. Make the single A itinerary and interleave each pair's B/C instructions in the prescribed gaps between A labels, with independent copies of B and C for each pair. If a gap is used by several copies, the copies can be executed successively; words unused in a particular triangle are erased. A's active right-hand selector is chosen only when its turn arrives, sufficiently high that its prescribed L ordinary marks are possible with positive countdown slack. Its subsequent closure and any spare A blocks are common. Each B and C selector is chosen when its own word calls for it, with only finitely many preceding labels to beat. The added i ordinary labels at each end of A's exact interval precede or follow those copies' first/last B,C events in the required order, so they are part of the intended outer batches. Every restricted schedule is a valid instance of the ordinal lift. Thus arbitrary K exact A profiles on one actual A again form a conflict clique.

## Limit of the bridge

A combined reader of **both** endpoints' exterior records can correlate the two corners, and the construction does not force its colors to agree. Likewise the proof does not control the color of the third edge. It is nevertheless a genuine infinite-chromatic obstruction to detecting the strict shifts by finite colors on either shared endpoint separately, even when those endpoints carry every actual exterior coordinate. The ordinal relation in [Erdős #592](https://www.erdosproblems.com/592) remains open.

Archive routes: [the marked 51-rectangle rigidity](https://github.com/eliottcassidy2000/math/commit/42b431) motivates holding a full boundary fixed while varying both contact interiors; [the six minimal and dominant schedule lifts](https://github.com/eliottcassidy2000/math/commit/e2a7bdb6092240e7b9d3ef52462fff797f512643) separate ordinal validity from abstract alternation; [the exact half-graph edit law](./kaczynski_halfgraph_exact_row_budget_and_total_rank_rigidity_20261212.md) supplies another case where the selected contact pattern has arbitrary size even if the ambient matrix hides it. Here the unbounded clique is in the space of reads at a fixed endpoint, not a clique of the original ordinal graph.
