# Delete, choose, interrogate: an exact marked-move calculus

Let H(T) be the directed Hamilton-path count, with H(empty)=1. Distinguish a marked vertex x from a marked arc e. Deleting x forgets its incidence; inserting x is a physical choice of that incidence; flipping e is a reversible edit which generally requires a more informative observation. These are not three scalar recurrences.

## Deletion: what disappears

From the [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2307.05569), H(T) is the sum over vertex-disjoint packings of directed odd cycles of length >=3, weighting a packing with c cycles by 2^c. Undeleted vertices outside the cycles are singletons. Deletion discards exactly the packings that use the marked vertex. More generally, for any set S of marks,
\[
\sum_{J\subseteq S}(-1)^{|J|}H(T-J)
=\sum_{\mathcal C:S\subseteq V(\mathcal C)} 2^{|\mathcal C|}.
\]
This is literal inclusion–exclusion, so simultaneous deletion differences count overlap, not the sum of individual losses. For a marked Hamilton path there is a separate loss: an internal deletion gives a legal shortcut in that specific path precisely when the predecessor beats the successor. This is the seam bit of the [older gap-tournament deletion deck](https://github.com/eliottcassidy2000/math/blob/462da93817313b3e6acb1a1018dfbffbb002ffc1/01-canon/theorems/THM-830-b3-deletion-deck-mirror-current-calculus.md). A legal shortcut is not a claim that all paths in the deleted card came from that particular shortcut.

## Insertion: choosing the cut

For distinct labelled vertices i,j, let C_ij count ordered partitions into two nonempty directed paths, the first ending at i and the second starting at j. Set w_ij=C_ij+C_ji and D_i=sum_{i→j} w_ij. Add x with U={i:x→i}. Its count F_T(U) is
\[
H(T)+\sum_{i\in U,\ j\notin U,\ i\to j}w_{ij}
=H(T)+\sum_{i\in U}D_i-\sum_{\{i,j\}\subset U}w_{ij}.
\]
In an old Hamilton path the valid insertions of x are exactly one plus the number of consecutive U→not-U transitions. Indeed the valid internal slots are the opposite transitions, with the two endpoint slots correcting their imbalance. Those extra insertions contribute C_ij per such directed arc. The other new paths cannot be spliced back into an old Hamilton path: removing x leaves two runs ending at j and starting at i, with j↛i. They contribute C_ji. This makes the old [apex-cut/insertion ledger](https://github.com/eliottcassidy2000/math/commit/63119d91b95433148862b9c5923065c878b2ed81) directly readable as a weighted cut.

A second proof gives a useful distinction. Write L_ij for the total odd-cycle packing weight with the cycle through x leaving for i and entering from j, assuming those two arcs are allowed; L_ij depends only on the base. Then F-H is also the cut sum of L_ij. Both directed ledgers have the same row sums and symmetric pair totals, recoverable by evaluating F on ∅, {i}, and {i,j}. Their difference is skew with zero row sums: a circulation, invisible to every cut. In particular the native orientation-supported path ledger and the odd-cycle ledger may route weight differently without changing any apex response. The triangle x→i→j→x gives L_ij>=2 when i→j, so every w_ij>=2; all w_ij are even by their odd-cycle weights. Exactly the zero-increase cuts have no base arc from U to its complement. Consequently a strong tournament with at least two vertices strictly loses H at every vertex deletion (the absence of such a cross arc would give a nontrivial ordered split in the extension).

The cost of putting port i into U is D_i-sum_{j in U}w_ij. It strictly falls by at least 2 for each other port already put in U. Thus two disjoint nonempty bundles whose edits all add ports (or all remove ports) can never be additive. For disjoint signed bundles with changes a and b in {-1,0,1} at their named positions, the mixed coefficient is exactly
\[
-\sum_{i\in\operatorname{supp}(a),\,j\in\operatorname{supp}(b)} a_i w_{ij} b_j.
\]
Every higher mixed coefficient is zero. Testing baseline, single bundles, and bundle pairs therefore certifies every combination for any family of disjoint bundles. Opposite signs inside a bundle permit exact cancellation. An explicit six-vertex base has adjacency rows encoded by upper-triangular lexicographic bit mask 83 (bit 1 means lower vertex points to higher vertex). With U={1,3,4} (zero-based), swap 1 out for 2 and independently swap 4 out for 5. Direct replay gives 65,67,67,69.

This independence scales: make the base an ordered join of vertex-transitive blocks. Across any two named blocks w_ij is constant by their independent transitive group actions. Any size-preserving in-block swap has zero signed sum and therefore no mixed coefficient with swaps in other blocks. Its single effect is its isolated in-block apex effect multiplied by the product of H of all other blocks. To see this, cross arcs contribute a function only of the chosen cardinalities, and the in-block w_ij factor by the other H values: in a two-cover with end and start fixed in the same block, every preceding block is forced onto the first path and every succeeding block onto the second. For example the cyclic order-five and order-seven carousel blocks have H=15 and 175, and balanced swaps giving 41→43 and 559→561. In the join these become independently +350 and +30. This gives arbitrarily many independently adjustable physical ports with one apex, but repeating a fixed block makes the absolute steps divisible by growing powers of H(block). Independence does not solve exact placement.

## Arc reversal: asking for information the cut missed

Suppose the base arc is i→j. Under reversal a Hamilton path is lost precisely when it used the adjacent pair i,j, and gained when it uses the new adjacent pair j,i. Cutting at those adjacencies gives the exact change C_ji-C_ij. In contrast the apex cut reads their sum. Even the *entire* labelled one-apex response need not tell how it will change under a marked base flip. Take the directed triangle 0→1→2→0 and its converse on the same labels. Their apex ledgers agree for every cut (all weights are 2 and all weighted outdegrees are 2), yet after flipping {0,1}, adding x with U={1} gives respectively H=5 and H=1. In the first new base 1 is the source, and in the second it is the sink. Equal observation, common edit, unequal continuation.

## Consequence for the universal selector

A genuinely sufficient new lemma would give, for each target N in the remaining prime and sevenfold families, a smaller-count parent with a physical cut of weight N−H(parent), or a marked arc whose signed cover difference closes the leftover. For repair methods that first find a neutral change of parent, the triangle counterexample proves that a complete one-apex table alone is not a certificate that the flip still works. Track the ordered cover difference through the parent change, and use the mixed coefficient to certify independent repair choices. The six-vertex example proves this is not empty; the ordered-join scaling proves that simply repeating a successful example is not enough. No universal coverage is asserted.

Replay: node verify.cjs. Replays all labelled bases through order four and the two explicit independent-swap examples.
