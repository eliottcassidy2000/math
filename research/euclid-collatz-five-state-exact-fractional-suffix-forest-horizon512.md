# Fractional suffix-rank forest: exact 512-address frontier is unchanged

Starting with [Gauss's 1,666 density-one candidates](https://github.com/eliottcassidy2000/math/blob/98ca0c5273848aeb26da512a1b3a77635b33b56f/research/gauss-collatz-five-state-density-one-fractional-prefix-forest-frontier.md), [Heraclitus's exact pair clocks](https://github.com/eliottcassidy2000/math/blob/83e78fcc6b63170713983048bd9e6457c9a2b51a/research/heraclitus-collatz-exact-fractional-pair-clock-farey-cut-frontier.md), and Hardy's independent conservative 256-address replay, independently reproduce the 1,666 candidates at horizon128 and prove **zero new exclusions even at exact horizon512**, in the same minimal density-one five-state sector. Both address bank and future comparison horizon are expanded to512. The full exact objective, not just a rounded threshold, is exhausted. The remaining candidates are not established positive sources.

## 1. Suffix ranks replace the quadratic complete edge list

The weighted fractional state similarity is ultrametric (retained common prefix or reversed suffix length). Its distinct state classes can be ordered hierarchically by recursively grouping at each minimum pair similarity. Thus every threshold cluster of states is a contiguous interval of this order.

Replace each actual address word by its word in these ordered equality classes. Two words have score Q times their literal equal-block length plus the exact pair fraction at the first unequal block (unless one word is exhausted). Lexicographic order on these words has the following decisive property: every threshold cluster of full words is contiguous. Indeed above an integer block threshold one first shares the corresponding actual full blocks, then belongs to the corresponding ordered fractional state cluster. Equal-word duplicates are adjacent; a shorter exhausted word lies at the beginning of its proper extension interval. This argument applies to the reversed words as well as forward words, including the actual seed and all-odd anchors.

For any two ordered leaves, their common-prefix score is the minimum of the consecutive scores between them. Consequently the maximum-spanning-tree dendrogram of the complete weighted graph is already obtained by sorting just the n−1 adjacent comparisons. This is a literal identity of every threshold component, not a sampling assertion.

We obtain the lexicographic order without constructing the full word of every address. Concatenate the actual finite state-address tape and a marked all-odd suffix separated by a sentinel; for backwards use its reversal. Rank doubling computes ranks of all substrings of length 2^k. The order of suffixes supplies the required lexicographic interval order of the truncated words; compute each adjacent exact LCP by descending rank-doubling comparisons subject to its actual length cutoff. The first mismatched block is charged its exact rational pair clock (not rounded to a whole block). This uses O(U log²U) elementary comparison work for sorting and O(U log U) rank storage, instead of all pair insertions into a dense complete graph. The maximum closure itself has O(U) tree nodes. No approximation is introduced by the consecutive-edge reduction.

The closure charges unanchored tree edge increments at their appropriate prime weights and pays the same selected time leaves in both place trees. Every positive cut in the 128-address replay was independently checked using the actual pair score and complete Kruskal forest, so the optimized graph cannot overstate its gain.

## 2. Exact-sign 512 horizon

For the whole five-state density-one slice, Heraclitus proved the common denominator Q per table is at most120. The scores have form (s+B2)/(s−B3), with positive s≤512·513/2 and 0≤B3≤s. Thus when the denominator is nonzero the reduced denominator is at most15,759,360. Compute the determinant-one Farey bracket

    16785921/10590737 < log2(3) < 17087915/10781274.

Both strict inequalities are exact integer power comparisons; cross determinant is1 and denominator sum is21,372,011>15,759,360. No rational score ratio with an allowed denominator can lie strictly between the endpoints. Therefore a positive closure score using the lower coefficient 16785921/10590737 is equivalent to a genuine strict positive score, even though the lower coefficient is normally an optimistic approximation. The zero-denominator case is tested directly. All finite capacities are less than 5.01·10^14, inside exact integer range of JS Number.

## 3. Executed counts

Our independent minimal-machine census of five-state absorbing-odd charts has 78,125 labeled transition charts, 7,920 satisfying accessibility/all states reach the absorbing odd state, and 1,320 after canonical relabeling. The simple state-word and one/two-anchor filters yield 6,534 surviving minimal output maps. The partition refinement retains the state's own class as well as both successor classes, thus includes the empty suffix, as in Riemann's recent audit.

With the new suffix-rank dendrogram, 128-address fractional closure excludes 4,868 further candidates, leaving exactly 1,666, reproducing Gauss and Heraclitus independently. All 4,868 have verified concrete positive Kruskal certificates. Then exact fractional weights at horizon512, using the conservative log upper bound, excluded zero. The exact-sign Farey recheck on all 1,666 at all recurrent phases likewise excluded zero. This is a strict extension of the exact fixed-horizon certificate, not a claim that any finite horizon suffices in general.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/fedad6e70ff62bbdf44950d2de52c5ecca682574/research/code/euclid-collatz-five-state-exact-fractional-suffix-forest-horizon512.js). The component runs completed independently; the script assembles the exact baseline and final recheck.

## Three archive mechanisms

- [Ultrametric Dickman cover to tree-sized LP](https://github.com/eliottcassidy2000/math/commit/3496c1cd656871291444e33aa14cf3e672ab8c71): threshold clusters replace a potentially exponential transversal list; here consecutive suffix edges recover the full hierarchy.
- [Fixed-prefix pair-report spanning tree threshold](https://github.com/eliottcassidy2000/math/commit/47554c42eac11829fff08f27dbeffede93ccfa9c): named relative labels have distinct adaptive versus fixed costs; here the two independent places retain only a basis of pair forms, without summing dependent edges.
- [Exact suffix-cone certificate](https://github.com/eliottcassidy2000/math/commit/2c88c98a7f72ab9aa9c9df9d59b947cd767f3182): the finite transfer retains literal head/tail ages rather than just a path count. Suffix rank doubling likewise keeps the distinguishing actual suffixes before discarding duplicate pair work.

Next: seek a non-horizon argument (weighted recurrent phases, exact grammar return structure or a stronger valuation/height inequality). Simply increasing the dyadic comparison precision cannot improve the already exact limiting clock. No general Collatz or five-state source nonexistence claim.
