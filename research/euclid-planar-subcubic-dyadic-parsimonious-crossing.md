# A parsimonious planar subcubic crossing compiler for pure-dyadic circulation

**Theorem.** In the weighted balanced selected-arc relaxation, nonempty feasibility is NP-complete for pure dyadic weights already on simple planar bipartite subcubic digraphs of interface width at most three, polynomially bounded weights, and with a single feedback edge. This closes the radix-two case left by [Kaczynski's planar construction](https://github.com/eliottcassidy2000/math/blob/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7/research/kaczynski-planar-bipartite-pure-radix-width-three-hardness.md). The reduction preserves the full selection set bijectively. It does not assert hardness of genuine tournament J realization.

## 1. Equal-weight four-terminal switch (not itself an identity crossing)

All internal and terminal weights are w. Four vertices A,B,C,D appear in this cyclic boundary order, with terminal inputs at A,B and outputs at C,D. Internally put A→B→C→D and A→D. Thus every vertex has degree 3 and the gadget is planar and acyclic, with inputs adjacent along the left boundary and outputs adjacent on the right. Let a,b,c,d be the port bits.

Conservation forces a+b=c+d. Conversely every one of the six compatible port words is realizable:
* zero and both active: unique (both uses A→D and B→C);
* A to C: A→B→C;
* B to D: B→C→D;
* B to C: B→C;
* A to D: either A→D or A→B→C→D.

In particular the **named crossing** a=c,b=d always has exactly one realization, although the switch also allows unwanted single-wire exchange. In an ordered track diagram it supports swapping two adjacent tracks. A path can be drawn x-monotone by positioning A,B on the left at slightly different x and C,D on the right at slightly different x, consistent with A<B<C<D in the horizontal order. The A→D chord runs along the top side.

## 2. Restore the mark by a whole dyadic word

For crossing unequal weights W>w, write W=2^r w with r>=1. Split the heavy edge as a complete binary carry tree into m=2^r equal w strands; merge them by the reverse tree after the crossing. A degree-three split/merge of weights 2u,u,u forces all three selection bits equal. Place the low original wire alongside the ordered m strands and move it to the opposite side by m successive adjacent equal-weight switches from Section 1. The interior is a directed acyclic strip with planar split and merge trees.

Across the whole box, conservation gives W(x−x')+w(y−y')=0 for heavy and light input/output bits x,y,x',y'. As W>w, uniquely x=x' and y=y'. To lift any of the four input words, use the unique named crossing at every switch: this works even with both wires active.

There is in fact no multiplicity. If x=y, balance of each switch forces both tracks equal, with unique realization. Otherwise the moving low-wire bit y differs from every incoming heavy-strand bit x. Each switch finishes one heavy output strand, which must carry x by the merge tree constraint. Thus induction forces the moving bit to remain y and that single switch to use its unique named crossing. Every port word has a unique lift. In particular all-zero ports force the entire box empty (the acyclic structure also proves this).

Size O(m), no weights higher than W. The polynomial-weight hard instances make this a polynomial transformation. This is a unary expansion in the *numerical* ratio; arbitrary binary-encoded exponential weights are not claimed to give polynomial blowup.

## 3. Equal original weights and global restrictions

Scale all weights by two first to allow a lower denomination. If two equal original W wires cross, split one into two W/2 strands and merge afterward. Cross the other W wire with each of the two lower strands using the already established unequal-weight boxes. Each box preserves its two named bits uniquely, and the split/merge fixes a common bit for the two strands. This gives a parsimonious equal-weight crossing too with constant size and only subcubic sites.

Start with the polynomial-weight degree-three dyadic NP-hard family in Kaczynski's [width-three theorem](https://github.com/eliottcassidy2000/math/blob/52e065c660c36e021afd2844a0c4812b041d0fc0/research/kaczynski-pure-radix-interface-width-two-three-hardness.md), itself built from [exact cover](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7). Delete the named feedback edge and draw the DAG from left to right, using adjacent track swaps to put crossings at distinct boxes. Route the deleted feedback edge outside the forward drawing as in the earlier reduction. Replace all crossings by the boxes above. The original degree bound is unchanged; every new vertex has degree at most three. The forward network is acyclic by the x-monotone construction. Each original selection has a unique global lift, and each new selection projects back uniquely, including zero.

Apply the earlier edge buffer once more after common weight scaling, then subdivide each edge once. The buffer is a dyadic split/merge with one direct route and one private degree-two route. Both retain a unique lift. It is embedded in the edge's narrow strip, so preserves planarity. Every old ordinary site becomes isolated after removing gates, and has at most three incidents; after subdivision the surrounding ordinary star still has at most three distinct connected gate components. A subdivision of a gate-to-gate edge has at most two. This is the exact width bound, even if a gate component separates on subdivision. The graph is simple and bipartite, and deleting a marked segment of the feedback edge leaves a DAG. Weights stay polynomial. NP membership is immediate by checking chosen arcs at every vertex. QED.

## 4. Reproducible small test

The four internal edges AB, BC, CD, AD satisfy a=AB+AD, b+AB=BC, BC=c+CD, CD+AD=d. Enumerating all 256 assignments to the eight bits gives multiplicities 1,1,1,1,2,1 for port words 00→00,01→10,10→10,01→01,10→01,11→11 respectively (order c,d). Enumerating the ordered-track transitions for ratios 2,4,8,16 leaves exactly the compatible output (all heavy leaves equal, single moving light bit correct) for each of four input words. The extension to all ratios follows by the finished-leaf argument, not finite extrapolation.

## 5. Connections from the atlas

* [Guarded ternary Ferrers / 998001 chart](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md): the three codes and fixed separator keep a named block origin, and dropping it loses the side-exchange inverse. Here expanding a binary carry tree keeps a whole repeated-word mark, not an unlabelled unit count.
* [Four-ending tetrahedral current](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md): the dual height decomposition and ghost ending show why projected conservation cannot replace the marked port; the present unequal-weight cut recovers the missing port exactly.
* [Rule30 vertex-67 physical seam pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): the folded right prefix alone leaves a phase ambiguity; an actual cross-seam arc kills it. Here equal local switch signatures alone leave a permutation ambiguity; the final merge kills it.
* Euler's [dual face-height formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797967101404939) now inherits NP-hardness on the duals of these planar cubic instances, with the nonzero feedback jump pinned. The constraint remains an intersection of congruence and inequality, not either system by itself. This also gives a precise finite distinction between degree-two transport and degree-three carry in the older Moore graph/tiling language. No result about Moore graph existence, Gilbreath prime adjacency, or PH noncollapse follows from this reduction.
