# Planar cubic pure-dyadic circulation hardness: a vacancy crossover

This closes the b=2 exception in [the planar carry-width theorem](https://github.com/eliottcassidy2000/math/blob/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7/research/kaczynski-planar-bipartite-pure-radix-width-three-hardness.md). For every fixed radix b≥2, existence of a nonempty selected balanced circulation is NP-complete even on simple planar bipartite digraphs of maximum total degree b+1, pure weights c b^j polynomially bounded, ordinary monochromatic interface width at most three, and a single feedback edge. The improvement is a planar subcubic crossing box. This is the weighted balance relaxation, not a hardness assertion about realizable tournament J tables.

## Unequal crossings without a degree-four vertex

Let the two wires have weights W=m w, w, with m=b^r≥2. In a rectangular box, the W input enters above the w input; the w output exits above the W output. Split the W input by a full b-ary tree into m parallel tracks of weight w; merge the bottom m output tracks by the reverse tree. Thus at the interior left boundary occupancy is (x,...,x,y), and at the right it should be (y,x,...,x) where x,y are the two input bits.

The elementary adjacent move from track i to adjacent track j is planar and subcubic: put a split vertex on track i, a merge vertex slightly later on j, and a directed diagonal of weight w between them. The two straight tracks remain. Every arc points forward. It permits two straight bits, or moving one selected bit from i to j when j is vacant. No other condition is needed. Each vertex has three equal-weight incidences and satisfies the ordinary equation a=b+c.

Use the following fixed concatenation of 2m move boxes:
* for i=m,m−1,...,1, allow move i→i+1;
* for i=m,m−1,...,1, allow move i+1→i.

For x=1,y=0, make all moves in the first sweep and none in the second: the vacancy walks up through the occupied block. For x=0,y=1 make only the second sweep: the one occupied track walks up. For x=y use only straight tracks. All four input words therefore have lifts.

Conversely summing balance over every internal vertex of the box gives W x+w y=W x'+w y'. Since W≠w and all four bits are binary, x=x', y=y'. This holds regardless of which intermediate routing was selected. In an acyclic box all-zero boundary cannot hide any nonempty circulation. Notice that token identity can change when both wires are active: no physical crossing of labelled paths is needed. The unequal weights, not particle provenance, preserve the two named bits.

The box has O(m) move vertices and O(m²) straight subdivisions if drawn on m+1 explicit tracks, plus the two b-ary trees. Even if weights are written in binary, the earlier hardness instances have polynomially bounded normalized weights, so all ratios m are polynomial. This suffices for the reduction; we do not claim a logarithmic-size crossover for arbitrary huge ratios.

## Equal weights and planarization

Globally multiply all original weights by b. At an equal-W crossing, split one wire into b parallel strands of weight W/b, pass the other W wire across the strands one at a time using the preceding unequal box with m=b, then merge the strands. Every split and merge forces all strands to equal the parent bit; every unequal box preserves each individual port bit. The construction fits the crossing rectangle, with each small box occupying a distinct local crossing of the routed tracks. All arcs have a left-to-right topological ordering.

Use the original polynomial-size x-monotone drawing of the hard DAG, with its feedback edge outside. Replace each crossing by the corresponding planar box. Every legal original selection has at least one lift, and every planarized selection descends to an original selection by the equal boundary bits. Nonzero is preserved in both directions, including the all-off case, because the boxes are acyclic. This is a decision reduction, not a parsimonious counting reduction: there can be additional interior routing choices.

Now apply the previous adjacent split/merge wire buffer to every edge and subdivide each edge once for bipartiteness. All old ordinary vertices have total degree ≤3 (including our equal-weight move vertices). Each resulting monochromatic ordinary region is an isolated star or degree-two route, incident to at most three eligible-gate components, whether or not subdivision separates an adjacent pair of gates. The maximum degree is b+1. Planarity and acyclicity after deleting one named feedback segment are preserved. The NP-hardness source is the exact-cover compiler in the prior [width-three proof](https://github.com/eliottcassidy2000/math/blob/52e065c660c36e021afd2844a0c4812b041d0fc0/research/kaczynski-pure-radix-interface-width-two-three-hardness.md). Membership in NP is immediate. The width-two 2-SAT theorem and the monochromatic-cycle algorithm below degree b+1 remain valid, hence both thresholds now hold under simultaneous planarity and bipartiteness even at b=2.

At m=2 the three-track sweep is 2→3,1→2,3→2,2→1. The four inputs 000,110,001,111 are routed to 000,011,100,111 respectively. The two nontrivial cases use disjoint halves of the same sweep. This is an explicit small certificate; the general proof uses the vacancy walk, not a finite check.

## Cross-session mechanisms

* [Open-leg Smith chunk transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md): resolve a large marked mass into prime-power chunks before transporting, then recover the marked boundary budget. Here splitting gives equal lanes; the final sum is injective on two unequal-weight bits even though individual lane names are disposable.
* [Guarded Fibonacci computation](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): the vacant slot plays the role of the guard. Local adjacent moves can transport its address reversibly without asking every occupied slot to cross another occupied slot. The two conditional sweeps are a finite tape update, not a halting theorem.
* [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): summing over an internal region cancels all intermediate signed currents exactly. In this crossing the two terminal coefficients make that conserved read injective; equal coefficients would permit a false swap. This gives a precise positive use of the marked weighting missing from an unweighted prime-ending loop, not an assertion about prime adjacency.

In the [dual face-height formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797967101404939), the construction means that congruence constraints and directed height inequalities together retain NP-hardness even for a triangulated local dual (cubic primal). No individual degree-four crossing is needed. Any attempted exact polynomial algorithm in the binary-degree-three plane case must use extra structure beyond planarity and the stated width-three condition, unless P=NP.
