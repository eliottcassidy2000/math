# Planar bipartite hardness at the carry threshold for radix at least three

This extends the [sharp pure-radix degree threshold](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7) and [width-two versus width-three theorem](https://github.com/eliottcassidy2000/math/commit/52e065c660c36e021afd2844a0c4812b041d0fc0). Fix b>=3. Existence of a nonempty balanced selected-arc set with all weights c*b^j is NP-complete even if simultaneously:

* the underlying graph is simple, planar and bipartite;
* maximum degree is b+1;
* every ordinary monochromatic region touches at most three connected carry components;
* deleting one named edge makes the directed graph acyclic;
* weights are polynomially bounded.

Below the degree threshold the earlier monochromatic-cycle algorithm still applies on these subclasses. This refines the exact finite weighted balance model only, not the classical degree-two Moore graph or a claim about arbitrary tournament J weights.

## Planarization by a radix separation at crossings

Start with the earlier nonplanar exact-cover compiler, a directed acyclic network plus one return edge from its collector sink to its supply source. Multiply every weight by b so each can be split one radix step without leaving the allowed denominations. Lay out the DAG in topological order with x-monotone edges; draw the return edge outside the entire forward network. A generic drawing has only transverse pairwise crossings, polynomially many. For an explicit polynomial layout one can use vertical tracks between successive topological vertices, with an adjacent-track swap implementing each needed permutation; no triple crossing is required.

At a crossing of wires with distinct weights U,V, replace the crossing by a degree-four vertex with one incoming and one outgoing arc of each weight. For selected arcs, write the local conservation equation

    U*(x_in-x_out) + V*(y_in-y_out)=0.

Both bracketed numbers lie in {-1,0,1}, and U,V are positive and unequal, so both are zero. Thus the two bits pass independently through the crossing. No path switching in the graph-theoretic sense changes the forced selection equalities.

At a crossing of two wires of the same high weight W, put a b-way split on one wire just before the crossing, and a b-way merge just after it. Route the b parallel strands, each of weight W/b, across the other wire at b distinct degree-four vertices. Each crossing has unequal weights W and W/b and therefore passes its two bits independently. The split/merge forces all strands to be on or off with the original wire bit. One can embed this in a small crossing box using x-monotone strands and distinct crossing vertices. Both new carry stars have degree b+1 and each crossing has degree four, allowed since b>=3.

Every original edge is now a serial concatenation of independently transmitting segments and equal-strand split/merge boxes. Every valid selection of an original edge has a unique lift; every balanced selection in the planar graph gives an original edge bit, with the same endpoint conservation equations. Therefore the transformation bijects solutions, including zero. The ordinary nodes originally present retain degree at most three or are eligible gates. The new ordinary crossing sites have at most two incidences *per weight level* even though their total degree is four. All arcs of the forward network remain x-monotone, so deleting the outside return edge still gives a DAG. At most a fixed b strands are added per initial crossing and no extra-large weight is needed.

## Simultaneous width-three and bipartite preparation

Apply the [wire buffer](https://github.com/eliottcassidy2000/math/commit/52e065c660c36e021afd2844a0c4812b041d0fc0) to every planarized edge, scaling all weights by b once more if needed. It replaces one edge by a split and merge joined by b parallel routes, of which one is direct and the others have private degree-two interiors. This fits in the embedded edge's narrow strip, so preserves planarity. It again bijects all selections. After deleting eligible gates, each original ordinary site is isolated in its weight layer: at most three ports for an old selector, at most two per weight for a crossing site. The buffer intermediate sites touch only one connected carry component. Thus the width is at most three.

Finally subdivide every edge once by a new ordinary vertex, retaining its weight and direction on both pieces. The balanced selection is unchanged because degree-two equal-weight sites force equal bits. The graph becomes bipartite (old vertices versus new subdivision vertices). Although adjacent gates can split into separate gate components at this last step, the width bound is preserved: every prior ordinary site was isolated after gates were deleted, so its new region is just its little subdivision star, with the old number of gate incidences at that weight. Each former direct gate-to-gate edge becomes a singleton region with two ports. The intermediate route sites have at most two ports. Max degree is unchanged. Removing a high segment of the buffered return edge still gives a DAG. Every step preserves nonempty versus empty solutions, so the earlier exact-cover reduction proves NP-hardness with all the stated restrictions. Verification of a selected circulation is polynomial.

The construction specifically needs the allowed degree-four crossing. For b=2 at threshold degree three, this planarization does not work; planar subcubic pure-dyadic hardness is not asserted. This is an explicit mathematical distinction between degree-two/three and degree-three/four/five transport, rather than an analogy inferred from shared numerals.

Archive mechanisms from the current pass: the [March invariant hunt](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd), [prime-layer cut code](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), and [global ternary Golay sign](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivate separating the named scale from the geometric crossing: two projected paths can cross without sharing a Boolean degree of freedom.
