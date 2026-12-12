# Erdős #151: the exact odd-block test for universally extendible links

**Partial result.** Let L be a finite graph in which each block is bipartite or is a simple odd cycle. Use the usual blocks, including bridges and isolated vertices. Every red/blue edge coloring of L without a monochromatic triangle extends over a new vertex adjacent to all of L **if and only if each connected component of L has at most one odd-cycle block**.

This extends the butterfly obstruction from the [five-link result](https://github.com/eliottcassidy2000/each-problem/blob/4c32b7dca299bcafe2333dcfeccca56370aa5403/erdos-151/five-link-extension-obstruction.md) to arbitrarily large links in this block class. In particular it applies to every cactus, and permits arbitrary bipartite blocks rather than just even cycles. It does not assert that any link outside this class is obstructed. Here "extends" keeps all given edge colors; it is the local extension question behind [Bikov's marked vertex sets](https://arxiv.org/pdf/1604.03716), not the unrestricted clique-transversal conjecture.

## One odd block can be colored first

The new spoke colors are vertex labels on L. An edge of color c forbids labeling both endpoints c. Opposite vertex labels therefore always satisfy an edge, whether it was precolored red or blue.

Root each component's block-cut tree at its sole odd cycle if it has one, or at any block otherwise. An odd cycle permits a spoke coloring: choose one edge and give its endpoints the same label opposite that edge's precolor, then alternate along the remaining even-length path. Every other block is bipartite. When processed outward it has at most one vertex that already has a label, namely its attachment to its parent. Choose the bipartition colors to match that single label. This colors all spokes without a monochromatic triangle. The construction does not rely on the size of the odd cycle or the size or density of a bipartite block.

## Two odd blocks realize a contradiction

An odd cycle with a distinguished vertex a can force either spoke color at a. To forbid c at a, start at a and precolor consecutive edges c, opposite(c), c, and so on; because the cycle is odd the last edge is also c. If a is given c, each edge around the cycle successively forces the next label to be opposite its preceding label, and the last edge contradicts the initial label. This precolor has no monochromatic triangle, including in the length-three case.

Pick two odd-cycle blocks in one component and a shortest path between their vertex sets, with endpoints a,b. If the blocks meet, their sole common vertex is both a and b and the path has length zero. Otherwise the path meets each endpoint cycle only at its endpoint. Prescribe one forced color at a. Precolor the connector edges starting with that forced color, then alternating. In any extension the connector now successively forces labels all the way to b. On the second odd cycle force the opposite of the implied label at b. No extension exists.

The partially assigned edge colors extend to a valid red/blue coloring of L before the new vertex is inserted: a triangle is contained in one odd-cycle block of length three; any untouched triangle can be colored nonmonochromatically, and if the connector touches one it uses at most two consecutive edges of different colors. The endpoint cycles are already valid. Thus this is an actual failure of arbitrary precolor extension, not merely inconsistent spoke prescriptions. For adjacent equal endpoints and two triangular blocks this reduces exactly to the two-colored butterfly.

## Back to the four-clique seam

One may replace the five-vertex link test in the [four-clique reinsertion proof](https://github.com/eliottcassidy2000/math/commit/706dcd41986a6bb412a276265428896b1cd0dff0) by this size-independent condition: the four exterior neighbor sets are disjoint, and in every corner's exterior link each component has only bipartite blocks and at most one odd-cycle block. Color the four outside stars separately. No triangle can contain two clique corners and an outside vertex because the neighbor sets are disjoint. Color the clique itself by a matching and complementary cycle. The block condition is preserved under induced restriction, so it can be checked before a recursive deletion of four-cliques. This does not show the disjointness or the block condition at the next Ramsey jump; those are global structural tasks.
