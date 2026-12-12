# A seven-vertex separator controls every induced embedding of the augmented Rule 30 cone

2026-12-12. Upgrade the [intrinsic parity carrier](https://github.com/eliottcassidy2000/math/blob/07f43a826e2e8782743df7698ec04a4ac33d17ff/05-knowledge/results/euclid_rule30_universal_carrier_rigid_or_prescribed_rotations_20261212.md) so that **every** induced embedding between carriers preserves the interior physical cone, fixes all six separator marks, and is layerwise on the *entire* exterior. This removes the fixed-separator and eventual-tail qualifications of the [five-separator classification](https://github.com/eliottcassidy2000/math/blob/7979c571ab981ebac14108a5dabe2bf1abdd0deb/05-knowledge/results/euclid_rule30_universal_carrier_induced_embedding_monoid_20261212.md). One consequence is a continuum of pairwise elementarily inequivalent, pointwise-first-order-definable limits that are nevertheless pairwise induced-biembeddable. Every one contains the same intrinsically defined physical Rule 30 graph and retains every finite odd-start shortcut-Collatz parity word along its odd-order tower.

## A rigid prime separator of dichromatic number three

Let \(J\) have vertices \(0,\dots,6\) with outgoing lists
\[
\begin{array}{c|l}
0&3,4,5,6\\
1&0,2,5\\
2&0,3,4\\
3&1,5,6\\
4&1,3\\
5&2,4,6\\
6&1,2,4
\end{array}
\]
It is strong by the spanning cycle \(0,3,5,6,2,4,1,0\). Degrees fix 0 and 4; directions to those two split the other vertices into singletons and the ordered pair \(\{5,6\}\), proving rigidity. It is prime: for each unordered pair in lexicographic order, successive rounds of distinguishing closure reach all seven vertices in
\[
 (2,3,2,2,2,2,2,2,2,2,2,1,2,2,2,3,2,2,2,2,3)
\]
rounds. Its only transitive subsets of size at least four are \(0234,0356,0456,2456\); their complements are directed triangles. It therefore cannot be partitioned into two transitive sets. It can be reached retaining the physical vertex 0 along the strong odd chain \(\{0\}\subset\{0,1,3\}\subset\{0,1,2,3,4\}\subset J\). In the order-five stage the cycles \(0,3,1,2,0\) and \(0,4,1,0\) meet and cover its vertices.

Use \(J\) as the separator, replacing 0 by the physical fold as it grows. All outer wrappers and mod-four selectors are unchanged. The intrinsic test now looks for the inclusion-maximal pair-generated module with seven children, exactly one nonsingleton. The pair closure at depth six suffices by the same prime-quotient argument (two initially hit children, at most five further hits, then fill); no exterior gadget has seven children. Thus every physical vertex in the limit remains first-order definable. None of this uses a two-coloring of the augmented graph.

## Full induced classification between any two such carriers

Write \(P\) for the physical fold. It has two transitive wings and no proper infinite module, as in the five-separator analysis. Use a dedicated nontransitive exterior child per campaign (for instance the rigid five-point completion of a triangle). This supplies the disjoint three-color obstructions of the earlier tail argument, so every induced embedding from one such carrier into another is layerwise on a sufficiently late exterior tail.

Take one sufficiently late source layer and one vertex from each of its opposite children. Every physical vertex lies in a directed triangle with this pair. In the target those two images are in a single known layer, and all vertices forming a directed triangle with them lie strictly *inside* that layer. That inner prefix consists of the infinite physical fold and finitely many nonphysical vertices. Thus the image of \(P\) contains infinitely many physical vertices. If it contained an exterior vertex as well, its intersection with the target physical module would be a proper infinite module inside its image, impossible. Hence \(P\) maps into \(P\).

Take any one physical point and the six separator markers in the source. They form a copy of \(J\). Its image cannot cross an outer wrapper: a prime tournament of order seven cannot occupy several children of a three-way quotient, since one nonempty child would be a nonsingleton proper module. It cannot lie wholly in the target physical fold, by the two-color obstruction. Since one image vertex is physical, the intersections with the physical block in the separator must be **exactly one vertex**, again by primeness. The other six are exactly the six target markers. They are fixed individually by rigidity of the quotient \(J\).

Now take one of these fixed markers as the reference vertex. Opposite children of each source layer form a cycle with it. An image cycle cannot place both exterior vertices in the physical block, because that marker has uniform contacts to the block; no unused separator marker is available by injectivity. It follows that every layer maps into the two corresponding sides of one target layer. The increasing order and the induced maps of the two finite children follow from the same triangle test and across-layer arc directions as before.

Conversely, an arbitrary induced self-embedding of \(P\), the identity on the six markers, any strictly increasing injection of layer indices, and any induced embeddings of the corresponding finite children extend to a carrier embedding. Uniform module contacts and the layer order specify all cross arcs. This is an exact classification; it does not assert that the pure physical \(P\) has or does not have an infinite-complement induced self-embedding.

## A continuum in one induced-biembeddability class

Keep the carriers pointwise definable by completing every temporary directed-triangle selector. Always thicken the same side of a wrapper, so the other side is a singleton. Add a mandatory rigid five-vertex child in one exterior layer per campaign and encode the chosen bit in another dedicated layer by deciding between the transitive triple and the rigid five-vertex child. Again the encoded layer indices do not depend on the bit: the completions add vertices inside a layer, not layers. The same wrapper-sweep calendar thus makes the bits first-order readable. All finite exterior child types used in the completed carriers (singleton, transitive triple, rigid five-vertex child) embed in that mandatory five-vertex child. In the explicit gadget from the preceding note, \(4,3,1\) is a transitive triple.

Given two bit sequences, use the identity on the common \(P\) and separator markers, and send consecutive layers of the first carrier to successive mandatory layers of the second using these finite embeddings. Reverse the roles to obtain an embedding back. Different sequences are elementarily inequivalent, by their first differing dedicated layer. All changes use \(+2\) moves and a constant number of extra steps per bit-depth campaign. Thus neither the physical CA nor its finite Collatz readout distinguishes these theories, but ordinary induced embeddability identifies all of them.
