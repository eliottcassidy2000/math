# First surplus Hamilton domino counts from marked ribbon cycles

December 10, 2026. Extends the [minimum-budget count for nonunit progression seams](https://github.com/eliottcassidy2000/math/commit/71c985d8f4d8c9fb22615896cd79701a0171dc22). After absorbing all prescribed pure rotations into the remaining step \(w\), take \(q\ge3\) cyclic sites and \(B\ge1\) labeled balanced layers. Each layer is a matching of adjacent physical swaps. The closing permutation is \(\rho_w M_B\cdots M_1\). Write \(c=\gcd(q,w)\), \(h=q/c\), \(n=hB\). The minimum possible domino budget is \(c-1\), possibly unsupplied; the first parity-allowed surplus is \(c+1\). Below we give its exact count, separating all possible support types. No assumption that \(w\) is a unit is needed.

## Expand time into ports, then contract a tree

Give each physical site a port at each layer. Before applying swaps, follow the layers in order at that site, then wrap by \(\rho_w\). Its base permutation \(\sigma\) has \(c\) cycles. A swap in layer \(j\) transposes its two ports at that layer (the ports are incoming at their layer), so the total swap permutation \(\alpha\) on ports is a product of disjoint transpositions even if two distinct layers use the same physical site. The cycles of \(\alpha\sigma\), counted by their return to one layer, are precisely the cycles of the closing permutation. Suppress inactive ports to get an orientable ribbon multigraph: the vertices are the original rotation cycles; the edges are the dominoes; and cyclic orders at vertices follow \(\sigma\). Isolated vertices count as separate faces. For a connected graph with \(m\) dominoes and \(F\) faces, \(c-m+F=2-2g\) by the [ribbon Euler identity](https://faculty.cst.temple.edu/~dfuter/research/Jones-ribbon-graph.pdf#page=3).

More generally, contract any spanning tree of the quotient ribbon graph, retaining the circular order of the remaining \(2(m-c+1)\) ports. Contraction glues the two vertex disks along the band of each ordinary tree edge and preserves the boundary cycles. The original closing permutation is Hamilton exactly when the quotient graph is connected and the alternating chord-interlacement matrix on the \(m-c+1\) remaining edges is nonsingular over \(\mathbf F_2\). Indeed this is [Cohn–Lempel](https://doi.org/10.1016/0097-3165(72)90010-6) on the single vertex after contraction. This proves that the test is independent of tree choice, even when the chronological order of overlapping physical swaps matters. At the first surplus there are just two chords, which must alternate.

## Exact first-surplus counts for \(c\ge2\)

For \(c\ge3\), the quotient edge types form a cycle. A connected support is either a path (omits one edge type) or the whole ring. Read \(c=2\) as a two-edge ring with parallel types. Let \(v=w/c\pmod h\) and define \(\delta=B(v^{-1}\bmod h)\) if \(h>1\), \(\delta=0\) if \(h=1\). Every fixed edge type carries an order-preserving identification of the \(n\) ports on its two endpoint cycles. Along a quotient path choose coordinates to make every such identification the identity. Going around the entire ring, however, shifts physical lift by \(+c\), so it shifts the indexed port order by \(\delta\) (reversing seam direction gives \(n-\delta\) and does not affect the count).

1. **Path with one tripled type.** Ignore or contract the bridges. At the two ends of a triple parallel edge the same-type identification preserves the cyclic order, so the three labeled darts are in the same cyclic order at both ends and the ribbon has one face. For each omitted type and each position \(i=1,\ldots,c-1\) of the tripled edge in the path, put \(t={\bf1}_{i>1}+{\bf1}_{i<c-1}\). Its count is
   \[
   \binom n3 (n-3)^t(n-1)^{c-2-t}.
   \]
   Choose the three ports first. Each of its adjacent single edges avoids those three ports; farther edges each avoid one.

2. **Path with two doubled types.** Separated doubled edges never work: after removing bridge tails the two annular pieces lie on opposite ends of a bridge path, so their chord ends do not alternate. If the doubled edges are adjacent, their ports must alternate at the common vertex; contracting one copy of each edge gives exactly that two-chord test. For each omitted type and each position \(i=1,\ldots,c-2\) of the first doubled edge put \(t={\bf1}_{i>1}+{\bf1}_{i<c-2}\). The count is
   \[
   2\binom n4 (n-2)^t(n-1)^{c-3-t}.
   \]
   Choose a four-set of ports at the common vertex, then use either of its two alternating assignments to the labeled edge types. Each outward tail avoids two ports once, then one at each next edge.

3. **Whole ring with one doubled type.** The two copies and the complementary path are three routes between the same endpoints. The two cyclic orders of those three routes must agree: contracting internal degree-two vertices reduces to the three-parallel-edge test. For each choice of doubled type, let \(A\) be the two ports it uses at one end, paired to their translates by \(\delta\) at the other. The path must choose corresponding cyclic open arcs between the two ports. Summing both arcs for each unordered \(A\) is the same as summing all directed open arcs \(I\) with lengths \(0\le j\le n-2\). The transfer between the two end ports of the path is \((J-I_n)^{c-2}\), since successive single edges cannot reuse a port. Its value for an arc of length \(j\) and its translate is
   \[
   (-1)^{c-2}\big((j-\delta)_++(j-(n-\delta))_+\big)
   +\frac{(n-1)^{c-2}-(-1)^{c-2}}{n}\,j^2.
   \]
   This follows by projecting the transfer onto the constant line and its complement; the two positive parts give the cyclic intersection size. Sum over the \(n\) starts at each length. When \(c=2\), the path uses one edge and the transfer is the identity, as required.

Multiply the respective position sums in 1 and 2 and the result in 3 by \(c\) for the choice of omitted or doubled ring type. Their sum is the exact first-surplus coefficient. Empty position sums and the \(n=1\) coefficient are zero. In cases 1 and 2 a term with insufficient available ports is zero, and a zeroth power is one. There are no other connected supports at \(c+1\).

## One initial cycle: a labeled quadratic

The two cross-layer coefficients also appear in the concurrent [marked seam likelihood calculation](https://github.com/eliottcassidy2000/math/commit/fa583c91db9346e9850daa5c2079dbee61a77f2c); here they are collected in the layer-weight polynomial.

If \(c=1\), let \(\ell=\min(w^{-1}\bmod q,q-(w^{-1}\bmod q))\). In the rotation order, physical dominoes are the chords \((a,a+\ell)\). Two disjoint chords alternate exactly when their starts have circular distance strictly below \(\ell\). In one layer this gives \(q(\ell-1)\) unordered legal pairs. In two *distinct* layers, fix the first chord \((0,\ell)\). Its transposition splits the sites into arcs \([0,\ell-1]\) and \([\ell,q-1]\). The second chord merges them if it is one of the \(2(\ell-1)\) disjoint interlacing chords, the same chord again, or exactly one of the two other chords sharing an endpoint. This gives \(2q\ell\) choices for each ordered-in-time pair of labels. With weight \(\xi_j\) per domino in layer \(j\) the resulting coefficient is
\[
 q\left[\ell\left(\sum_j\xi_j\right)^2-\sum_j\xi_j^2\right].
\]
In particular the unweighted value is \(qB(B\ell-1)\). This distinction would be lost by identifying all uses of a physical site before expanding the layer labels.

## Replay and geometry

Exhaust all cycle matchings at \(3\le q\le10\), all \(0\le w<q\), and \(B=1,2\), also \(B=3\) for \(q\le8\). Select tuples with exactly \(c+1\) swaps, form the permutation directly by compiling the swaps before the wrap, and compare its orbit size at site zero to the tests. Checked **49,195** tuples, of which **21,658** were Hamilton. For the **57** parameter triples with \(c\ge2\), each of the three formulas was also compared separately to the number of Hamilton tuples of that type. Examples of checked classes across the replay: 4,816 path triples all pass; 7,404 separated doubles all fail; 1,428 of 4,284 adjacent doubles pass; and 6,242 of 7,826 whole rings with a doubled type pass for \(c\ge3\).

The exact **3→5** case here is \(c=4\): a minimum three-edge path on the quotient square is contractible, and at five edges the two surviving ribbons must form a handle. The quotient is the boundary of a square in the square tiling; the competing triangular, square, and hexagonal ring drawings use \(c=3,4,6\) and the same proof, not a change in the lattice of lifts. This is a geometric proof of the seam count, **not** a proof that planar tilings generate Platonic solids or that the Petersen graph arises by adding two dominoes. For that separate geometric bridge see the [five octahedral facets and their three diagonals](https://github.com/eliottcassidy2000/math/commit/871e7ce) and the [five inscribed cubes](https://github.com/eliottcassidy2000/math/commit/5a568890). Here, as in the [marked Tate lift trees](https://github.com/eliottcassidy2000/math/commit/dda87acca196578a40cdc60a03333fa98d72de56), counting matches without the intermediate marks loses actual continuation data; neither calculation is an absolute shtuka.
