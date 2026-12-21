# Exact articulation law for an arithmetic language cut

[Riemann's degree-one peel](https://github.com/eliottcassidy2000/math/blob/4bc9675b5c32ab495f7751b7cc648e104a6cfba8/research/riemann-gilbreath-peak-exact-fresh-width-2289-leaf-reduction.md) computes width 2289 on the real wheel fixture. Here is an exact extension to articulation seams even when neither side has any leaf. It uses the [atlas's marked matching rectangles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and distinguishes sharing a cut vertex from sharing an edge in a covering rectangle.

Let G be the bipartite compatibility graph of a finite nonempty prefix/suffix cut, and write beta(G) for the minimum number of all-positive rectangles covering it. Treat each bridge edge as a separate block. Write B for the set of biconnected edge blocks and X for the articulation vertices. Then
```
beta(G) = min_{S subset X} ( |S| + sum_{H in B} beta(H − S) ).
```
The subtraction removes selected vertices and their incident edges within H. Every selected articulation buys its full star once, across every block. Residual rectangles are constructed within their own blocks.

Proof: a rectangle with two or more vertices on both shores is a 2-connected complete bipartite graph, so it lies in a single block. A rectangle spanning blocks is therefore a star at an articulation. Enlarge every such star in an optimal cover, with S the centers; merge repeated centers. Trim S from all remaining block-local rectangles. This gives the lower bound by the displayed cost. Conversely buy full stars at S and cover each residual H−S, giving the upper bound.

## Transfer along the block-cut tree

This is a tree optimization, not an exponential search over all articulations. At an articulation keep two costs (star purchased or not); charge the purchase once and add the children's conditional costs. At a block, with parent status fixed, minimize the residual block rank plus the child-articulation costs over selections of the child articulations in that block. Hence only the maximal number of marked articulations *inside a block* can cause exponential state enumeration. The algorithm also works after leaf peeling, or with exact small residual solvers. If every block is itself a rectangle, the block update is linear in its number of incident articulations: pay 1 unless one whole shore is removed. Compare three cases: pay 1 and make independent cheapest purchases, force removal of the left shore, or force removal of the right shore. A shore with a nonarticulation vertex cannot be removed by purchases. In the first case paying 1 even if a shore happens to be empty does not affect the minimum since then a forced-removal case is at least as good.

## Sharp contrast with a bridge star

A center with t bridge blocks yields width one rather than t: buying its star makes all t residual ranks zero. By contrast a book of t>=2 copies of K_(2,2) meeting at one common vertex is leafless and has exact width t. The common star empties no block and cannot save a rectangle. More generally in a connected graph whose blocks are complete bipartite with both sides of size at least two, the number of blocks is already optimal. The block-cut tree is acyclic, so if a chosen S empties both or one shores in b blocks, each emptied block has at least two incidence edges in the forest induced by its chosen articulation vertices and the emptied blocks. Hence 2b <= |S|+b−1 whenever b>0; purchasing stars cannot improve the unmodified cover. The tree computation is useful for mixed bridge and nontrivial blocks and for blocks whose residual rank falls without becoming zero.

A genuine leafless saving is a book of t six-cycles sharing exactly one vertex. A single C6 costs three rectangles: it is C4-free, so all rectangles are stars, and a three-edge matching certifies three. Deleting the common corner leaves a five-vertex path, costing two by the same argument. The block formula gives min(3t,1+2t), despite the absence of any leaves. This is the smallest cycle length that exhibits this saving; in the square book the cost is unchanged.

Checked the general formula on all 4,096 labeled 3-by-4 compatibility boards by independent full rectangle-cover DP and Tarjan block decomposition.

This is a local cut optimization, not an improvement in the 2,909 global peak or sieve cutoff.
