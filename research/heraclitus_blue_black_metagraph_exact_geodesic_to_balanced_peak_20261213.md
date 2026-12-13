# Exact shortest blue/black walks to the maximum-triangle layer

Use the literal marked complement lines of [THM-785](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md): select a directed Hamilton path and flip every other arc, then project to the merged metagraph (tournament isomorphism and converse). Either blue or black is permitted, exactly as in the physical line graph. This gives an all-order shortest walk from **every** node to the set of most cyclic nodes.

If the outdegrees of T are d_v and n=2k+1, the distance to the balanced (regular) layer is
```
L(T)=Σ_v max(d_v−k,0)= (1/2)Σ_v |d_v−k|.
```
If n=2k, put A=Σ_v max(d_v−k,0) and B=Σ_v max(k−1−d_v,0). Then its distance to the balanced (near-regular) layer is **max(A,B)**. Both formulas count physical lines, not one-arc flips. The minimum is over the whole balanced layer; it is not a distance to every specified balanced node.

## Why a physical line transports just one score unit

For a directed Hamilton path P with start s and end t, complement off P and then take the converse. This is exactly reversal of the n−1 arcs *of* P, and it ends at the same merged class as the physical line. Every interior vertex retains its score; s loses one and t gains one. Thus on the merged quotient each line acts, up to converse and relabeling, by transferring one score unit. Both potentials above are invariant under isomorphism and converse (the even case swaps A and B). Each decreases by at most one per line. The balanced layer has potential zero, proving the lower bounds.

For the matching walk use [Thomassen's extreme-endpoint Hamilton-path theorem](https://doi.org/10.1112/plms/s3-45.1.151), stated as [Theorem 3.3 in Bondy's handbook chapter](https://api.pageplace.de/preview/DT0400.9780080933849_A23543816/preview-9780080933849_A23543816.pdf#page=42): some directed Hamilton path starts at a maximum-outdegree vertex and ends at a minimum-outdegree vertex. These vertices are not prescribed individually. Choose this line whenever unbalanced. In odd order the max is above k and the min below k, so L drops by one. In even order if both deficits are positive, both drop by one. If only A is positive, the minimum is k−1, and transferring one from the maximum to it drops A without creating B; the other case is symmetric. Thus this walk always decreases its potential by exactly one. By the triangle formula from THM-785 the gain is max(d)−min(d)−1>0 at every step, so a geodesic can also be taken strictly uphill in cyclic triangles.

## Exact staircase starting from transitive

From the transitive node the extreme-pair score walk is independent of all choices of paths. Stage j, for j=1,…,floor((n−1)/2), consists of **j consecutive lines each adding n−2j cyclic triangles**. Initially the two extremes occur once. After processing j lines they and the next inner values combine into multiplicities j+1 at the next extremes, until the balanced layer is reached. Thus the total length is
```
(n²−1)/8  for odd n,
n(n−2)/8  for even n.
```
For example n=7 gives the increments 5,3,3,1,1,1 and heights 0,5,8,11,12,13,14. This proves all orders for a walk reaching some extremizer, without requiring a particular color word.

## Why the topology spectrum takes a shortcut

The [cut-set theorem](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4953-every-metagraph-line-joins-a-strong-closed-end-to-an-open-end-whose-cut-set-is-counted-exactly-blue-lines-join-only-eternally-blue-values-fibres-1-3-5-carry-1-n-2-5n-15-lines.md) says every literal line has a strongly connected end. On a nonstrong end the start and end of its spine lie in different extreme components; its flux d_s−d_t−1 counts the interior vertices plus the first component's local outdegree and last component's local indegree, so is positive for n≥3. Thus every strict uphill line walk from transitive collapses reachability to the indiscrete core on its first move and stays there. It can still make quadratically many further score steps. The topological quotient measures component identification, not distance along the blue/black walk. Reachability opens at the transitive end are the suffix chain; forgetting their order and retaining only component unions instead gives the discrete partition topology. These two topology conventions should not be identified with each other or with the usual topology on a real interval.
