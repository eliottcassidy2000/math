# Exact mixed-triangle budgets persist under leaf extension

A mixed triangle meets both the k-root shore and the m-leaf shore. Its binary measurement is the XOR of its three edge differences. The inputs are edge differences modulo cuts; distance is the minimum report weight of a nonzero switching class (a bank that fails to distinguish a class has distance zero).

**Theorem.** For m≥k≥d≥2, write B(k,m,d) for the minimum distinct query count at distance at least d. Then
```
B(k,m+1,d) ≤ B(k,m,d) + dm.
```
The excess above d[binom(k,2)+binom(m,2)] cannot increase. Hence [Euler's sharp prime-shore result](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) extends to every integer m at or above its first qualifying prime. For k=3 and d=2, an exact seed on m=3 shows that the lower bound is attained at *every* m≥3, including m=4 and all composite widths.

## The growth rule

Keep the old bank. Add a new leaf v and choose a bipartite d-edge-connected graph J between the roots and the old leaves with every old leaf of degree d. For each edge r–i in J read the triangle (v,r,i); exactly dm new triangles are read. A difference with nonzero restriction to the old vertices already produces d nonzero reports there. Otherwise switch so that every old edge difference is zero. The remaining differences are bits on the star of v. Each new report is the XOR of its two endpoints' bits, so a nontrivial new star costs at least d reports by edge connectivity. If the star is constant, it too is a switch. This lifts the anchored cut of [Kaczynski's Harary repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) from a single missing row to an entire new vertex.

For the graph J, take k old leaves in a core, and join root r_i to leaves l_i,…,l_(i+d−1) with indices modulo k. The graph is connected, d-regular, and vertex-transitive via simultaneous shifts and the side-swap r_i↔l_(−i). Here is a short edge-connectivity proof. If the minimum cut size λ<d, take a smallest shore of a minimum cut of size at most half the graph. A translate that overlaps it but is different yields a strictly smaller minimum shore by cut submodularity: the intersection and union are nonempty proper sets. Thus translates partition the graph. For a block of size s, each vertex has the same positive external degree t by transitivity, and λ=st. This forces s<d, but t≥d+1−s then gives λ≥s(d+1−s)≥d, a contradiction. Give every other old leaf any d distinct root neighbors: a cut that splits the core costs d already, and a nontrivial cut keeping the core intact separates at least one of the added vertices from all d neighbors.

The lower bound is the same-shore single-edge flip: each of the two shores' edges must appear in d reports, and each mixed triangle covers exactly one such edge. If the old bank is sharp, the count remains sharp, and a same-shore edge flip witnesses exact distance d.

## Six-vertex seed and replay

Roots 0,1,2; leaves 3,4,5. Take
```
013 014 024 025 034 045 123 124 134 135 145 235
```
The sum of its twelve rows is zero (every edge occurs evenly). Gauge the star of 0 to zero. The first six rows directly read edges 13,14,24,25,34,45. Then row 124 reads edge 12 after subtraction, 123 reads 23, 145 reads 15, and 135 reads 35. These are all ten edge coordinates in the gauge. Thus every nonzero word has positive even weight and distance is at least 2, with equality from any same-shore edge. The twelve counts are not just an occurrence at the prime-width threshold: induction establishes 2[binom(m,2)+3] for every integer m≥3.

Independently enumerated all 2^18 possible mixed banks on the six vertices and all 2^10−1 nonzero inputs as needed for each tested bank. Of sizes 12, 13, and 14, the numbers with distance at least 2 are 138, 648, and 918 respectively. (The complete enumeration in those sizes sorts the input supports by size before early exits.) This is an extremal measurement result; it does not extract rational elliptic-curve points or establish any new volume estimate.
