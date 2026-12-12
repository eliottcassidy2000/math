# Triangle degree sums force unbounded book-threshold jumps along subsequences

2026-12-12. This is a transfer between [Erdős #1033](https://www.erdosproblems.com/latex/1033), which maximizes the sum of degrees on a triangle before minimizing over its graph, and [Erdős #600](https://www.erdosproblems.com/600), which bounds the number of triangles through an edge in a triangle-covered graph. Clone a marked triangle in a way that increases every edge's triangle count by at most one. The growth in the edge count is exactly the #1033 statistic plus three.

**Consequence for #600, unconditionally:** for every epsilon>0 and separately in each residue class modulo three,
```
limsup_(N -> infinity) [e(N,3)-e(N,2)] / N^(1-epsilon) = infinity.
```
In particular the first successive-threshold gap has infinite limsup. This does not show convergence to infinity for every N, and does not address the ratio question or the other fixed r.

## Keep the triangle mark, not just the edge budget

Let E_r(n)=e(n,r)-1, the maximum edges among n-vertex graphs in which every edge belongs to between 1 and r-1 triangles, and write g(n)=E_3(n)-E_2(n). Let C(G) be the maximum sum of its three vertex degrees over triangles. The graph operation below works whenever the marked triangle is K4-clean, meaning none of its three edges belongs to a K4.

Give each vertex of the marked triangle a nonadjacent twin. Between any two different vertex groups put the complete bipartite graph if the corresponding original vertices were adjacent. Every edge of the new graph corresponds to an old edge and its common-neighbor count increases by the number of marked vertices in its original common neighborhood. At most one is possible: two marked witnesses are adjacent and, with the original edge, would form a K4 containing their marked edge. The new graph remains triangle-covered. Its edge count increases by sum_(v in T) d(v)+3: one copy of each incident endpoint contribution and one further product term for each of the three marked edges. This works without assuming regularity or disjoint neighborhoods.

In an E_2(n) extremizer every edge has exactly one triangle, so no K4 can occur and every triangle is eligible. Since vertex v lies in d(v)/2 triangles and there are m/3 triangles for m edges, the average marked degree sum is
```
(3/(2m)) sum_v d(v)^2 >= 6m/n.
```
Hence for every n>=3,
```
E_3(n+3) >= (1+6/n) E_2(n) + 3.
```
The exact statistic C(G) in the cloning inequality is the transfer from #1033; its stronger dense-graph estimates cannot simply be applied here because the #600 extremizers are sparse.

## The normalized recurrence forces large same-order gaps

Since (n+3)(n+6) = (1+6/n)n(n+3), the exact integrating factor is n(n+3). Along each residue class iterate
```
E_2(n)/(n(n+3)) <= E_2(n+3)/((n+3)(n+6)) + (g(n+3)-3)/((n+3)(n+6)).
```
The first term on the telescope's far end vanishes by the [Ruzsa–Szemerédi (6,3) theorem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), which gives E_2(N)=o(N²). As a result
```
E_2(n)/(n(n+3)) <= sum_(j>=1) (g(n+3j)-3)/((n+3j)(n+3j+3)),
```
with an infinite right side allowed. If a fixed residue class had g(N)=O(N^(1-epsilon)) for some 0<epsilon<1, the right side would be O(n^-epsilon) and E_2(n)=O(n^(2-epsilon)) on that class. The lower construction below contradicts this, even after adding up to two isolated vertices to match any chosen residue. Values epsilon>=1 follow from the case epsilon=1/2. This proves the stated infinite limsup, not the full limit. The same inequality, with the elementary superlinear construction below replaced by any merely superlinear family, already implies unboundedness of the gap.

## Self-contained lower construction at the precision the recurrence needs

For large k let d=2^k and M=(2d)^k. Among base-2d encodings of length-k digit vectors with entries 0,...,d-1, keep one common squared norm. There are at most k(d-1)^2+1 norms, so some set S has size at least d^k/[k(d-1)^2+1]=M^(1-o(1)). This is the Behrend sphere argument: when x+z=2y the digits add without carries, and three equal-norm Euclidean vectors in arithmetic progression are equal.

Take three separate parts of sizes M,2M,3M, using indices starting at zero. Add the edges of (x,x+d',x+2d') for all 0<=x<M and d' in S. Each displayed edge identifies its x,d' uniquely. An arbitrary triangle has three edge differences d_1,d_2,2d_3 with d_1+d_2=2d_3, so all differences agree by the progression-free property and the triangle is one of the displayed ones. Thus every edge lies in exactly one triangle and E_2(6M)>=3M|S|=(6M)^(2-o(1)) along this sequence.

## Small check and limits

For G=K3 the three marked degrees sum to six, and cloning gives K_(2,2,2) with 12 edges, exactly nine extra, increasing the book cap from one to two. In a K4, in contrast, cloning a marked triangle adds two witnesses to an edge whose opposite two vertices are among the marked vertices. This tests the necessity of the clean-triangle condition rather than confusing a clique mark with three independent local edits.
