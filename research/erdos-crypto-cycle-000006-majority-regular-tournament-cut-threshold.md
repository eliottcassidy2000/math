# Cycle 73/223 — exact regular-tournament majority threshold

The threshold motif in [note 000006](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000006-faest/README.md) motivates this separate pure tournament question. No cryptographic construction or implementation is considered.

## Theorem
For an odd-order tournament T on n=2m+1>=3 vertices, and an odd integer N>=1, T is the strict edgewise majority of N labelled regular tournaments on the same vertices (repetitions allowed) iff every nonempty proper shore S has
a(S)<=N b(S) and b(S)<=N a(S),
where a,b count the outgoing and incoming T arcs across its cut. Hence T admits such a representation iff T is strongly connected. For strong T the EXACT least N is the smallest odd integer at least max_S max(a/b,b/a). The maximal least N over all strong tournaments of order n is m(m+1)-1.

Proof: in each regular tournament, the two cut directions have equal counts. Let k_e be the number of voters agreeing with each T arc. A strict majority imposes (N+1)/2<=k_e<=N. The signed counts h_e=2k_e-N must be an odd integral circulation with 1<=h_e<=N, since each regular voter contributes zero divergence. This implies the displayed cut inequalities by summing outgoing and incoming flows over S.

Conversely write h_e=1+2f_e. The required f_e is integral with 0<=f_e<=(N-1)/2, prescribed divergence -(outdeg_T-indeg_T)/2, an integer since n is odd. By the integral bounded-flow feasibility criterion, the necessary and sufficient inequalities are that the net required divergence of every shore fit its outgoing and incoming capacities. Substituting the divergence and capacity turns these into exactly a<=Nb and b<=Na. For completeness, the criterion follows by adding a source to all positive-divergence vertices with capacities equal to their demands, and a sink from all negative-divergence vertices; a minimum source-sink cut passes the required total iff the shore inequalities hold. Integral max flow then gives f.

The counts k_e=(N+h_e)/2 have total chosen outward arcs Nm at every vertex and each edge gets k_e votes in T direction and N-k_e in converse. They decompose into N regular tournaments by induction: choose one direction per edge, requiring agreement if k_e=N and disagreement if k_e=0. The fractional choice k_e/N gives degree m at every vertex, and the polytope of edge variables with these bounds and degree equalities is integral (the directed incidence matrix is totally unimodular). Equivalently choose the head of each edge via a bipartite integral flow from edge nodes to vertex nodes of equal capacity m, fixing the forced edges. Subtract this orientation, leaving counts for N-1 regular voters. This proves the characterization, including exact majority margin. Empty minority across any cut rules out finite N; strong means every nontrivial cut has both directions.

For maximal N, a+b=|S|(n-|S|)<=m(m+1) and both>=1, so every ratio<=m(m+1)-1, which is odd. Attain it with two transitive shores of sizes m,m+1, every cross arc forward except one from the last vertex of the second shore to the first vertex of the first. The resulting Hamiltonian cycle visits both shores in transitive order, so the tournament is strong; its balanced cut has minority one and ratio m(m+1)-1. At orders 3,5,7,9,11 the exact worst numbers of voters are 1,5,11,19,29.

## Independent finite check
At n=5 enumerate all 1,024 labelled tournaments; exactly 24 regular. Enumerate all multisets of 1,3,5 regular voters (24, 2,600, 98,280 multisets respectively), mark their edgewise majority and compare the first observed odd N against all 30 nontrivial cut ratios of every candidate. Exact agreement: 24 have N=1, 280 have N=3, 240 have N=5, 480 never occur (nonstrong). The theorem covers every odd order; finite replay is just a check.

## Historical and peer links
- [March S71 majority/triangle stress dynamics](https://github.com/eliottcassidy2000/math/commit/86de3aa2e206766a304b7ee1c5ea826d256f14e9): change the voters from arbitrary orientations to regular ones; the majority operation has an exact cut obstruction.
- [September THM-4482 tensions/circulations](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): dual cut feasibility replaces a potential in this finite model, without transferring the Collatz conclusion.
- [THM-1825 Landau moment map / hole shadows](https://github.com/eliottcassidy2000/math/commit/6d3d5af1cd423e383758c8f4f71e7c99ba2c7d68): one score polytope now lifts to exact integer decompositions of a joint collection of regular score fibers.
- [Peer odd/even score upgrade maximum](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51): the scalar distance-to-transitive budget is not the same as majority-regular budget; the maximum here is a single sparse balanced cut. Near-regular and regular vertices deserve separate treatment, as the user requested.

The finite theorem gives a canonical majority threshold invariant of tournament isomorphism types. It does not enumerate A000568 or resolve Chan–Pak, Collatz, or Erdős #151.
