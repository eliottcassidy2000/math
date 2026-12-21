# Exact coordinate-transvection fault budget at every even fault order

Extend [Euler's one-erasure result](https://github.com/eliottcassidy2000/math/blob/333a89326fcb021f1c8248ecb8cd717dc7bca786/research/euler-coordinate-transvection-one-erasure-exact.md) to all even combined faults. In dimension d over F2 (indeed any field for exact pass/fail readouts), query whether an unknown matrix X commutes with I+E_ij, with no diagonal or repeated probes. Let s announced erasures and t incorrect pass/fail answers be allowed, and f=s+2t. For even f=2k, 0<=k<=d-2, the exact minimum size of a fixed coordinate bank is

    d(k+1).

If k>d-2 no bank can tolerate that f. This is a fixed-coordinate result, not a general adaptive or arbitrary-basis-change lower bound.

## Exact distance formula, all fault orders

Associate a directed graph D to the selected probes i->j. The commutation equation with E_ij says all off-diagonal entries in column i and row j are zero and X_ii=X_jj. Thus a nonscalar matrix's failed edges are the union of the following atomic failure sets: for an off-diagonal nonzero entry X_ab (a!=b), every edge out of b or into a; for two different diagonal values, all edges crossing the corresponding partition. Every atomic set is individually attained by a matrix unit or a two-valued diagonal matrix. Hence the exact minimum Hamming distance from the scalar all-pass word is

    min( lambda(D_und), min_{a!=b}(indeg(a)+outdeg(b)-1[b->a]) ),

where D_und counts opposite directed edges as two parallel edges. In particular a bank handles t lies and s erasures exactly when this minimum is >=2t+s+1. Lower distances give two answer tapes that cannot be distinguished, with a suitable erased subset of the differing coordinates. Upper distance makes the Hamming balls disjoint.

## Even combined-fault lower bound

Write f=2k. If e<d(k+1), there is a vertex a with indegree <=k and b with outdegree <=k. If a!=b, their atomic failure set has size <=2k, a contradiction. If a=b, its undirected degree is <=2k, so its one-vertex cut contradicts required distance 2k+1. Thus e>=d(k+1), including k=0.

For the construction take all cyclic steps i->i+r mod d for r=1,...,k+1. The in- and outdegrees equal k+1. Thus every offdiagonal atomic set has size at least 2k+1. It remains to prove every cut in the underlying multigraph has at least 2(k+1) edges. Here is an elementary proof suited to this circulant, avoiding an external connectivity theorem.

Put h=k+1 and let A be a minimum-cut subset of least cardinality among nonempty subsets with size <=d/2. Every translate of A has the same size and cut. If two translates overlap without equality, their intersection and union are nonempty proper subsets (the union is proper because of the overlap), and cut submodularity forces the intersection also to attain the minimum, contradicting smallest cardinality. Therefore translates are equal or disjoint. Translating A to contain zero, it is a subgroup of Z/d: for each a in A, A+a intersects A and equals A. Write m=|A|. The graph has degree 2h counting multiplicities, and since step 1 is outside every proper subgroup, each vertex in A has at least two crossing incidences (the two directed step-1 edges), so the cut has size >=2m. There are at most 2(m-1) internal incidences per vertex, since each ordered pair appears at most once. The cut is also >=m(2h-2m+2). If m>=h, the first bound is >=2h; if 1<=m<=h, the second is >=2h because (m-1)(h-m)>=0. The single-vertex cut gives equality.

Thus the graph gives exact scalar distance 2k+1 (an edge b->a attains the offdiagonal minimum), and the budget is sharp. At k=d-2 it uses the full d(d-1) bank and distance 2d-3, so no larger even fault order is feasible.

## Odd combined faults: a sharp infinite family under a balanced constraint

For f=2k-1, k>=1, consider the additional hypothesis that all in/outdegrees are >=k. Let m=e-kd. At least d-m vertices have exactly k outgoing edges and at least d-m have exactly k incoming edges. No edge can go from such a low-out vertex to such a low-in vertex (the union would have size 2k-1). The low-out vertices have at least k(d-m) outgoing edges, while the high-in vertices have total capacity at most (k+1)m. Hence e>=kd+ceil(kd/(2k+1)). For d=2k+1 a bidirected K_{k,k+1} attains the bound: all degrees are k or k+1, no low-low edge exists, and every undirected cut has >=2k (the elementary complete bipartite connectivity). This is the 3->5 Petersen-side echo for k=1,2: the optimal balanced bank at d=3 has four probes and at d=5 twelve probes. It is not a claim of global sharpness for all odd orders and all d.

The exact distance formula captures the graph relation behind the resource: a missing row-column pair and a missing cut are two distinct obstructions, each witnessed by one explicit matrix. It transfers the ordinary-tower scalar intertwiner question into finite readout under faults without substituting a rank heuristic for a proof. It does not prove that a Tate counterexample would yield such a readout.

### Removing the balanced hypothesis

The odd-order lower bound in fact holds without it. If some vertex has indegree <=k-1 and another (possibly the same) has outdegree <=k, then either the atomic off-diagonal union or the single-vertex cut has size <=2k-1. So any low indegree forces every outdegree >=k+1, giving e>=(k+1)d, stronger than the bound. The symmetric argument handles low outdegree. Thus all banks satisfy e>=kd+ceil(kd/(2k+1)); the bidirected complete bipartite construction at d=2k+1 is globally optimal, not merely optimal within a degree constraint. For general d the low-out vertices additionally require at least k distinct high-in targets, so whenever e<(k+1)d one also has e>=kd+k. Construction at all d is left open here.

## All multiples of the odd-order optimal cell

The odd bound is attained for every dimension d=(2k+1)q with k>=2 (and k=1 is covered by Euler's separate one-erasure construction). Start from q copies of K_{k+1,k}, with low shore k+1 vertices and high shore k vertices. Select a matching saturating the high shore in each block. Redirect its k edges to the corresponding high vertices of the next block in cyclic order, keeping them undirected now; then make every edge bidirected. Each low vertex has outdegree and indegree k, each high vertex k+1. There are no low-low edges, so every off-diagonal atomic failure set has size >=2k. The exact directed probe count is 2k(k+1)q.

The cyclically stitched undirected simple graph has edge connectivity >=k. For q=1 use ordinary K_{k+1,k}. For q>=2 each internal block is K_{k+1,k} less a matching and any nontrivial cut inside the block costs >=k-1: reduce to a smaller shore of r<=k vertices, with a low and b high vertices, a+b=r. The cut is >=(k-1)r+b-2ab. For r=1 this is >=k-1, for 2<=r<=k and k>=3 use 2ab<=r^2/2 and concavity in r (at k=3 round 1.5 up to 2); k=2 is checked directly at r=2. Hence a global cut splitting two or more blocks costs >=2(k-1)>=k. If it splits no blocks, at least one whole seam crosses, of size k. If it splits exactly one block and other blocks exist on both sides, a full-to-empty transition on the path of nonsplit blocks crosses a seam of size k. Finally if all other blocks are on the same side, take the smaller subset lying entirely inside that one block. Replacing the matched edges by interblock edges never decreases its cut compared to the original complete bipartite block: one endpoint in gives the same one boundary edge, both endpoints in gives two instead of zero. Again the cut costs >=k. Duplicating directions multiplies every cut by two. This proves distance 2k and the claimed optimality on every multiple. The case of d not divisible by 2k+1 remains open here.
