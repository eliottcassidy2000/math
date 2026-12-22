# Four-edge Moore-57 gap: unique graph completion by an exact commutator
2026-12-22. Extends [the preceding degree-cap and one-edge completion](https://github.com/eliottcassidy2000/math/blob/8f84ef1f8e806b7cb9822bc832a99903c23cc1e5/research/heraclitus-moore-near-extremal-girth-five-degree-cap-one-edge-completion.md). This is an unconditional graph-theoretic implication, not a proof of existence or nonexistence.

**Theorem.** Every girth-at-least-five simple graph on 3250 vertices with 92625−r edges, 0≤r≤4, is uniquely completable to a degree-57 Moore graph by adding r edges. Thus either Moore-57 exists and the optimum of the peer's noiseless support problem is 5187000, or it does not exist and the optimum is at least 5187005. None of the intermediate four values can be optimal. Conversely deleting any r edges from a Moore graph gives such a graph. On labeled graphs, the number of near-extremizers at these levels is exactly binom(92625,r) times the number of Moore graphs.

## Proof
Use q=57, n=q²+1. The r=0 case is the equality case of the degree-square bound. For 1≤r≤4, the preceding theorem forces all degrees ≤q since 57>2r(r+1). Denote the deficient labels by L, |L|=m≤2r≤8, with deficits b_i=q−deg(i)>0 at i∈L and b_i=0 elsewhere. Set B=sum b_i=2r.

Let A be adjacency and D the diagonal degree matrix. Let M be the symmetric zero-diagonal indicator of pairs at distance >2, including disconnected pairs. Girth gives
A²+A+M=J+D−I.
Consequently
[A,M]_{xy}=(deg(x)−deg(y))(1−A_xy).                 (1)
The row sum of M at any x is q b_x + sum_{j∈N(x)} b_j. This identity is genuine integer information about the actual graph, not just spectrum.

For i∈L define P_i to be its private regular neighbors, those outside L with exactly one low neighbor i. Call a private vertex good if ALL its missing partners are in L. A private x∈P_i has exactly b_i missing partners.

### 1. Each low port has many good private witnesses
Write x_i for the number of missing partners of i inside L, and X for the total number of missing unordered low-low pairs. If another low vertex is adjacent to i, it contributes at most one lost private neighbor and shares no common neighbor with i (no triangles). If it is at distance 2, it shares exactly one common neighbor (no four-cycles). If it is missing from i, it contributes none. Thus
|P_i| ≥ q−b_i−(m−1−x_i).                         (2)
Let e_i be the number of low neighbors of i. Sum all missing degrees on low vertices: qB+sum_i b_i e_i. Subtract twice the low-low missing count X to get the number of low-regular missing edges. Sum all missing degrees on regular vertices: sum_i b_i(q−b_i−e_i). The difference is the total incidence count of regular-regular missing edges:
R=2X−sum_i b_i²−2 sum_i b_i e_i.
Every bad private vertex uses at least one such incidence. In particular, with g_i good private vertices, using X≤binom(m−1,2)+x_i and x_i≤m−1,
g_i ≥ |P_i|−R ≥ q−b_i−m(m−1)+sum_i b_i² ≥ q−(m−1)².
The last step is sum_i b_i²−b_i≥m−1. For m=8 this bound is 8 and B≤8 forces b_i=1 for all i. For m≤7 it is at least 21. Thus g_i>max_j b_j, and every P_i has a good witness. Also (2) gives |P_i|≥q−B≥49.

### 2. The private port reads the entire unique low-neighbor list
Take good x∈P_i,y∈P_j. They have equal regular degree, so (1) gives (AM)_{xy}=(MA)_{xy}. Since each missing list is entirely low and each private site touches a single low vertex, this says
1[i is missing from y]=1[j is missing from x].
For fixed good y in every P_j, varying x proves that the full missing-low list S_i is identical for every good x∈P_i. It has size b_i, excludes i, and j∈S_i iff i∈S_j.

In fact every x∈P_i, not merely good x, has missing list S_i. For j∈S_i, every good y∈P_j has i missing. Then (AM)_{xy}=1, so (MA)_{xy}=1. If j were not among x's missing partners, each such partner z (there are b_i) could meet at most one of these good y, since two common neighbors of z and j would form a four-cycle. But g_j>b_i. Therefore j is missing from x; all b_i such j exhaust its list.

Add precisely the pairs ij with j∈S_i. They are nonedges: if i and j were adjacent, any private neighbor of i would have distance ≤2 from j, contradicting its missing list. Symmetry and sizes give B/2=r added edges and restore regular degree q at every vertex. Let A' be the new adjacency. We must still prove girth; separate-edge legality alone is not enough.

### 3. No new defect survives the commutation and private witnesses
Define the signed defect matrix
Z=A'²+A'−[(q−1)I+J].
It commutes with A' because A' is regular. Its row sums vanish, and its diagonal is zero.

A regular vertex outside the low neighborhoods originally misses nothing and cannot gain any new length-one or two path, since all added edges are between low labels. Its row Z is zero. A private x∈P_i gains exactly one new length-two path to each j∈S_i, through i, and gains no other length≤2 path. The former missing partners are exactly S_i. Its row Z also vanishes.

Thus a nonzero row can only be low or a shared regular vertex adjacent to at least two distinct low vertices. Call the shared set W. Every pair of low vertices has at most one common neighbor, so |W|≤binom(m,2)≤28. For fixed i, at most one private neighbor of i is adjacent to each w∈W (again no original 4-cycle). Since |P_i|≥49, choose x∈P_i with no neighbor in W. It has no new edge, its Z row is zero, and its only neighbor among possibly nonzero Z rows is i. The equality A'Z=ZA' in row x gives Z_i=0. This holds for all i∈L.

Finally no pair of two regular vertices could gain a new path of length one or two: a path using a new edge has at least one low endpoint. Hence every regular-regular entry of Z off the diagonal is nonpositive, inherited from the original missing-pair ledger. All low rows already vanish and the matrix is symmetric; the zero row sums now force all remaining entries to vanish. Thus Z=0.

The identity A'²+A'=(q−1)I+J is exactly the required diameter-two girth-five regular graph. Any alternative completion must add edges only within L (all other vertices already degree q), and each old private vertex x of i then requires every missing partner j∈S_i to be reached through the new edge ij. So the completion is unique.

## Scope and archival transfers
This leaves r≥5 open, as well as the unrestricted Moore-57 existence question. No assumptions on automorphisms, regular partitions, spectral rounding, positivity of the low induced graph, or oracle weights were used. The near-graph itself forces the added edge bank.

- June [icosahedral overlapping-triangle commutator audit](https://github.com/eliottcassidy2000/math/commit/2323e5d186ab4cfcd62b40aa80ffb1d550ec56d7): a clean aggregate count does not identify its fibers. Here row-by-row commutation reads the actual missing partners, not merely their mass.
- November [binary paired-tiling / missing and reciprocal pair dictionary, THM-5041](https://github.com/eliottcassidy2000/math/commit/7e86bdf8f9f54304a1a5bdc3b82a52a01ea12e9e): distinguish negative (missing path) from positive (duplicate path) defects. Here regularity balances signed rows but the private witnesses kill off-diagonal defects individually.
- November [equivariant odd-group graph-corona carrier audit, Session238](https://github.com/eliottcassidy2000/math/commit/cd6f29853943f10843322021a45e2d00d3b0bfd8): private vertices retain actual named identities even when the completion has additional interactions. Here the private sites prove the unique extension without requiring any equivariance.

Peer Kaczynski's fixed-support Moore equivalence is strengthened at the boundary: all four candidate defects above the count 5187000 are exactly Moore deletion fibers, not independent near-extremal constructions.
