# Erdős #151 on triangle-supported graphs with a growing book cap

The [Erdős #151 docket](https://github.com/eliottcassidy2000/each-problem/tree/main/erdos-151) uses a triangle-free selector that hits all maximal cliques, and warns about edge-Ramsey obstructions. The [atlas's Erdős #600 star-page card](https://github.com/eliottcassidy2000/abstract-structures/commit/6fcad59cd7a63cb552a85ca8f1e785db9f8b28ab) suggests tracking a budget on the link of every vertex instead. The resulting proof does not try to color the triangle constraints.

Let G have n vertices, maximum degree D, m_0 edges in no triangle, and at most k common neighbors on every edge, where k≥1. Write A(G) for the largest vertex set containing no maximal clique of size at least two. The exact target [#151](https://conjectures.io/problems/erdos151-erdos-151) is A(G)≥H(n), where H(n) is the minimum possible independence number of a triangle-free n-vertex graph.

**Bound.** With n²/(8m_0)=∞ when m_0=0,
```
A(G) ≥ min { n/2, n²/(8 m_0), (3n²/(8 k(k+1)))^(1/3) }.
```
For m_0=0 and at least one triangle, the stronger bound (8n²/(9k(k+1)))^(1/3) holds. Consequently #151 holds along every sequence of such graphs with
```
m_0 = o(n^(3/2)/(log n)^(1/2)),    k = o(n^(1/4)/(log n)^(3/4)),
```
for all sufficiently large n in the sequence. In particular this is a bridge from the actual triangle-supported bounded-book family in #600 to an affirmative restricted #151 result, and it permits growing page budgets and some unsupported edges.

**Proof.** The neighborhood of a vertex of degree D induces a graph of maximum degree at most k: the number of link edges incident to a neighbor equals the page count of its parent spoke. Greedy coloring gives an independent set of size at least D/(k+1). An independent set is allowed in the definition of A(G).

Independently sample vertices with probability p. Delete at most one vertex for each sampled free edge and each sampled triangle, visiting all such obstructions in any order. The remaining sampled set contains neither a free edge nor a triangle, hence no maximal clique of size at least two. If T is the number of triangles, this gives A(G)≥pn−p²m_0−p³T for every p∈[0,1]. The book cap implies 3T≤k|E(G)|≤knD/2. Choose p=min(1,n/(4m_0),√(n/(4T))) with zero denominators ignored. Then A≥pn/2 and thus
```
A(G) ≥ max { D/(k+1), min(n/2, n²/(8 m_0), √(3/8)·n/√(kD)) }.
```
Balancing the increasing first term against the decreasing last term gives the first displayed bound. If m_0=0 use p=√(2/(kD)) and T≤knD/6, giving A≥(2√2/3)n/√(kD); balance again. The asymptotic application follows from [Kim's lower bound on R(3,t)](https://doi.org/10.1002/rsa.3240070302), which gives H(n)=O(√(n log n)) by taking an n-vertex induced subgraph of the triangle-free witness. If there are no triangles the target holds directly by independence, without this book-parameter convention.

For k≤2 the [prior exact selector argument](https://github.com/eliottcassidy2000/math/commit/8e651bb19922017e00b65ff7b6ca1b258481a338) is better and works at every size. The point here is that bounded or moderately growing pages do **not** require a selector at all and allow some free edges. The unrestricted Erdős statement, in particular arbitrary amounts of the two kinds of obstructions at once, remains open. The bound concerns A(G), not a claim that optimizing the Erdős #600 extremum solves #151 on larger-book graphs.
