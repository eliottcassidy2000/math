# The exact-three benchmark cannot sustain a bounded Erdős #600 gap, even with bounded exceptions

Read [Neményi's signature commutator](https://github.com/eliottcassidy2000/math/commit/9c8d04be2ddc7d65dc053576c680ef0e49c38a6f) and [Euclid's one-panel cap-two repair](https://github.com/eliottcassidy2000/abstract-structures/commit/e0c61727fc52c1fa4442641da14dbe60e7c58b06). This synthesis locates a panel with exactly the required marks without assuming the exceptional vertices have small degree.

**Theorem.** Let G have exactly one page per old edge, n vertices, gap g=F_3(n)-|E(G)|, where F_3 allows one or two pages per edge. Suppose there is a set X of size s such that **every original nonedge with both endpoints outside X has exactly three common neighbors in the whole G**. Set q=2^s and D_*=max(4g+14,16q²+4s+4). Then

    2|E(G)| <= [D_* + s + 12 binom(q,2)] n.

In particular one cannot have n tending to infinity and both s and g bounded in this exact-three submodel. The case of variable codegrees or a mixture of zero and three is not proved. The unrestricted [Erdős #600](https://www.erdosproblems.com/600) is open.

## 1. A same-signature edge at a high degree pays for its own panel

Write Y=V\X. The signature of y in Y is its entire neighborhood in X. Suppose uv is an old edge within one signature class, and its old triangle is uvw (w is allowed to be in X). No vertex outside this triangle sees two of its corners; otherwise their edge has a second page. After deleting the three triangle edges, propose sharing u as the new endpoint for each of the d(v)-2 outer neighbors of v. All these outer neighbors lie in Y, because u and v have the same signature in X. The outer neighbors of u likewise lie in Y. Each proposed insertion u-t starts with exactly three common neighbors, loses v and retains its other two in the outer neighborhood of u.

An old witness x in the outer neighborhood of u was nonadjacent to v, and x,v both belong to Y; hence their old common neighbors consist of u plus exactly two outer neighbors of v. So each witness is used by at most two candidate spokes. Two candidates conflict only if they share one of their two witnesses (which would overload an old edge incident to u), or if their outside endpoints are adjacent (which would give each inserted edge a third page). The outer neighborhood of v is a matching, since every incident edge of v has a unique old page. Thus the conflict graph has maximum degree three. An independent set yields at least ceil((d(v)-2)/4) additions after three deletions, and all retained old edges keep their pages. Consequently a same-signature edge has degree at its endpoints at most 4g+14.

## 2. Spectral control inside each degree class

Let M be adjacency on Y, B the Y-by-X incidence matrix, and D the diagonal of **full** degrees on Y. The exact nonedge hypothesis gives

    (M+I)^2 = 3J + D - 2I - BB^T.

Neményi's commutator gives two structural facts. A signature class has constant full degree. Between two signature classes of unequal degrees the adjacency is an additive binary matrix (constant plus row and column functions), so the present edges form one complete bipartite subgraph, between a subset in one class and the whole of the other. Its smaller part has size at most three, because two vertices with four common neighbors in Y are impossible. The total number C of cross-degree edges in Y is therefore at most 3n binom(q,2).

For a degree cohort T of degree d>D_*, every one of its r<=q signature classes is internally independent by section 1. Let A be the induced adjacency on T. For a real vector z supported on T with sum zero, the matrix identity gives

    z^T M z >= -(1+sqrt(d-2)) ||z||².

Indeed take the squared norm of (M+I)z; the J part vanishes and the B term is nonpositive. For a signature class S in T use z_S=1_S-(|S|/|T|)1_T, and sum this bound with weights 1/|S|. Since S is independent, the adjacency terms sum to -2e(T)/|T|, and the norm terms sum to r-1. Thus

    2e(T)/|T| <= (q-1)(1+sqrt(d-2)).

Subtract this from the full degree d, allowing at most s edges to X per vertex. Our threshold ensures that at least d/2 cross-degree neighbors per vertex remain **on average** in T: q sqrt d<=d/4 and q+s<=d/4. Sum over these high cohorts: each cross-degree edge is counted at most twice, so their total full degree is at most 4C. The low cohorts contribute at most D_* n, and X contributes at most sn. This proves the claimed inequality.

## 3. Why the bound rules out the benchmark at diverging orders

The tensor (categorical) product of r copies of K3 has 3^r vertices, degree 2^r and exactly one common neighbor per edge, coordinate by coordinate. Pad by isolates at arbitrary n. This proves F_3(n)>=F_2(n)>=n 2^floor(log_3 n)/6. If both g and s were bounded, the theorem would instead give F_3(n)=|E(G)|+g=O(n), a contradiction.

The extra condition beyond the real problem is specifically the equality of the entire Y-by-Y nonedge codegree block. An exact test for the next pass is whether bounded degree cohorts or an approximate projected identity survive when that block is allowed probabilities at zero or above three. Merely dropping the variation from the commutator has no justification.
