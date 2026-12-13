# Low-codegree endpoint covers at every book cap

Extend the [cap-one endpoint-cover and reciprocal repair](https://github.com/eliottcassidy2000/math/commit/d0e43de4620c889ce7f917c2479e98a921848d73), the [single-spoke atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/single-spoke-cover-and-rainbow-contact-alternation.md), and the [adjacent-cap deletion ledger](https://github.com/eliottcassidy2000/math/commit/da3ab257b728cfdbc4f6e4c9f90713a01c584eaa).

Let G have n vertices and each edge in between one and D triangles. Let t>D be the target cap, let g=F_t(n)−|E(G)|, and let B be the graph of missing pairs with old codegree c in [1,t]. Then:

* If t≥D+2, **every matching in B** can be inserted together, with no deletions. Hence the matching number of B is at most g and at most 2g vertices cover all low-codegree missing pairs.
* If t=D+1, on **any** matching M of candidate pairs, paint a conflict between two pairs if they both spend the second available page of the same old saturated edge. For each candidate e, its conflict degree is at most c(e). Consequently
```
g ≥ sum_{e in M} 1/(1+c(e)).
```
In particular at most 2(t+1)g vertices cover the candidate graph. The weighted inequality can do better when many pairs have only one witness. It is also legal to improve it by using the actual (often smaller) conflict degree in place of c(e).

Proof. A triangle cannot contain two newly inserted edges of a matching. New triangles on a proposed edge use exactly its old common neighbors. Any old edge uv can acquire at most two new pages: one from a chosen pair incident with u and one from the pair incident with v. There is no other way for an old edge to be in a new triangle. This proves the first point and shows that in the second point the sole conflict is indeed a shared old saturated edge used twice. If a pair conflicts with a second pair, one endpoint of the second pair must be a common neighbor of the first; distinct second pairs have disjoint endpoints. Thus a first pair can have at most c(e) conflicts. Take a uniformly random order of the conflict vertices and keep local minima: kept vertices are independent, and a vertex of degree d is kept with probability 1/(1+d). This proves the weighted bound; the endpoints of a maximum candidate matching cover all candidate pairs. In the first point the bound 2g is independent of the starting and target caps.

This controls endpoints, not witnesses or vertices of high codegree, and the cut need not leave a diameter-two graph. Even very large one-page hosts can have no low-codegree missing pairs. No asymptotic extremizer classification is claimed.
