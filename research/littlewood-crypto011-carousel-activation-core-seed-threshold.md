# 011: Exact monotone activation threshold on cyclic tournaments

Scope: [000011-bitcoin-upgrade](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000011-bitcoin-upgrade) is a specialized technology-policy/engineering folder; only manifest inspected. The word upgrade is used solely to motivate a standalone monotone graph activation theorem. No cryptocurrency, financial, security, or deployment recommendation is made.

Let T be a tournament, seed a subset of its vertices as active, and repeatedly activate any remaining vertex that has at most k inactive outneighbors, k>=0. Equivalently the inactive set is peeled by removing vertices of induced outdegree <=k. The final inactive set is independent of the order: it is the unique largest induced subset in which every vertex has outdegree >=k+1. Indeed no vertex of such a subset can ever be first removed; conversely a terminal nonempty set has that property. Therefore a seed succeeds iff its complement is out-k-degenerate (every nonempty induced subset has a vertex of outdegree <=k).

For k=0, out-0-degenerate tournaments are exactly transitive tournaments: an acyclic tournament has a sink in every induced subset, whereas a directed triangle is an obstruction. Thus the minimum seed count at k=0 is exactly the minimum feedback vertex set. This is a direct bridge between threshold activation and transitive metagraph substructure, without identifying the dynamics of Collatz.

## Exact cyclic family

Let n=2m+1 and T be the regular carousel on Z_n, with i pointing to i+1,...,i+m. For 0<=k<=m, the largest out-k-degenerate induced subset has size exactly m+k+1, and the minimum successful seed count is m-k.

Lower bound for seeds, valid on ANY regular tournament: if an induced subset S has s elements, each vertex has at least m-(n-s)=s-m-1 outneighbors inside it. If s>m+k+1 every vertex has outdegree >k, so no peeling can begin. This requires at least m-k initial seeds.

Attainment for the carousel: take S={0,...,m+k}. Its last vertex points to exactly the first k vertices of this interval across the cyclic wrap, and to no other earlier ones. Thus it is eligible for removal. The remaining set is a shorter contiguous interval with the same property (the last vertex has at most k wrap-around outneighbors). Peel repeatedly from the right. At k>=m no seed is required, as every vertex is immediately eligible.

Consequently moving from threshold k to k+1 removes exactly one required seed for every carousel size. At sizes 3,5,7 the k=0 minima are1,2,3, respectively; k=1 kills the 3-cycle core without any seed but the size5 carousel needs1 and size7 needs2. The first nontrivial 3->5 threshold is therefore a literal failure to start peeling when the same fixed k is used. Other regular tournaments have the same lower bound but attainment may fail; the exact gallery of maximum induced out-k-degenerate subobjects is a separate problem.

Three archive roots: [carousel unbased circular orbit recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md), [rooted tournament score defect](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md), [Collatz weighted first-triple exit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-first-triple-exit-and-ternary-meeting-depth.md). This is a graph-core threshold law for a deliberately defined monotone process, not a proof about a real-world upgrade or a statement about cryptocurrency.
