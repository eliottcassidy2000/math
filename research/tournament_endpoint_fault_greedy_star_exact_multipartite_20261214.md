# Online star packing makes the adaptive endpoint-fault budget exact in the sparse-fault range

Consider one free tournament flip on a known read carrier with N vertices. Normalize the two truthful replies to 0 and 1. Up to s hidden vertices may selectively give wrong answers and up to e hidden vertices may selectively erase. The allowance is independent, as in [the endpoint-distance atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d3dfbc4e3c0d11753341be58c3948fcad36426cb/abstract-concepts/tournament-shuffle-endpoint-fault-vertex-cover.md). Let L=2s+e+1.

**Theorem.** On every carrier, the worst-case number of adaptive queries is at least max(L,3L−N) if recovery is possible. On a complete multipartite carrier where recovery is possible (maximum part size ≤N−L), this bound is exact whenever N≥ceil(3L/2). In particular no adaptive gain is possible in this range, for arbitrary s and e. This does not preclude [Hadamard's five-vertex seven-versus-ten example](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/research/hadamard_tournament_prime_flip_adaptive_endpoint_faults_20261214.md), which has N=5,L=4 and is outside the range.

## Adversary without a transcript tape of endpoint identities

A group of queried edges receives one common reply: 0, 1, or erasure. Allocate at most s groups of each bit color and e erasure groups. A group that is a star can be explained by one endpoint. Groups of color 1 are wrong in world 0, and vice versa. The erasure groups explain both. Groups and their witnesses may share endpoints, which only helps the budget.

Keep each group either an isolated **singleton in the bookkeeping** (one edge whose center is still flexible) or a centered star with at least two queried edges. This is not a partition of physical vertices. Process a distinct queried edge as follows:
1. If it touches any existing star center, send that group's reply.
2. Otherwise, if it intersects some singleton, reply with that singleton's color and fix their intersection as the new star center.
3. Otherwise start a singleton with any color having an unused group slot.

Repeats get their earlier reply. Singleton edges are always pairwise vertex-disjoint, and their endpoints avoid all existing star centers. The centers are distinct: a singleton used to make a new center avoided every earlier center. If k groups have been formed after q distinct queries and c of those groups are centered stars, their recorded sites use at least 2(k−c)+c vertices, while the grouped edges use at least k+c queries. Therefore N≥2k−c and c≤q−k, whence 3k≤N+q. These inequalities also hold for the tentative group created in step 3; if q≤3L−N−1, they imply k≤L−1, so a slot exists. Independently, q≤L−1 permits one group per edge. This gives the lower bound.

## Equality

For N≥2L, feasibility and the balanced-clique construction of the fixed atlas give L disjoint edges. For ceil(3L/2)≤N≤2L, deal the vertices into N−L balanced bins without repeating a part in any bin. The bins have size two or three, and making each bin a clique requires exactly 3L−N edges; their cover number is L. For completeness, the dealing is cyclic after listing each part as a contiguous block, which works because no part has more than N−L vertices. The fixed upper bound matches the adversary.

For (s,e)=(1,1) this settles every complete multipartite carrier: infeasible when a part is too large, exact six at N=6, five at N=7 and four at N≥8. The only feasible N=5 carrier is K₅, already known to have adaptive value seven. For one wrong endpoint and no erasures, the same argument covers all feasible N≥5, leaving just K₄, whose exact adaptive value is five by the previous minimax.

## Three archive draws

* [Forbidden H7 state lift](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/05-knowledge/hypotheses/HYP-2908-lrc14-forbidden-h7-state-lift.md): keep the small local relation that survives a global embedding. Here the protected relation is disjointness of uncentered pairs, not disjointness of whole stars.
* [Golay–Dynkin decomposition](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/04-computation/golay_dynkin_chain.py): distinguish the bookkeeping blocks from their action on a shared physical carrier. Here groups can share physical endpoints but each still uses one budget slot.
* [Frobenius boundary at 27](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/05-knowledge/results/charged_recurrence_memory_20261028/FROBENIUS.md): retaining a phase label can change the state size. Here an uncentered singleton keeps both possible centers until a second edge commits one, which produces the factor three in the count.

This criterion concerns a single unknown bit with selective endpoint faults, not multiple bits coupled through the same faulty set.
