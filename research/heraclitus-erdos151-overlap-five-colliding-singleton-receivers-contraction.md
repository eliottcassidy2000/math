# Erdős #151: colliding one-target donors, contracted receiver forests, and the 2/5 defect bound

Extends [our receiver graphic matroid theorem](https://github.com/eliottcassidy2000/math/commit/54e9c4f9b0d454a6127d8c42d88abdeca8966e81) and [Erdős's independent forest receiver proof](https://github.com/eliottcassidy2000/math/blob/6d35ff78e794d3de34d64ec8d513724282810279/research/erdos151-maximal-clique-graphic-matroid-receiver-forests.md). Focus is maximal-clique overlap degree at most five (arbitrary original clique size), not original vertex degree. All statements bounded, no general #151 solution.

## 1. A sharper universal rank deficit in overlap degree five

Every simple graph on at most five edges has forest rank ≥3/5 of its edge count. Component rank a=1 permits at most one edge; a=2 at most three; a≥3 at most five, so a≥(3/5)e in each case. Equality for K4 minus one edge. As always a fixed single-share witness from each distinct donor gives a distinct physical edge at its receiver.

Suppose all zero-target cliques have been handled by [Littlewood's zero-list cluster surgery, sections 1–2](https://github.com/eliottcassidy2000/math/blob/3575383f981edd37413397b34b8bcaab5ea31a13/research/littlewood-erdos151-overlap-five-zero-clusters-linked-pair-seeded-cover.md) or none exist. At protected potentially reachable receivers the relative rank of their at most one candidate is one (new single-share physical pair is not a duplicate and cannot form cycle with one/two disjoint premarks); others have rank≥3t/5. Let q be the count of remaining nonprivate donors with exactly one target; every other has at least two. In any donor subset X with q_X one-target donors, total incoming forest (or contracted forest) rank at least

    (3/5)(2|X|−q_X).

Consequently deficiency |X|−rank ≤(3q_X−|X|)/5 ≤ 2q_X/5. Partial Rado gives an assignment missing at most floor(2q/5) donors. Functional pruning covers every assigned donor, and deleting one physical vertex per uncovered clique gives

    β(G) ≥ H(n−floor(2q/5)).

In particular **TWO one-target donors can collide at the SAME receiver and #151 still holds**, regardless of other positive receiver lists; q=3 or 4 costs at most one original vertex deletion. This strengthens the distinct-unique-target sufficient class. The bound is only a worst-case certificate; actual graphic ranks may solve far more.

## 2. Many colliding singleton lists can be preassigned safely

At an ordinary receiver D choose one actual single-share pair for each one-target donor (those assignments are compulsory IF using single-share only). Let F_D be this forced edge set; let E_D be one candidate pair from each other possible donor into D. All the pairs are distinct in the simple physical graph on D, with |F_D|+|E_D|≤5. We do NOT mark F_D immediately: these are compulsory ASSIGNMENTS, and the final functional pruning may delete some. Require F_D to be a forest; contract it in the graphic matroid. Then every optional donor has at least two menus, and Rado supplies all optional assignments if for every subset T⊂E_D, the contracted rank is ≥|T|/2. The selected incoming pairs together with F_D form a forest at each receiver. Apply the same unbounded-indegree pruning: an off-cycle covered donor releases its outgoing pair, and a cycle donor with no marked tree incoming has at most two cycle marks. All original clique mark sets are therefore forests or at most two edges. This is an actual triangle-free selector.

In overlap degree five the local relative-rank condition has a complete elementary characterization:
* |F_D|=0: automatic.
* |F_D|=1: automatic. For |T|=1,2,3,4 the combined simple graph rank lower bounds 2,2,3,3 respectively imply relative rank ≥1,1,2,2.
* |F_D|=2: exactly the condition that no optional pair contracts to a loop, and there is not a triple of parallel optional edges after contraction. There are ≤3 optional edges. With no loops a two-edge subset has rank≥1, a three-edge subset has rank≥2 except if all parallel. 
* |F_D|≥3: at most two optional edges, so just no contracted loops suffices; when no optional edges, condition vacuous.

Thus this is a fully explicit finite local search over compulsory witness choices at each receiver. The choice at D never interferes with physical pairs chosen at other receivers at the assignment stage; pruning handles when a donor is itself a receiver, so there is no assumption that donors are independent. Protected cliques after zero-list seeding are already covered and have no compulsory outgoing mark; if their sole outside neighbor is a one-target donor, its pair appends safely to the existing forest, and no optional competitor remains.

In particular **arbitrarily many one-target donors, even colliding, are permitted whenever their local witness banks satisfy this contraction test at each receiver.** For example two disjoint forced edges and any optional witness not a duplicate: no loop is possible, so the only excluded case is three optional candidates all joining the same two contracted components. This is the ordinary 3-out-of-4 cross-pair geometry between the two forced edges. Two touching forced edges create just one possible additional simple loop before contraction (the pair between their spare endpoints); that exact address, not the receiver count, decides the failure.

Proof of the first bullet for |F_D|=1 includes the fact that a simple 4- or 5-edge graph has rank≥3. All local bounds are sharp as tests: a forced two-edge path plus closing pair becomes loop; two disjoint forced edges plus three distinct cross pairs becomes a parallel triple. These are obstructions to THIS forest certificate, not graph counterexamples to #151.

## 3. Local geometry of the remaining one-target donors

An overlap-five nonprivate C with exactly one receiver j must have degree five and maximal missing records of size≤2. Degree four has either zero or ≥2 receivers by the prior classification; a 3-record at degree five gives ≥2. In the graph on the five neighbor indices whose edges are occurring two-element missing records, a receiver j is exactly the exposed vertex of a matching of size two. (There is no private pair, and no larger record.) If only j is exposed, all size-two records avoid j: an edge incident with j would be disjoint from at least one of a chosen pair of disjoint records covering the other four, producing a different exposed index. In particular all records containing j are singleton. Write x,y for witnesses of disjoint two-records covering the other four indices, and z for a j-singleton witness. The pair xy is the one single-share assignment (to j); the two alternative marks xz,yz avoid j and cover C and all four other neighboring cliques, two recipients apiece. This is the actual multishare release to use if the forced contraction is infeasible, not a numerical change to the receiver cap. The alternate marks form a path, not a triangle, but solving their leakage across several forced-donor clusters is still open.

## Fresh archive and peer bridges

- [June Alcuin contraction exception THM-520](https://github.com/eliottcassidy2000/math/commit/858a5a4356f3f5fed75514612ff710a3f4eaed4a): a contraction creates a new obstruction inside an old cover. Exactly here a forced path contraction can turn a named optional closing pair into a loop; treating the original graph as simple after contraction is incorrect.
- [July parallel-class current and named synchronized owner wall](https://github.com/eliottcassidy2000/math/commit/5ef75b63e51e6a52bdb041e39344d3e5b1d930d2): parallel-class representative averages lose the actual owner set. The new three-parallel obstruction uses the real three physical cross pairs, not three abstract optional slots.
- [October contracted-graph covariance rank audit](https://github.com/eliottcassidy2000/math/commit/13cfc11941684a6bd69e113f1ef9568ec4db3c60): rank obstructions must be compared with the actual threshold and small-offset exception. Here the exact t/2 relative rank gate separates loops, parallel triples and harmless parallel pairs.

Peer bridge: Erdős's independent Rado receiver proof proposes distinct singleton targets; this theorem replaces that sufficient restriction by both a quantitative 2/5 deficit and a precise local forest-contraction test permitting collisions. Future task: use the two multishare releases to repair receivers where no witness choice passes the test. General #151 remains open.
