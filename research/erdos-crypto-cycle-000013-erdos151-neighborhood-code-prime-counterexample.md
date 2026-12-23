# Cycle 80/223 — neighborhood-code obstruction for Erdős #151

The unique-output/randomness theme of [note 000013](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000013-pq-vrf/README.md) motivates deterministic, distinct adjacency fingerprints in a hypothetical graph. No cryptographic system is analyzed.

Use the [actual conjecture](https://conjectures.io/problems/erdos151-erdos-151): beta(G) is largest subset avoiding all nontrivial maximal cliques. The target is beta(G)>=H(n), H(n) the minimum independence number of an n-vertex triangle-free graph. Let G be a smallest-order counterexample, k=H(n), R_j=R(3,j). Then n=R_k and beta(G)=k-1: deleting any vertex retains all maximal cliques of G that are contained in the smaller graph as maximal there; thus beta(G)>=beta(G-v)>=H(n-1). So H must jump at n, and since H increases by at most one at a time, the statements follow. (The jump assertion also follows by the defining thresholds R_j.)

## Universal safe-seed expansion

For any safe subset S (not necessarily independent) of size t<k, let N_ext(S)=union of its open neighborhoods minus S. Then, unconditionally for any finite graph,
[
\beta(G)\ge |S|+\beta(G-N[S]).
]
Indeed S and the outside of N[S] have no edges between them. A maximal clique contained in their union must be entirely on one side. The S side is safe by hypothesis; a maximal clique of G contained in the outside remains maximal in that induced subgraph. Now use minimality of G to obtain
[
|N_ext(S)|\ge n-t-R_{k-t}+1.
]
For any v, N(v) itself is safe (every clique in it extends by v), so d(v)<=k-1. Singleton expansion gives d(v)>=n-R_(k-1).

For an independent twin module I of size t>=2, N_ext(I) is one common neighborhood, size<=k-1. Thus
[
R_k\le R_{k-t}+k+t-2.
]
Since R_(j+1)>=R_j+2 for j>=2 (add a disjoint edge to a triangle-free critical witness), the right side decreases with t while k-t>=2. The case k-t=1 is also covered by R_2=3, R_1=1 and the same gap. Therefore **if R_k-R_(k-2)>k, there can be no nontrivial independent module**. Combined with [session 012's module-pruning theorem](https://github.com/eliottcassidy2000/math/commit/5be1522e4293643c256b7f742a362b2cb248bfbf), every such minimum counterexample is prime, not even an independent blow-up. In particular at k=10 this follows from R_10>=40 and R_8=28 (see [Angeltveit, R(3,10)<=41](https://arxiv.org/abs/2401.00392) and [Heule et al., independently checkable Ramsey certificates](https://www.ijcai.org/proceedings/2025/0292.pdf)).

## All-pair adjacency code at the k=10 frontier

Set L=n-R_(k-2)-1. Every pair of distinct vertices is a safe seed unless its edge is a maximal clique (a lone edge, lying in no triangle). Thus for nonadjacent pairs u,v,
|N(u)∪N(v)|>=L,
and Hamming distance of the two adjacency rows is at least 2L-2(k-1).
For adjacent non-lone pairs the union contains u,v in addition to the external boundary, hence distance >=2(L+2)-2(k-1).
Lone edges have disjoint open neighborhoods, so their adjacency distance equals d(u)+d(v)>=2(n-R_(k-1)).
This gives a full named neighborhood code, with a different forced distance on edges and nonedges.

Using R_8=28, R_9=36, and R_10 in {40,41}:
- n=40: degrees 4..9, nonadjacent row distance >=4; ALL adjacent row distances >=8. At most two vertices have degree <=5: any two of these must be joined by a lone edge, because the external union required for safe pairs is 11 but their total degrees are <=10; three such lone edges would form a triangle.
- n=41: degrees 5..9, nonadjacent row distance >=6; ALL adjacent row distances >=10. At most SIX vertices have degree <=6. For any two such vertices, a non-lone adjacent pair is impossible (it needs full union >=14), a lone pair has no common neighbor, and a nonadjacent pair must have union >=12 despite total degrees <=12, so their open neighborhoods are disjoint. If all have degree6, this allows at most floor(41/6)=6. If exactly one has degree5, every degree6 member must be a lone neighbor of it (nonadjacent union impossible), so at most five of those in addition. If two degree5 members exist they have a lone edge and no degree6 member can be adjacent to both, excluding degree6 entirely. More than two degree5 members are impossible for the same triangle reason.

These are necessary conditions on a hypothetical minimal #151 counterexample at k=10. They don't prove that counterexamples are absent.

## Verification and roots
Direct exact safe-set enumeration in 1,800 generated graphs of orders 3..8 tested 73,928 safe seeds and confirmed beta(G)>=|S|+beta(G-N[S]). Ramsey constraints are consequences of the proved inequality, not a sample inference.

- [March Krawtchouk tiling-class codes](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9): adjacency rows now give a named Hamming code, with a deterministic mandated distance.
- [March Fano parity/regular tournament code](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109): ordinary Hamming separation acquires a two-distance edge marking.
- [October Gold partitions for chain-surplus neighborhoods](https://github.com/eliottcassidy2000/math/commit/fe6313740b073640dbe5069c5695b23929d9c82a): retaining the actual neighborhood instead of an aggregate degree is decisive in the expansion inequality.
- Peer [exact carousel prime-module topology](https://github.com/eliottcassidy2000/math/commit/9594c2d3a9d041771471ce6100196787567cc366) complements the deletion of *all* nonprime cases at the k10 frontier.

The conjecture remains open, with the local neighborhood-code geometry a concrete new restriction for subsequent search/proof.
