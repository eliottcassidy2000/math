# Erdős #151: prune marked neighbors, or keep the isolated leaves

Call an edge free if it is in no triangle, and a set safe if it contains no ambient maximal clique of size at least two. Two local results handle some placements of free edges at maximum-degree vertices. Neither claims unrestricted #151.

## 1. An unmarked degree-nine center can survive pruning

Let G have maximum degree nine and let v have degree nine and no incident free edge. Write S=N(v), U=V−N[v], and let P be the degree-nine vertices of S that meet a free edge. Every free edge from p in P ends in U: an edge within S has v as a witness to a triangle. Thus each p has at least one free neighbor in U. Let X⊆U meet the free-neighbor set of every p in P (one may instead meet their full exterior neighborhoods). If n−|X|≥40, G has a safe ten-set. In particular this holds when n≥49 and at least one maximum-degree vertex is unmarked, with no restriction on where other free edges occur.

Proof: deleting X preserves the degree of v and lowers the degree of every p in P. Any surviving edge that becomes free only after deletion has lost a common neighbor, so both its endpoints lost degree; it cannot now touch a degree-nine vertex. There is consequently no touched degree-nine vertex in the closed neighborhood of v in G−X. Apply [the local uncapped no-touch theorem](https://github.com/eliottcassidy2000/math/blob/9ae9ecf5f504dc300f9d94b7297cbfe3a49198de/research/erdos151_degree_nine_local_no_touch_center_20261214.md). A clique of G contained in G−X that is maximal in G is also maximal in G−X, so the safe set lifts. Conversely, any counterexample with an unmarked center must have transversal number of these exterior-neighbor lists greater than n−40, not merely a nonempty list.

The key distinction is between an old free edge (its endpoint can be demoted by removing *any* neighbor) and a newly free edge (both endpoints are demoted automatically). Pruning therefore does not require preserving the free-edge set.

## 2. A marked center: count only outsiders avoiding its isolated neighbors

This part is valid for every maximum degree d. Let v have degree d, S=N(v), and let I be the isolates of G[S]. These are precisely the neighbors joined to v by a free edge. Put T=S−I, m=|T|, e=|E(G[T])|, and
[
U_0=Vsetminus (N[v]cup N(I)).
]
Write D=Σ_(a∈T)(d−deg(a)). Let r count the degree-d vertices in T that have a simple free mate in U_0, meaning an outsider with exactly one S-contact, a free edge to that parent. If no safe (d+1)-set exists, then
[
2|U_0| le (d-1)m-2e+r.
]
The inequality may use any upper bound on r, including m, the number of full-degree sites in T, or the number of such sites with free contacts in U_0.

Proof: S is safe, since all cliques in it extend through v. Any outsider in U_0 with zero S-contacts extends S. An outsider with just one S-contact also extends S unless that contact is free. So there are w simple free mates and every other outsider in U_0 costs at least two S-contacts. There is at most one simple mate per parent under failure: remove a parent and insert two of its simple mates, nonadjacent because their edges to the common parent are free. This gives a safe (d+1)-set and keeps all of I. All the counted contacts go to T. At most D parents of simple mates have deficient degree, and by definition at most r have full degree, so w≤D+r. The total supply into T from outside N[v] is at most (d−1)m−2e−D. Combining lower demand 2|U_0|−w with supply yields the inequality. Since 2e≥m, a coarser sufficient condition is 2|U_0|>(d−2)m+r. The proof is uncapped in all free edges.

For d=9 and n≥40:
* If v has two free neighbors and their union of neighbors outside N[v] has size at most two, its safe ten-set exists: m=7, e≥4, r≤7 and |U_0|≥28, giving 56>55. This includes two free neighbors of degree at most two each.
* If v has three free neighbors whose union outside N[v] has size at most five, it exists by 2|U_0|≥50>48.
* If v has one free neighbor which is a leaf, it suffices that at most three full-degree link sites have simple free mates. Then 2|U_0|≥60>59. With arbitrary mark placements this same leaf test works at n≥43 by r≤8. More generally at n≥45 it suffices that all the free neighbors of one degree-nine center have degree at most three: if k=|I|≥1 then |U_0|≥n−10−2k and the upper bound is at most 8(9−k).

## Distinct archive draws and next check

* [Eight-wire butterfly endpoint moments](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/05-knowledge/results/cauchy_eight_wire_butterfly_mixture_two_hidden_characters_20261211.md): the boundary report suppresses irrelevant interior state. Here the correct report after pruning is whether a free endpoint retains degree nine, not the full edge inventory.
* [Hofstadter Q silver-ratio jitter](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/01-canon/theorems/THM-4630-hofstadter-q-jitter-is-the-silver-ratio-arma-fixed-point-rho1-equals-1-minus-sqrt2.md): separate the exact recursion from its additional statistical closure. Here the exact exterior supply is separate from the condition making every outsider spend two contacts.
* [Spectral-quartic discriminant reduction](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/01-canon/theorems/THM-2245-degree-fourteen-spectral-quartic-discriminant-reduction.md): once the generic branch is removed, retain the singular mark instead of assuming it away. Here the unresolved center has many full-degree simple-mate parents, or a large isolated-neighbor shadow.

The next exact test is to add back outsiders in N(I) whose only isolated-neighbor contact can be traded for that neighbor, and apply the exclusive rectangle marks to any resulting double-free support chart. The present count intentionally uses only U_0, and does not assert that arbitrary marked links satisfy the inequality in the other direction.
