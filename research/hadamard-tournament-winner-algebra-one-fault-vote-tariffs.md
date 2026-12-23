# Exact one-fault vote tariffs in a tournament winner algebra

Third mathematical rotation pass on source 000141: read its [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000141-simple-tractable-csp-algorithm/tex/intro.tex), [signed-table examples](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000141-simple-tractable-csp-algorithm/tex/tables.tex), and [surviving families/voting overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000141-simple-tractable-csp-algorithm/tex/survivors.tex). The example of a six-leaf rock-paper-scissors vote motivates this exact arbitrary-tournament question. No claim about the full CSP theorem or its formal proof build.

A finite tournament has the commutative idempotent winner operation W(a,b). A vote is a fixed binary tree whose leaves are labeled by tournament vertices. A named target v wins normally. Require its output remain v after replacing any one leaf by any vertex, adversarially. Each physical leaf occurrence is one fault location, even if many leaves have the same label. Let D(v)={v} union outneighbors(v). Call a tree weak at v if its output remains in D(v) after any one fault.

## Exact leaf tariffs and first obstruction

1. A source has a two-leaf robust vote (repeat the source label), and no one-leaf robust vote on a tournament with >=2 vertices.
2. A nonsource has a six-leaf robust vote iff there exists b in outneighbors(v) such that {v,b} out-dominates every other vertex. Equivalently b beats every predator of v. Otherwise no robust vote of size <=12 exists.
3. If v has two outneighbors b,c jointly beating every predator, but no single such guard, its exact robust tariff is 14.
4. More generally if a transitive k-element subset of outneighbors(v) beats every predator collectively, the robust tariff is at most 2^(k+2)-2. A necessary condition for any robust vote is that v is a two-king (each vertex is reachable from v in at most two directed steps). That condition is NOT sufficient, beginning already at seven vertices.

Proof of 1–4. The minimum robust vote, if finite, has both root children's nominal output v. Otherwise changing the child nominally equal to v must still make that child output v, since the other child has a different fixed output; the child alone would be a smaller robust vote. With both nominal v, both children must be weak at v. Conversely combining two identical weak trees makes a robust vote, because at most one subtree is corrupted. Thus minimum robust cost is exactly twice the minimum weak cost.

If v is not a source, a weak tree cannot have one or two leaves: a leaf nominally v is exposed to arbitrary substitution; a two-leaf tree contains the nominal v as a leaf, and corruption of the other leaf to a predator defeats v. Any weak root having one child that is a leaf requires its other nominal winner b to beat every predator of v, since the corrupted leaf can be any vertex. This is exactly the dominating pair condition, and b cannot be v. Conversely W(v,W(b,b)) is weak: in either possible fault location an outsider surviving the encounter with b must beat b, contrary to the condition. This gives cost three, robust cost six.

If no such b exists, a weak root cannot have a one-leaf child. A two-leaf child with nominal winner a has a possible-output set containing {a} and all its predators (change its other leaf). If that child nominally wins v, the other root child b has to beat all predators of v; if it nominally loses to v, the root requires all its possible outputs lie in D(v), so a beats every predator of v as well. Both impossible. In a three-leaf child there is a root leaf; if ALL its possible outputs lie in D(v), its other root winner must beat every predator of v. Thus in the split 3+3 a weak root is also impossible (if both nominal v then both require weak 3). Weak cost >=7.

For two guards b,c ordered so c beats b, W(v,W(b,b)) has threats only among the predators beating b. The subtree W(W(b,b),W(c,c)) has nominal c and every one-fault output lies in D(v), since any predator must lose to b or c. Combine these two subtrees: when the first is faulty c defeats its remaining threats; when the second is faulty v defeats any of its non-v outputs. This is a seven-leaf weak tree, so 14 robust exactly.

For the transitive-guard upper bound, first construct a universal-coverage tree on a transitive list of k guards, nominally its top guard, in which every leaf's path meets the nominal winner of sibling subtrees bearing every guard label. It has 2^k leaves: for k=1 duplicate the guard; for larger k combine such a tree omitting the second-highest guard (nominal top) and one omitting the top guard (nominal second). Each added sibling winner supplies precisely the missing mark. A weak tree at v with 2^(k+1)-1 leaves follows inductively by combining a nominal-v tree covering the lower k-1 guards (2^k-1 leaves) with the universal tree covering all k. A predator injected at any leaf meets a guard that beats it, and thereafter every nominal sibling is in D(v). Hence it cannot emerge outside D(v).

For necessity of the two-king property, take a nominal winning leaf labeled v and look at its sibling winners along the path to the root. They all belong to D(v), because v beat them (or tied its own label). A predator beating every vertex in D(v) would survive that same path after changing the winning leaf, contradiction.

## Exact finite obstruction to sufficiency of two-king

Use seven labels 0..6 with D(v) encoded as binary masks including self:
  [87,70,44,11,30,59,124].
Target 4 has outneighbors 1,2,3, who each beat exactly one of its predators 0,5,6. Hence target 4 is a two-king. The guards form a directed 3-cycle, and the predator shore forms another.

There is NO weak vote at 4, of any size. This is proved by a small closed antichain invariant. For a tree write (a,P) for nominal output and its possible outputs under a fault (including no fault). Every tree's P contains some marked set in the following row for a:
  a=0: {1}                      (mask 1, singleton vertex 0)
  a=1: {3}                      (mask 3, vertices 0,1)
  a=2: {68}
  a=3: {40}
  a=4: {17,48,80}
  a=5: {32}
  a=6: {64}.
Here every *number* is a mask, not vertex label; e.g. 17 contains 0,4.

Verification rule: for every pair of masks P from row a, Q from row b (including a=b), the combination
  (W(a,b), W(P,b) union W(a,Q))
contains at least one listed mask of its nominal row. There are only nine masks in the entire invariant, 45 unordered tests including repeats. This property was checked exactly; it is also direct from the displayed winner matrix encoded by D. Leaf possible-output sets are all vertices and contain the invariant sets. Monotonicity under enlarging P,Q gives induction for every tree, not just bounded size. Row 4 always retains one predator, since 17,48,80 each has a bit outside 30=D(4). Thus no weak or robust vote exists. The reachable-state closure independently contains 302 distinct (nominal,possible-mask) states, agreeing with this antichain.

## Complete finite census through seven sites

Enumerated one representative per tournament isomorphism class by relabeling orbits. For each vertex of each representative, priority-queue closure on the finite state space gives the exact minimum weak tree size: base leaves (a,all), then combining states uses the displayed rule and sums their leaf costs. Positive costs imply the first finalized state is optimal. The robust tariff is twice weak. Counts below are *vertex perspectives of an arbitrary representative of each class*, not rooted-isomorphism counts.

n=2: 1 class, robust cost 2:1, none:1.
n=3: 2 classes, cost 2:1, 6:3, none:2.
n=4: 4 classes, cost 2:2, 6:6, none:8.
n=5: 12 classes, cost 2:4, 6:25, 14:4, none:27.
n=6: 56 classes, cost 2:12, 6:132, 14:42, none:150.
n=7: 456 classes, cost 2:56, 6:1200, 14:626, 26:12, 30:2, 34:1, none:1295.
No two-king fails through n=6. The first failed two-king is precisely the seven-site example above (one perspective among all seven-site representatives).

Nonsource robust vote at 5 with no single guard is therefore not a coincidence: the exact tariff 14 comes from requiring a second guard. At seven the finite-state obstruction shows why two-step reachability is not enough. The unrestricted operation term may reuse label constants, but each physical leaf is independent under the fault.

Three archive joins: [recursive tournament symmetry dictionary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session248_recursive_symmetry_20261110/SYNTHESIS.md), [adversarial carousel pin defense](https://github.com/eliottcassidy2000/math/commit/152eb0ff0106738b66694b9f99c6a939ff3d2bf4), [marked cactus gluing](https://github.com/eliottcassidy2000/math/commit/2e76aff5a0ecd50d5badd42b61f811fcad57711c). A term can erase a fault only when its actual path of named comparisons permits it; ordinary tournament reachability says too little. No assertion about a general tractable language or open conjecture.
