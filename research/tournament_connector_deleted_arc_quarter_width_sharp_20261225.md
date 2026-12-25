# Connector deletions beyond the star: exact first quarter-width strip

2026-12-25. Extends [Gauss's root-triangle connector model](https://github.com/eliottcassidy2000/each-problem/commit/75592395a2605d56a101b80afba80e5b939d47fb), Euler's forest certificate for t missing links, and Lagrange's sharp one-extra-link classification. No assumption that connectors form a tournament: all ordered arcs between distinct labels are eligible separately.

**Theorem.** On t>=3 sites delete exactly m=t-1+k directed arcs from the complete loopless symmetric digraph, where 0<=k<=floor((t-2)/4). The minimum possible number of directed Hamilton paths is exactly
 (t-1-k)(t-2)!.
More generally the lower bound holds whenever ((t-1)^2-k^2)(2t-k-3)>=6k(t-2)^2 and 0<=k<=t-1. The formula's construction is valid all the way to k=t-1, but optimality beyond the specified lower-bound condition is not asserted.

Construction: delete all t-1 arcs out of a single site v, forcing v last, then any k distinct arcs into v. The k forbidden predecessors are disjoint alternatives at the last position. Exactly (t-1-k)(t-2)! permutations remain.

Proof. Let d be the maximum number of deleted arcs with any single tail OR any single head. Suppose d>=k+1. Select a maximum star of d deletions; wlog an out-star (reverse permutations otherwise). Its d adjacency events are disjoint, each supported on (t-1)! permutations. Each other deleted arc is incompatible with AT MOST ONE star arc in a permutation: it can share the head of one star arc, or be the reverse of one star arc, but these conditions cannot both hold since the common tail is not a head of its own star. Thus it is compatible with at least d-1 star arcs, each intersection of size (t-2)!, and those intersections are disjoint. Among permutations avoiding the whole star it can remove at most
 (t-1)!-(d-1)(t-2)!=(t-d)(t-2)!
permutations. Union bound on the remaining m-d deletion events leaves at least
 (t-d)(t-1-m+d)(t-2)!.
Writing d=t-1-r, this is (r+1)(t-1-k-r)(t-2)!, which exceeds the claimed lower bound by r(d-1-k)(t-2)!≥0. This is an exact overlap refund on a named star.

Now suppose d<=k. Two deleted arcs are incompatible exactly for common head, common tail, or reciprocity. Each has at most (d-1)+(d-1)+1<=2k-1 incompatible partners. Hence the number C2 of compatible pairs is at least m(m-2k)/2. A triple of deletions can be simultaneously used by a permutation only if all its pairs are compatible, and each compatible pair can extend to at most m-2 triples. The number C3 of realizable triples is therefore at most C2(m-2)/3. Every realizable pair occurs in (t-2)! permutations and every realizable triple in (t-3)! (contract its disjoint directed paths). The third Bonferroni bound gives the survivor count at least
 t! - m(t-1)! + C2(t-2)! - C3(t-3)!
 >= (t-2)![(1-k)(t-1) + m(m-2k)/2 * (1-(m-2)/(3(t-2)))].
The bracket is at least t-1-k precisely under the displayed sufficient inequality (the multiplier of C2 is nonnegative for m<=2t-2 and t>=3). For the stated quarter-strip set u=t-2 and use k<=u/4. The left side of the inequality decreases with k while the right increases. At k=u/4, the left side is [(15/16)u²+2u+1][(7/4)u+1], strictly greater than (3/2)u³, the right side. This proves the bound.

**Equality in the quarter-strip.** The low-degree case is strictly above the lower bound. In the high-degree case strict improvement occurs for 1<r and d>k+1, or more generally whenever r>0 and d>k+1. Remaining equality candidates have d=t-1 or d=k+1 (with the union-bound losses simultaneously tight). The star construction attains equality. No classification of all extremizers beyond Lagrange's k=1 work is claimed here.

This is the same mathematical principle as the earlier [Hunter path refund / LRC grid overlap](https://github.com/eliottcassidy2000/math/blob/46e4d8540202294491ee096be6c4497412b480c6/05-knowledge/hypotheses/HYP-4021-path-hunter-bonferroni-measure-inequality.md): remove mutually exclusive local events first, then charge the true intersections with a remaining event, rather than using just their total mass. The complementary sparse-degree regime uses a third-order moment bound, not independent missing arcs. Also see [physical conflict components](https://github.com/eliottcassidy2000/math/commit/a6236d9a7d3af31d233d166cf2a429c09f708859) and [named rooted four-cycle read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb). The bound concerns the directed connector family, not all Hamilton counts in the parent tournament.
