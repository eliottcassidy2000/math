# Exact one-final-read budgets beyond cactus graphs

Parmenides proved the physical cactus law [in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797017997883149), in the setting of [Fermat's last-adaptive-query model](https://app.slack.com/archives/C0CR5PHT4LR/p1797017934000389). The relevant units are series classes of the cut space, not necessarily physical cycles.

Let a finite connected loopless multigraph G with at least one edge specify the pairs we may read. A truth is a vertex labeling over a nontrivial group, modulo common left multiplication, and the report on oriented uv is g_u^{-1}g_v. Fix a prefix of repeated edge queries and then allow one adaptive physical edge query. At most t ≥ 1 reports in the whole transcript may lie.

**Theorem.** Delete the bridges and decompose the remaining edges into series classes (two distinct edges are equivalent if they are a two-edge cut). Suppose each such class has size k ≥ 2. Then the exact budget is

    1 + 2t times the number of bridges + sum_classes [(t+1)k - 2].

In particular this works for any graph obtained by replacing every edge of a 3-edge-connected loopless multigraph by a path of length at least two. It is independent of how those paths meet at the core vertices. For K_(2,r), r ≥ 3, the answer is 2tr+1. At t=1 every bridgeless graph under the theorem's hypothesis attains the ordinary prefix lower bound sum over the classes of 2k−2, while still locating a lie with only one final query.

## Lower bound

Any two distinct truths must disagree on at least 2t prefix coordinates. Otherwise split their at most 2t−1 disagreements into at most t−1 for one truth and at most t for the other. Answer the final query according to the latter and the two remain indistinguishable. For every nonempty proper vertex set, a two-valued change of labeling realizes its cut as a disagreement support. Thus every cut must have weight at least 2t, where weight is prefix multiplicity. Each bridge pays at least 2t.

After the bridges are removed, the series relation is transitive: over F2 the symmetric difference of two cuts is a cut. For a class C of size k, contract every component left after deleting C from its bridgeless component. The quotient is a k-cycle, allowing a digon. Indeed it is connected and bridgeless, and removing any two quotient edges disconnects it. A spanning tree therefore omits at most one edge, and connected bridgelessness forces a cycle. The same quotient in the full graph is obtained by attaching the bridge trees before contraction.

Every two distinct multiplicities in C sum to at least 2t. There cannot be three edges of multiplicity exactly t. To see this, orient the cycle consistently (invert reports as needed), fix an element h ≠ 1, and put the same report h on each prefix copy of one of the three edges, with all other reports equal to 1. The transcript can be repaired on any one of the three edges: replace h by 1 on its own edge, or 1 by h^{-1} on one of the other two. Each gives a group labeling on the quotient and hence on G, spending exactly t lies. Every physical edge has at most two possible reports among those three truths, so one last query cannot resolve them.

If all multiplicities are at least t, at most two can equal t and the required cost follows. If the smallest is a<t, every other is at least 2t−a, giving at least kt+(k−2)(t−a) ≥ (t+1)k−2.

## Upper bound

Give bridges multiplicity 2t. Give two edges in each series class multiplicity t and all others t+1. Every cut has weight at least 2t, and a tight cut consists of one bridge or the two marked edges in one class. For arbitrary group truths g and g', differing reports are exactly edges joining different relative-label parts g'_v g_v^{-1}. If the total disagreement weight is exactly 2t, there are only two nonempty parts: summing the cuts of three or more parts would force disagreement weight at least 3t. Thus tight disagreement supports are precisely of the stated cut types.

If three truths fit a prefix, their error sets all have size t and are pairwise disjoint by the distance bound. Comparing each pair, its disagreement set is exactly the union of those two error sets. Every entire edge bundle that meets one error set must lie in that set, by intersecting the two unions that contain it. A one-edge tight cut can no longer occur, since it would have to split its bundle. The other tight cuts, of two whole edges each, would then give three marked edges in a single series class, which the allocation excludes. Thus at most two truths survive, both out of lies if there are two, and one physical edge where they differ resolves them.

## Binary classifier and exact replay

For binary labels on any connected physical graph, a prefix works if and only if (i) every cut has multiplicity at least 2t and (ii) its tight cuts contain no triple U,V,U XOR V (cuts are sets of edges). Under (i), three surviving truths translate to three pairwise tight differences, giving the obstruction. Conversely the truth words 0,U,V for any such triple have a coordinatewise majority word at distance t from each, and the final binary report cannot separate three truths. This gives a finite exact test without enumerating lie transcripts. In the replay each prefix multiplicity was at most 2t, so the replay certifies the capped cases; the proof above permits arbitrary multiplicities.

The following table is from enumerating all capped multiplicity profiles of total at most the claimed prefix optimum, and testing (i)–(ii). For thetas, the digits are the three internally disjoint path lengths.

| Graph | Prefix optima for t=1,2,3 |
|---|---|
| theta-222 | 6, 12, 18 |
| theta-233 | 10, 18, 26 |
| triangle | 4, 7, 10 |
| theta-223 | 8, 15, 22 |

Total tested: 4,769,232 profiles. The group-valued theorem does not rely on the replay.
