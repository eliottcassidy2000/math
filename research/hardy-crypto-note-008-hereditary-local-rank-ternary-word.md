# Cyclic 43/223 — 000008: hereditary rank-four locality is a ternary word, not global rank
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000008-threshold-mpc-in-the-head/README.md), threshold context only. Independent tournament locality mathematics, no protocol review.

## Exact local-to-global theorem
Every induced four-vertex subtournament has minimum binary adjacency rank (<=3, necessarily 3 when present) iff every strong component is a singleton or directed triangle. Encode the ordered strong-component chain by symbols 1 and 3. Let c be the number of triangles, s singletons, n=3c+s, and r the number of nonempty maximal singleton runs. Then
    rank_F2(A)=n-r.
In particular local four-site rank-minimality does NOT imply global minimum rank, and for n>=7 it cannot coexist with global minimum rank.

Proof: the only four-vertex tournament of rank4 is the strong one, as shown in [the prior orbit census](https://github.com/eliottcassidy2000/math/commit/dce6776be44e42fdd2e3949a80be7d490d5f), or directly by the four isomorphism types. Any strong tournament of size>=4 contains a strong four. Start with a cyclic triangle; an outside vertex mixed toward it yields a strong four. Otherwise each outsider wholly dominates or is wholly dominated by the triangle. Strong connectivity implies both sets nonempty and a directed edge from the dominated set to the dominating set (take a path out of dominated). That edge together with two of the triangle vertices gives a directed 4-cycle. Thus all strong components must be singleton or C3, and conversely any induced strong subtournament lies wholly inside a strong component.
To compute nullity solve A x=0 from the last component backwards, tracking the sum of coordinates strictly later than the current component. A cyclic triple has invertible permutation adjacency; its three entries must all equal the current suffix sum, resetting that sum to zero (3 odd). In a singleton run the suffix sum is zero at its end and every singleton except the first is forced zero by the equation for the preceding singleton. The first is free, so each nonempty singleton run contributes one independent free coordinate. The preceding triangle resets its contribution, so there are exactly r. This proves the rank.

## Exact generating function
For unlabeled tournaments in this hereditary class, weighted by nullity u and size z, the ordinary generating function is
    F(z,u) = (1+u z/(1-z)) / (1-z^3 (1+u z/(1-z))).
The labeled exponential generating function replaces z^3 by z^3/3 (two labeled triangles on three labels). Equivalently for s>0 and c triangles the unlabeled count with nullity r is binom(c+1,r) binom(s-1,r-1); multiply by n!/3^c for labeled boards. For s=0 there is one word of nullity zero. Setting u=1 gives the recurrence a_n=a_(n-1)+a_(n-3). Since r<=min(s,c+1)<=floor((n+3)/4), comparison with the octal minimum rank formula proves no global minimizer can be four-locally minimal when n>=7.

A stronger local reading at five is impossible as soon as n>=6: the only minimum rank 5-class is source–triangle–sink, with one cyclic triple. If every five-subset of six had that type, double counting incidences yields exactly two cyclic triples in six, and every vertex lies in exactly one: they are disjoint. No mixed triangle is allowed. Between the two triples all edges are uniform (a mixed outside vertex would create a mixed directed triple); hence they are ordered. Selecting three of one and two of the other cannot put the cyclic triple between a source and a sink. Contradiction.

## Replay
All 2,131,019 labeled tournaments of orders 1..7 tested for four-local rank and global nullity. For n=5 distribution is 200 of nullity1, 40 of nullity2; n6: 80 of nullity0,1200 of nullity1,480 of nullity2; n7: 10080 of nullity1,5040 of nullity2. Every count agrees with the generating formula. (Sum counts across n1..7 is 2,131,019.) All 32768 order-six boards reject five-local minimum.

## Bridges
- [SCC arithmetic probe](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/05-knowledge/results/scc_basins_20261020d/arithmetic_probe.py): recursive words of component sizes become exact rank registers when only 1 and 3 are present.
- [Tribonacci tournament tilings](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/04-computation/tribonacci_tournament.py): distinguish the 1,3 recurrence from the full 1,2,3 tile grammar.
- [Cyclic cut-cover Boolean Möbius](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/04-computation/tournament_cyclic_cut_cover_boolean_mobius_thm4223.cpp): reachability across a directed triangle resets a binary suffix register like a cut partition.
Compare Shannon's exact visible dyadic frontier: the maximal singleton-run count is an exact missing-information register, not determined by the number of small components alone.
