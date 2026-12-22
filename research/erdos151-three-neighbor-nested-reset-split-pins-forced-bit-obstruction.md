# Erdős #151: split nested pins remove every flexible three-neighbor minority obstruction

2026-12-22. Extend [Hardy's nested star compiler](https://github.com/eliottcassidy2000/math/commit/d48001efbef73ea640d22a6598f8fd1ef49abe43) and [Gauss's six-site obstruction atlas](https://github.com/eliottcassidy2000/math/commit/009a3ea7628eace2fb7dacdf5a7968cc3168239d). A nested obstruction to simultaneous uniform pins can be removed without flipping any edge outside the minority's star, by allowing the original center to change more than one spoke. It is the flexibility of individual marked bits, not the existence of a uniform nested word, that matters.

## 1. Exact local split-pin law

In a K4-free graph of maximum degree nine with an induced chordless center cycle, assume each center exterior link is bipartite and every rail has <=3 actual exterior pages. At one center c choose a three-page independent port {v,p,q}. If its proper exterior link coloring is constant the cycle already extends. Otherwise let v be the unique minority (complement the base phase as desired). Assume v has exactly THREE neighbors S={x,y,z} in the exterior link of c.

The center has at most seven exterior neighbors. Thus after the port and S there is at most one more outside vertex w. In the proper base bipartition, the majority port p,q and all S have the same bit, and v the opposite. There are no edges between p,q and S, no edges within S, and the port is independent. Also w is not adjacent to v by definition of S. Therefore the only edges in the center link other than v--S go from w to a subset of S union {p,q} (if w absent or on their base shore there are no such edges).

Let H be the induced graph on the exterior neighbors of v. It is triangle-free, has at most seven vertices, and S is an independent named triple in it. A legal star word h on H defines the new colors h(x) of vx for x in S and preserves all exterior triangles when recoloring the entire exterior star of v. Other frozen exterior edges, including w--S and w--{p,q}, do not change because w is not a neighbor of v.

Give the port v,p,q a common new spoke bit b.

- If w is absent, or does not have both edges wp,wq with OPPOSITE frozen colors, choose b opposite the common frozen color of its edges to p,q (arbitrarily if neither edge exists). Give w the same spoke bit b, and every S spoke the opposite bit. This alone is legal for the center link and no exterior recoloring is needed.
- Otherwise both wp,wq exist with opposite frozen colors. The spoke at w must be 1-b. For i=0,1 let T_i be the subset of S adjacent to w by an edge of frozen color i. They are disjoint. Given a legal h on H, the center link can be colored with common bit b **if and only if**

    h(x)=1-b for all x in T_(1-b).

Indeed vx forces the spoke at x to be 1-b precisely when h(x)=b. An edge wx forces the spoke at x to be b precisely when its frozen color equals 1-b. The two demands conflict exactly at x in T_(1-b) with h(x)=b. All other choices of the S spokes are unconstrained or have a single demand.

So the exact nested reset criterion is either a legal H word with T_0 all zero or one with T_1 all one. These are weaker disjoint pins, not a demand for all three original marks to be uniform. If satisfied, all exterior triangles are preserved, the center has a constant port, and the remaining center path can be filled by complementary proper words: with <=3 common sites at least one of two complements is compatible with any fixed incoming word, since two failures would require all four distinct paired bit patterns.

## 2. The obstruction requires a forced individual marked bit

Since T_0,T_1 are disjoint subsets of a three-set, one has size <=1. Thus if each marked bit is individually flexible in some legal H assignments (not necessarily jointly), the split-pin reset always succeeds. In particular it works for EVERY bipartite H, regardless of its directed inequality cycles, by choosing suitable proper colorings. No hypothesis about the other endpoints' exterior links is needed. The actual recoloring changes only exterior star edges of v (at most |V(H)|<=7); the center may change multiple spokes.

There is an equivalent useful local classification. The set P of projected legal assignments to S is majority-closed because H legality is a conjunction of two-literal clauses, each preserved under coordinatewise majority. If it has a constant word, the old compiler works. If it has a complementary pair, the split pins work: a singleton smaller T_i can realize either bit. If neither is present, then P contains at most one word from each of the three mixed complementary pairs. A one- or two-word family without a complementary pair has a constant coordinate. A three-word family with no constant coordinate must be all three singleton words or all three doubleton words (one or two singleton choices force a common coordinate). Their majority is a constant word, contradiction. Thus every failing projected bank has a forced bit. This proves the genuine obstruction is not just a blocked uniform word but an individual forced mark.

A forced bit can only occur in a nonbipartite H. More specifically its 2-SAT implication certificate is an odd alternating color walk from the forbidden literal to its complement. A shortest such walk has no repeated literal; take its first repeated physical vertex, which must be repeated in opposite state. The intervening simple odd cycle is alternating except at its seam and forces one bit at that seam. The earlier path propagates this forcing back to the marked coordinate by contraposition. In a triangle-free H on <=7 sites the cycle has length five or seven and the distinct prefix before that cycle has at most two additional vertices. This is a precise forced-bit search target (not a claim of full reducibility for nonbipartite links).

## 3. Exact census: all six-site triple obstructions discharged

Independent enumeration of unlabeled triangle-free graphs, with labeled freeze colors and independent marks S, confirms the following counts. Counts weight each graph isomorphism type once; colors and mark subsets on that chosen labeled representative are not quotiented by automorphisms.

    n=6: 38 graphs; 42,573 (graph,freeze,mark) cases for 1<=|S|<=3.
         42 two-mark failures; 4 three-mark failures, all bipartite.
         The unique three-mark failing graph is C4 with two leaves attached
         to the same vertex. All four bad triples have a complementary projection.
    n=7: 107 graphs; 677,805 cases.
         1,686 two-mark failures (1,444 bipartite +242 nonbipartite).
         902 three-mark failures (684 bipartite +218 nonbipartite).
         708 of the 902 have a complementary projection and are discharged.
         The remaining 194 all have forced marked bits. Across these banks
         there are 394 disjoint T0,T1 partitions that block the split-pin test.

Thus if v has at least three center neighbors, |H|<=6 and every three-neighbor minority case now closes (including Gauss's cyclic square-with-leaves obstruction). At seven sites all 684 bipartite triple failures and 24 nonbipartite triple failures are discharged. The 194 residual projected banks are not claimed to be physically unavoidable: the surrounding center may admit another port choice or another exterior repair.

### Reproduction

Generate graphs of n+1 by adjoining a vertex with any independent neighborhood to every representative on n vertices; canonicalize under all vertex permutations to retain exactly one adjacency bit mask per isomorphism type. For each graph with edge list E, keep every independent S with 1<=popcount(S)<=3. Generate all allowed freeze masks from each possible spoke word x: on an edge with equal endpoint bits a, frozen color must be 1-a; on unlike endpoints either color is allowed. This populates the exact table good[freeze] of legal words. The following inner loop reproduces the key bank classifications; use all independent S of size three for the split-pin counts:

    P = set(x&S for x in good[freeze])
    if 0 in P or S in P: continue
    complementary = any((x^S) in P for x in P)
    blocked_partition = 0
    for T0 subset S:
      for T1 subset (S\T0):
        if not any((x&T0)==0 or (x&T1)==T1 for x in P):
          blocked_partition += 1

For the six-vertex classification the sole triple-failure graph has edges 02,03,04,05,12,13, and a sample freeze mask 22 in that order, S=50 (vertices 1,4,5), legal full words 3,35,44,60. Its projection contains a complementary pair, as predicted. The n7 counts were recomputed over the 33 failing graph shapes using the same freeze-word construction, not inferred from the forest census.

## 4. Three history splices

- [May/July apex-majority half-step shift guard](https://github.com/eliottcassidy2000/math/commit/a342392d0f57d83c9e1f6f2a4a8371b3cca005f9): a single half-step can block a full parity class; two opposite guards are the exact residual. Here the two opposite edge colors from w to p,q are the only way to need a nested split pin.
- [June signed pairwise LRC phase census](https://github.com/eliottcassidy2000/math/commit/a0ede00a009db877869a42ce3eee1364d606deb9): preserve actual phase choices rather than assuming an all-plus optimum. Here the two global target phases have different disjoint required mark subsets.
- [March OCF depth-width obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): width counts alone forget the operative odd-cycle contacts. Here a genuine forced bit requires an actual named alternating odd implication walk, not merely the presence of an undirected cycle. These transfers are mechanisms, not deductions of the other conjectures.

The remaining distinct-three-page cycle problem now includes minority degree <=2 or the forced-mark residual in the degree-three case; there are also more general cyclic center networks and higher page caps. This does not resolve unrestricted Erdős #151.
