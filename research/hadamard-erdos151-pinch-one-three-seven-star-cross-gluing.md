# Degree-nine partial pinch: low books (1,3) also universally removable

2026-12-22. This returns to the physical five-star compiler after the collaborative fully pinched cubic closure. It eliminates a partial-pinch branch not covered by that closure. Combined with the earlier (1,1),(1,2),(2,2) results, a surviving pinch in a minimal K4-free degree-nine NAE obstruction must have low rim books (2,3) or (3,3).

## 1. Actual chart guard

Use the [93-root atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md) and [five-star compiler](https://github.com/eliottcassidy2000/math/blob/dfbdfae1b6f928067295c02b6b59600806ef029f/research/hadamard-erdos151-degree-nine-pinch-low-page-one-two-five-star-compiler.md). At a rim chart B is P3 (middle 0, ends 1,2) plus isolate 3; high mate mask14; p,q are center-arm masks, l low-mate mask.

Retain the actual chart identity before componentwise minimization across chart types. Within each chart, take all inclusion-minimal six-bit feasible banks, project to the three 16-bit B-word masks (all, p=q=1, p=q=0) exactly as before. Deduplicate on (p,q,l,three masks); 684 states (including 36 for l=0, 376 for popcount(l)=2). Swapping p,q has no effect on these masks.

For the ordered high pair with low exterior counts 0,2, pair all these actual states, enumerate six high-triple identifications, form the exact two common-phase relations and test against all 38 oppositely ordered componentwise minimal relations, with both low-port bijections. The 81,216 trials produce 1,995 distinct relation pairs and only 32 possible failures. The zero-port rim must have {p,q}={9,1} or {9,9}; the two-port rim must have {p,q}={14,9}, l=9 (middle and isolate). The allowed high-triple permutations in the stored order are 132,231,312,321, with four failures for each of the two zero-port types. Since larger banks dominate type-local minima, this is exhaustive. Reverse the high pair to apply the identical guard to the other side of a potentially failing five-star cycle.

To reproduce, run the linked compiler up to generating Zmin and R, retain an additional Map actual indexed by [r.p,r.q,r.l,...a] at the line states.set(...), storing {...r,a}. Then form the pair relation from its exact loops, for actual x with l=0 and actual y with popcount(l)=2, use the same six permutations and against R["2,0"] the same two gluing tests. Retain the source (x,y,p) whenever any opposite minimal relation could fail. Pseudocode:

```
for x in actual with l=0:
 for y in actual with pc(l)=2:
  for p in permutations(1,2,3):
   r = exact_high_pair_relation(x,y,p)  # two phases, 16-bit relations
   if any(not join(r,b,low_permutation) for b in R["2,0"]
          for low_permutation in permutations(0,1)):
      report(x.p,x.q,x.l,y.p,y.q,y.l,p)
```

## 2. The forced cross-identification

Let o have rim a,b,c,d, high sides ab and cd, low ad (one page), bc (three pages). Denote by U,V the three external common sites of ab,cd. They are disjoint: a,d see all U,V and have no exterior common site. The zero-port a,d have P3 middles t_a,t_d outside both triples and distinct (again by low ad). On b,c the two external common sites are B0 and B3. Since B3_b belongs to U and B3_c to V, the only gluing possible is cross: B0_b=B3_c=v* in V and B0_c=B3_b=u* in U. Write U={u*,u1,u2}, V={v*,v1,v2}. 

At b, call its center arms H_b (mask14) and L_b (mask9); at c similarly H_c,L_c. Opposite rims share the exact two arms, so a shares H_c,L_c and d shares H_b,L_b. Now c's low arm sees its B0=u*, whereas its high arm does not. This is a common site of a and c. Thus a's isolate must be u*, only L_c attaches to it, and its chart is {9,1}, not {9,9}. Similarly d isolate v* attaches only L_b. The rest of each rim chart is completely forced by the marked masks, including the normal pairs U\{u*}, V\{v*}.

At u*, the eight named neighbors are a,b,c,H_b,L_b,L_c,v1,v2. The neighboring high sites b,c have degree four in its link, hence their disjoint neighbor sets partition those eight sites:
```
{a,c,H_b,L_b}, {b,v1,v2,L_c}.
```
The extra link edges include a-L_c. Hostility (edge-bipartization at least two) forces a ninth site z_u, adjacent to two sites on each shore, and not to b,c (already degree4). It cannot meet a because a's nine neighbors are all known, and none can be z_u: the remaining candidates H_c,t_a,u1,u2 and o,d are either prohibited by the rim charts, already identified as nonneighbors of u*, or not neighbors of u* (H_c mask1 at a, t_a isolate in B_a, U normals independent of u*, o has no external triple sites, d sees no U). More explicitly the neighbor set of a is {o,b,d,H_c,L_c,u*,u1,u2,t_a}; all entries other than already-known b,L_c,u* are known nonneighbors of u* from a's chart or the disjoint B shore. Hence z_u sees H_b,L_b and two of {L_c,v1,v2}. The analogous z_v sees H_c,L_c and two of {L_b,u1,u2}. No assumption that z_u,z_v are distinct, or do not coincide with exterior vertices in other stars, is necessary. Since u*,v* are both joined to b,c, they cannot be adjacent in the K4-free host.

After deleting seven sites W={o,a,b,c,d,u*,v*}, the reduced exterior link at u* has only the star centered at z_u: the five other vertices H_b,L_b,L_c,v1,v2 are independent. This follows from the actual d and c charts (neither d-arm sees v1,v2; L_c sees no V normal), and the center collar arms are independent. Similarly at v*.

## 3. Universal explicit seven-star palette

Color the remaining graph by minimality. The following proper colorings of each exterior link work for *every* frozen coloring:
- o: four arms 1, private hub 0.
- a: both arms H_c,L_c and normals u1,u2 get 1, t_a gets 0. d: both arms H_b,L_b and V normals 1, t_d 0.
- b: H_b is 1, L_b and U normals 0. c: H_c is 1, L_c and V normals 0.
- u*: all three arm spokes H_b,L_b,L_c get 1; each of v1,v2 adjacent to z_u gets 1, the other normal if any gets 0; z_u gets 0. v* symmetrically: H_c,L_c,L_b get 1, normals adjacent z_v get 1, any other 0, z_v 0.

All single-star exterior triangles are safe (their new edges have different colors); the only edges in the last two exterior links meet the center of the indicated star. All center-rim edges now get 0; all four rim edges get 1. The remaining six internal edges take:
```
a-u* = 0, b-u* = 0, c-u* = 1,
b-v* = 1, c-v* = 0, d-v* = 0.
```
Check two-site triangles: center-rim have center's arm bits 1 and internal bit0. High rim sides have normal pairs opposite (a1/b0, c0/d1). Low sides have no external common sites remaining. The u* edges to a,b have only common exterior arms (L_c for a, H_b/L_b for b) with u* color1, so bit0 is safe; u*-c has common L_c,V normals with c color0, so bit1 is safe. Symmetrically for v*. An extra z cannot be adjacent to any of that site's three removed rim neighbors: they have their full nine known neighbors, and their chart rules exclude such a new common site. Or directly, z_u cannot meet a,b,c by the just-established shore rule and degree4 of b,c in the link of u*. The same holds for z_v. There are no more internal edges. Center triangles have bits 0,0,1; the four further internal triangles (ab u*, bc u*, bc v*, cd v*) have both colors. Thus the extension is universal, contradiction.

This removes the low (1,3) pinch without using the all-order cubic closure. No proof of unrestricted #151 is claimed.
