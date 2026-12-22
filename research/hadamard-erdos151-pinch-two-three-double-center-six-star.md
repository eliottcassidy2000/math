# Partial pinch: low books (2,3) are universally removable

2026-12-22. In the minimum K4-free degree-nine NAE-selector obstruction, this extends the earlier [one/three seven-star repair](https://github.com/eliottcassidy2000/math/commit/514138431a169b802a0d3fc9c6c10dd7efe1c1e8) and [two/two](https://github.com/eliottcassidy2000/math/commit/be532ae5e9277af82b53cbf4e37ee325c79483f9). The only possible low-book pair at a pinch is now (3,3). This is not the general conjecture.

## 1. Source type guard

Replay the actual type-local projected-bank compiler of the one/three note, now with x low-mask popcount1 (320 states), y low-mask popcount2 (328 states), both low-two bijections, and the 120 minimal opposite relations R["2,1"]. Use exact 32-bit relations (bit operations on all 32 positions; signed representation is immaterial).
629,760 actual high-pair/permutation trials, 38,357 distinct relation pairs, 76 potentially failing trials. In every failure the two-port rim has p,q={14,9}, l=9. The one-port rim is one of:
- X: {9,1} or {9,9}, l=2 or 8 (single end or isolate);
- Y: {14,9}, l=1 (middle).
There are 16 failures for each of the four X variants, with permutations 132,231,312,321; 12 for Y, two for each of all six permutations. The reversed pair has the same guard. The exact code loops and maps from the previous notes apply with 32-bit relation positions. As before, actual type-local minimal states dominate the needed projection and enlargement only adds completions.

## 2. Geometric classification

Let o center, ab and cd high sides, ad low2, bc low3. U,V external high-mate triples. a,d have one exterior common site, so |U∩V|≤1. b,c have mask14 (H_b,H_c) and mask9 (L_b,L_c) for their two center arms; their low port mask9 consists of middle plus isolate. Opposite rim a shares H_c,L_c and d shares H_b,L_b.

### A. U,V have one common site w

That common site must consume the shared exterior low port on both sides, so b and c have the same isolate w, and their P3 middles coincide at t. Since their two arm masks both contain the isolate, both arms at a and d must see w too. Thus a,d are necessarily X with masks {9,9}, l=8, their isolate precisely w. The P3 middles t_a,t_d are distinct from each other and from t, and outside both triples; any contrary identification would give an additional low common neighbor or identify the two distinct high-mate middles.

At w, all four rims are high neighbors: the rim's B3 is attached to both rim mates and both arms. Its link is the same unique high-C4 center collar as o; in particular its remaining hub is adjacent to all four arms, and its four arms are independent. No identification of the two private hubs is assumed (they can coincide).

Remove SIX sites o,w,a,b,c,d. In each reduced exterior link take this proper palette:
- o,w: four arms 1, respective private hub 0.
- a: two arms and U normals 1, P3 middle t_a 0.
- b: H_b and t 1, L_b and U normals 0.
- c: H_c and t 0, L_c and V normals 1.
- d: two arms and V normals 0, t_d 1.
All labels are actual spokes, so b-to-t and c-to-t may differ, as desired.
Color all eight center-rim edges 0; all four rim edges 1. Every single-star exterior triangle is safe because each exterior link has a proper coloring. The two high sides share opposite normal colors; low ad has no exterior common site and bc has t with opposite colors. At either center each exterior arm has center spoke1, so the corresponding internal bit0 is safe regardless of the rim's spoke. There are no o-w or other internal edges; all center-rim faces have colors 0,0,1. Thus universal extension.

### B. U,V disjoint

b,c's middle/isolate pair must cross-identify exactly as in the one/three proof. Write U={u*,u1,u2}, V={v*,v1,v2} where u* = B3_b = B0_c, v* = B3_c = B0_b. Let t_a,t_d denote the P3 middles at a,d. The sole common B site on low ad must result from exactly one of
1. t_a=t_d outside both triples;
2. t_a∈V (t_d outside U);
3. t_d∈U (t_a outside V).

At any Y rim a, the high arm cannot equal H_c, since such an arm would see o, opposite rims, the center hub and the six disjoint triple sites: ten neighbors. Hence H_a=L_c, L_a=H_c. Since c's L_c sees u* and H_c does not, u* must be a normal of a rather than its isolate. For a Y rim d, H_d=L_b,L_d=H_b and v* is normal at d.

At u*, regardless of the geometry, eight named neighbors are a,b,c,H_b,L_b,L_c,v1,v2, since u* is the isolate at b and middle at c. In its link b,c are adjacent degree4, with disjoint neighborhoods partitioning these eight: {a,c,H_b,L_b}, {b,L_c,v1,v2}. At v* the mirrored statement has neighborhoods {d,b,H_c,L_c}, {c,L_b,u1,u2}. Hostility forces a ninth neighbor adjacent to at least two on each of the two shores, not to the already-degree-four hub sites. (Without ninth site the link is bipartite.) Use this exact condition, without assuming the ninth site is distinct from all other named sites.

#### B1. t_a=t_d=t0
Both rims a,d are Y. The site u* is a normal at a, so t0 is adjacent to u* and is exactly the ninth site at u* (not one of its eight names). In the link of u*, t0 cannot meet L_c since L_c is the high arm at a. Since t0 is also the middle at d and v* is a normal at d, it meets only one of v1,v2 (the two c-normal V sites); the second d-normal is v* itself. Thus the ninth site meets only one of {L_c,v1,v2}, impossible by hostility.

#### B2. t_a∈V
a is Y and d is X. Since L_c is H_a it does not see t_a, so t_a cannot be v* (which L_c sees), and is one of v1,v2. The site v* must be d's isolate and d has masks {9,1}: b's L_b sees v* but H_b does not, and the opposite d arms are these same two sites. The l mask on d is the normal singleton, since t_a is distinct from v*. Consider the link of v*. Its ninth site z cannot meet d: all nine neighbors of d are known, namely o,c,a,H_b,L_b,v*,v1,v2,t_d, and each other than the already known c,L_b,v* is a nonneighbor of v* from the rim charts (a does not see v* since t_a is a different V site). The two degree4 hub neighbors b,c cannot meet z either. Hence hostility requires z to see BOTH H_c,L_c, and at least two of {L_b,u1,u2}. But L_c=H_a sees all U, in particular both u1,u2. Triangle-freeness of the v* link forbids z from seeing either one, leaving only L_b, contradiction.

B3 is the reverse by symmetry. This exhausts the disjoint case. Together the exact guard and six-star repair in A exclude every low (2,3) pinch.

## Archive mechanisms
- [March S205 parallel/perpendicular metagraph fibers](https://github.com/eliottcassidy2000/math/commit/6cd1da2032bbfcca130f8b567b6e5c742df8c0e3) suggests the two distinct center lifts over the same rim.
- [November strong-six marked reblocking](https://github.com/eliottcassidy2000/math/blob/9e5548e381608ada0efd051871f6bb4a4ee6615a/05-knowledge/results/multiport_grammar_20261103/component/SIX_PROBE.md) suggests deleting exactly the two compulsory common centers together.
- [October shared-phase hostile support](https://github.com/eliottcassidy2000/math/blob/f5be7eb9b14690d21d80a5de711034e56248659c/05-knowledge/results/shared_phase_threshold_hostile_20261018b.md) motivates testing the actual single missing shore at the ninth site.
