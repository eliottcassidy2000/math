# Degree-nine pinch: the two/two-page branch closes by seven-star surgery

This strengthens the [five-star relation compiler](https://github.com/eliottcassidy2000/math/blob/dfbdfae1b6f928067295c02b6b59600806ef029f/research/hadamard-erdos151-degree-nine-pinch-low-page-one-two-five-star-compiler.md). A minimal K4-free degree-nine NAE selector obstruction cannot have a pinch with both low rim pages two. Combined with that earlier proof, its low rim pair must contain at least one three-page edge.

## Exact residual guard
Use all 320 actual type-local minimal projected states with a one-port low seam (rather than only the 12 abstract componentwise minima at these masks). Pair each with each and all six relative high-mate triple permutations, creating 614,400 high-pair relations, 7,339 distinct. Test each against every minimal opposite pair relation, with the one-port low alignment unique. Only TWELVE actual high-pair trials can be in an incompatible cycle. In every one both rim chart types have p/q masks 14,9 and low mask1: the center-contact pair has one HIGH spoke (mask14, to the full mate triple), and one low (mask9, to the P3 middle and exceptional mate-triple port); the sole external low-seam site is the P3 middle. The twelve trials are two sign states for each of six high-triple permutations.

This uses inclusion minimization at the type-local bank level first, so it preserves the actual chart. Larger actual sign banks cannot produce additional failures since they dominate one of their own type's tested minima. Similarly testing against all componentwise minimal opposite-pair relations is sufficient for detecting any potentially failing cycle. Thus every physical failure of the earlier five-star deletion has ALL FOUR such rim types.

## Named forced geometry

Let o be the center, rim a,b,c,d in order, high rim sides ab and cd, low ad and bc. Let U and V be the common exterior triples of ab,cd respectively. Denote by t_A the P3 middle shared by a,d (their sole exterior common site), and t_B that shared by b,c. Each individual middle is outside its high mate's neighborhood, so t_A!=t_B. They are not in U or V, and U,V are disjoint: any shared U,V site would be a second exterior common neighbor of a,d or b,c. All are outside N[o].

At each rim i, its two center arms are H_i (high, joins all three of its own U or V) and L_i (low, joins its own t and exceptional triple vertex). Opposite rim arms are the same two physical vertices, from the center square collar. **The high/low designations must swap between opposite rims.** Otherwise one physical high arm would see o, the two opposite rim vertices, the center's exterior hub, and all six distinct sites of U and V, giving ten neighbors. Hence H_a=L_c, L_a=H_c, H_b=L_d, L_b=H_d.

Write U_a for the two normal members of U at a, V_d for the two normal members of V at d; the exceptional site may vary at opposite high-mate endpoints, so do NOT identify these pairs with U_b,V_c. The link at t_A contains exactly the following eight known vertices:
```
a,d, L_a,L_d, U_a(2), V_d(2).
```
Indeed a and d are degree-four vertices of that link since their P3 middle sees two B-normal sites, the low rim mate, and its low arm. They are adjacent; their disjoint degree-four neighborhoods partition the eight known vertices. Because L_a=H_c sees all V and L_d=H_b sees all U, the link at t_A contains L_a--V_d (two edges) and L_d--U_a (two edges). Hostility forces a ninth site z_A; if absent the two independent neighborhoods give a bipartition. It must meet >=2 vertices on each side, as otherwise deleting one edge would suffice. It cannot meet a or d (already degree four), nor L_a (then it cannot meet either V_d site, leaving at most one possible neighbor L_d in the other shore), nor L_d symmetrically. So it meets **exactly all four normal sites** U_a,V_d. Consequently no edge joins any U_a site to any V_d site, triangle-freeness in this link. The same argument at t_B gives z_B and normals U_b,V_c.

The z_A,z_B identities may coincide with exterior vertices elsewhere; we never assume otherwise. In particular z_A might equal t_B, in which case the edge t_A t_B is present. Then z_B=t_A, since the eight previously known neighbors at each of t_A,t_B do not include the other t. No interior triangle uses t_A t_B because their rim-neighbor pairs are disjoint and neither sees o.

## Universal seven-star palette

Remove W={o,a,b,c,d,t_A,t_B}. Color the remaining graph by minimality (any legal coloring works). Use the following explicit exterior-spoke bits:
* At center o, all four arms receive 1, its private hub receives 0.
* At each rim i, both center-arm spokes receive 0, and all three of its high-mate exterior triple receive 1. Its P3 middle has been deleted. The remaining exterior link has only edges between the two arms and the triple, hence is properly split.
* At t_A and t_B, give their two low-arm spokes and any still-exterior z_A/z_B spoke bit 1, and their four respective normal triple spokes bit 0. The exterior reduced link is bipartite: all known arm-normal and z-normal edges cross, no normal-normal edges exist, and z cannot touch the arms; the two arms are different independent center-arm groups. If z_A=t_B, its spoke is internal and also gets 1.

Thus all triangles with exactly one removed vertex are safe. Now color all four center-rim edges 1, all rim-cycle edges (both high and low) 0, all four t-to-rim edges 1, and t_A t_B if present 1. Check all triangles with exactly two removed vertices:
- center-rim external arms have opposing spoke colors 1 and 0, so arbitrary internal bit works.
- high rim pair exterior triple has both spoke bits 1; the rim bit 0 works.
- low rim edge has no exterior common neighbor left; both original pages (o and its t) are removed.
- t_i-to-rim constituent has common exterior sites its two normal triple ports and low arm. Each pair of exterior spokes is opposite (0 vs1 on normals, 1 vs0 on low arm).
- If t_A,t_B adjacent, all four exterior common sites are normals (each z is the other t), so both spoke bits 0 and t_A t_B bit1 works.
There are no other internal edges. The internal wheel faces have two center bits1 and rim bit0. The additional faces a,d,t_A and b,c,t_B have rim bit0 and both t edges1. No other internal triangle exists. Thus every frozen palette extends, contradiction.

## Replay of physical type guard

Use `pinchFullBanks` and `pinchFullPairRel` produced by the preceding five-star replay, or regenerate from its standalone code. For each actual chart with singleton l and its inclusion-minimal SIX-bit bank, compute projected triple of masks (all B words; p/q both1; p/q both0), keep its p,q,l,id. There are 320 distinct chart+projection states. For each ordered pair and each permutation of B1,B2,B3, form the two center-phase relations by the earlier code. Test against the full 41 minimal opposite relations of low-length pair (1,1). Every failed trial's actual types must satisfy p,q={9,14}, l=1 at both rims. The independent replay counts are 614,400, 7,339 distinct relation pairs, twelve failed trials. For exact reproducibility use the earlier loops without globally minimizing Z before forming pairs, restrict to popcount(l)=1, keep source p,q. The complement-pair test has only one possible low-port bijection (identity). This audit distinguishes the actual type guard from the representative of an inclusion-minimal relation.

Archive connections:
- [Hardy physical pinch fixture](https://github.com/eliottcassidy2000/math/blob/db75fc5ba886e9c60f0ce1d67ac09c87c4cbff0b/research/hardy-erdos151-degree-nine-physical-pinched-two-triangle-fixture.md) (see verified path in the prior compiler) reminds us that a pinch must be handled as one component.
- [July canonical star switching quotient](https://github.com/eliottcassidy2000/math/commit/54927f1a1f4f0c0f5668c2c1ad5791e84a6645e3) motivates switching the opposite high/low arm labels using actual degree.
- [October shared-phase hostile support](https://github.com/eliottcassidy2000/math/blob/f5be7eb9b14690d21d80a5de711034e56248659c/05-knowledge/results/shared_phase_threshold_hostile_20261018b.md) suggests growing the set of removed vertices only where a named lock actually occurs.

The two/three and three/three low-page pinches remain; the argument is not a proof of general degree nine or #151.
