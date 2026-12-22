# Erdős #151: simultaneously forced two-end edge, degree-five exact cost five

This is a small physical model for the obstruction left by the [min-star closure theorem](https://github.com/eliottcassidy2000/math/commit/b42425c726c3ecafb6d43fd66ff50f29695d11a8). It is not a counterexample to #151, nor is it a full rail-cycle gadget. It shows that BOTH endpoint-star repairs can fail even at maximum degree five, with a genuine exact unrestricted compensating cost.

## Eight vertices, two opposite-end C5 wheels
Take vertices u,v,a,d,b,c,e,f. Include central edge uv and its two pages uva,uvd. At u add spokes ub,uc and rim path a-b-c-d; at v add spokes ve,vf and rim path a-e-f-d. The complete edge set is
```
uv ua ud ub uc va vd ve vf ab bc cd ae ef fd
```
K4-free: the link at u is the induced five-cycle v-a-b-c-d-v, at v the induced five-cycle u-a-e-f-d-u, and other vertices have degree <=4; their links contain no triangle. Alternatively list all eight triangles: uva,uvd,uab,ubc,ucd,vae,vef,vfd. Maximum degree is five, maximum exterior book size two.

Freeze the legal starting palette:
- uv=0;
- ua,ud,va,vd=1;
- ub,uc,ve,vf=0;
- ab,cd,ae,fd=0;
- bc,ef=1.

Both pages have uv as minority. The forced-bit closure in the u-star starts at v, reaches a and d, and then b and c. The edge bc is a conflict (both old u spokes zero, bc one). So no legal coloring differing only on the u-star can change uv. Symmetrically the v-star reaches e and f and hits conflict ef. Thus both stars fail. The two forced-bit certificates share the actual central edge and its TWO pages with consistent physical edge colors; they are not separate local models.

Degree five is optimal for even a single forced star in a K4-free graph, since a forced star needs a rooted odd cycle in a triangle-free neighbor link, of length at least five. Hence this simultaneously forced physical example is at the first possible degree.

## Exact unrestricted compensation cost and mask count
To change uv, each of its two old-minority pages needs at least one of its two majority spokes changed. Choose one among ua,va and one among ud,vd. Every selected spoke is itself the minority of a second triangle: ua in uab, ud in ucd, va in vae, vd in vfd. Their two majority edge options are, respectively, {ub,ab}, {uc,cd}, {ve,ae}, {vf,fd}. These four sets are disjoint, and contain none of the first-stage spokes or uv. Thus at least one additional edge change per page is necessary, giving a total of at least FIVE.

Five changes suffice: flip uv, ua, ud, ab, cd, leaving all other edges intact. Directly every triangle remains NAE. There are exactly fourteen minimum masks. At cost five choose one spoke for each first-stage page and one of its two second-stage options (4*4=16). The only invalid choices are ua,ud both chosen with ub,uc as their repairs (would make ubc all one), or va,vd both chosen with ve,vf (would make vef all one). All other combinations satisfy the eight listed triangles. A legal minimum repair is simultaneous; no assertion about a sequence of individually legal flips.

This is distinct from the three-edge lower bound for opening an entire frozen rail in the guarded cycle construction: the endpoint target here is a specified edge, not an arbitrary opening, and the host is smaller. It demonstrates why the protection cost cannot be inferred from the minority-star degree or a single local edge. In a center-cycle proof one still has freedom to choose a different reset edge.

## History splices
The [March 5 arc-reversal THM-012](https://github.com/eliottcassidy2000/math/commit/dfba492a2586cfc07e329687f7acca34cae8f641) prompts holding the chosen central edge rather than minimizing over any change. The [October Paley K6-P6 terminal](https://github.com/eliottcassidy2000/math/commit/153477e7ee81afab2a290a2b773c86ce8b93455b) distinguishes actual missing-path carriers from aggregate spectra; here the two end wheels share their two pages but not the four interior path vertices. The [March two-path-cover involution](https://github.com/eliottcassidy2000/math/commit/9236511148700ffdce573cf834582300d8378735) inspires comparing the four choices on the opposite page pairs before the two internal conflict cancellations. These are mechanisms, not consequences of the older claims.
