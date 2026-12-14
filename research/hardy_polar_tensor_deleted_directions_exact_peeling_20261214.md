# Exact polar tensor peeling cost with deleted directions

In a categorical tensor of k Brouwer–Haemers factors, delete r_i parallel isotropic triangle directions in factor i, with 0≤r_i≤3, and put R=Σr_i. The optimal number of seeds for local triangle peeling is **5k+R when R>0**, and 5k+1 if R=0. The latter is [Weil's full-host theorem](https://github.com/eliottcassidy2000/math/blob/43cfa5825d3276951cba4d2b8fea788f3a8b857a/research/weil_polar_tensor_exact_peeling_seed_number_additive_welding_20261214.md). The new mixed-host lower bound is [Ramanujan's mod-3 kernel dimension](https://github.com/eliottcassidy2000/math/blob/8e88dc177121f692ed89dba8dcadf44a3318842c/research/ramanujan_polar_tensor_smith_deleted_direction_switch.md): 2R+(5k−R)=5k+R. Any peeling seed set has to distinguish that kernel because two known values on a triangle determine its third even over F₃. This lower bound on the schedule does not depend on the data field.

## Nested directions and finite certificates

Take an anchor whose deletion count d is maximal. Normalize each factor independently using the cited isometry/similitude transitivity on ordered triples of distinct isotropic directions. Use Q=x₀²+x₁²+x₂²−x₃² and delete the first r directions from (1,0,0,1),(0,1,0,1),(0,0,1,1) to get G_r. Thus the retained directions of G_d are contained in those of any other factor G_r. All four graphs are connected and have triangles.

The one-factor seed certificates, with least-significant trit first:
- d=0: 0, 66, 51, 32, 52, 34
- d=1: 0, 36, 73, 33, 63, 15
- d=2: 0, 76, 1, 24, 60, 32, 23
- d=3: 0, 35, 63, 24, 14, 62, 13, 43

For every pair below, the full diagonal in G_d×G_r plus the named 5+r bridge labels peels all 6,561 sites. Each bridge has a neighboring diagonal label.
- (d,r)=(1,0): (19,22), (56,9), (23,39), (50,34), (47,62)
- (d,r)=(1,1): (75,41), (46,12), (78,5), (36,46), (3,12), (41,79)
- (d,r)=(2,0): (14,48), (5,44), (23,14), (25,19), (52,25)
- (d,r)=(2,1): (50,64), (29,64), (24,31), (76,10), (5,0), (4,67)
- (d,r)=(2,2): (70,16), (33,51), (56,36), (75,3), (55,22), (43,80), (49,62)
- (d,r)=(3,0): (65,60), (4,58), (24,73), (75,26), (26,52)
- (d,r)=(3,1): (48,50), (51,73), (19,69), (73,56), (43,30), (40,7)
- (d,r)=(3,2): (74,29), (39,68), (30,65), (34,31), (52,63), (69,80), (37,24)
- (d,r)=(3,3): (26,33), (16,58), (41,43), (31,78), (17,78), (72,49), (37,49), (37,50)

The [standalone deterministic replay](replay_hardy_polar_deleted_exact_peeling_20261214.js) verifies the four bases, nine pair certificates, diagonal attachment, and connectivity.

## Lift each bridge at unit seed cost

Duplicate the thin anchor into the next, thicker factor G_r. The existing peeling schedule embeds because all retained anchor directions survive in G_r. Hence the seeds reveal the entire duplicated-coordinate subgraph, providing full fibers over every diagonal label in G_d×G_r. If A consists of the old factors other than the anchor, one known A-address over a bridge b now suffices: take the bridge's neighboring diagonal label d₀, and let b' be the third label. From a known u over b one reveals each neighboring A-address v over b' by using the third A-address over the full fiber d₀. Similarly, from b' one walks back to b. Every factor of A is connected and nonbipartite, so sufficiently long walks of either parity connect any two addresses and can be synchronized across factors. Both bridge fibers fill. Having two full fibers in a pair triangle fills the third by the product rule, since every A-address lies on a triangle. Thus the pair certificate lifts to every size, with one new seed per bridge; when A has no factors the pair certificate applies directly.

The resulting budget is (5+d)+Σ_(i≠anchor)(5+r_i)=5k+R, as required. Choosing the anchor with *most deletions* is essential for the embedded old schedule to be legal. This is a local reconstruction theorem on particular finite graph hosts, **not** an unrestricted solution of Erdős #600.
