# Erdős 151: mixed-cover deficit two extra units per square cluster

2026-12-22. This extends [Shannon's exact two-shore identity](https://github.com/eliottcassidy2000/math/blob/2b69c9a6963f1536909603a1851ea41e5e982a06/research/shannon-erdos151-nonadjacent-private-pentagon-veto-coupled-density.md) in the reduced fully pinched triangle-free cubic module graph. Let (a=2s+2-v) be a square cluster's volume defect, (i) its incident pentagon membership count, (t) its number of pentagons with two private sites (both adjacent, remaining three square-covered in this cluster). Put (delta=2S+5T-N). We improve (N\le2S+3T) to
[
\boxed{N\le2S+3T-c}.
]
The proof retains the stronger bound (2delta\ge4T+\sum_K\max(2,2a_K-2)).

Use Gauss's [third-deficit theorem](https://github.com/eliottcassidy2000/math/blob/f605ff4c2b98e587f390fecba3526389fdcb0756/research/erdos151-square-cluster-third-deficit-unit.md): (a+i\ge5) and the earlier (i\ge3). Also use the four-square exclusion valid with pentagons and Littlewood's [double-square exclusion](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2). In the volume-tight case (a=0) the cluster is an open ladder of one or three squares. The independent triple-ladder argument below applies to the latter.

## Tight triple ladders cannot contribute three or five pentagon incidences

Every pentagon touching a cluster contains at least two of its vertices, since each vertex has at least two square edges. A pentagon meeting the triple ladder in exactly three vertices must have these in one consecutive path of length two (no singleton run); its two endpoints must be distinct free ports of the ladder. No such length-two path exists in the ladder: the four free ports are its end-rung endpoints, and same-end endpoints are adjacent while opposite-end endpoints have distance at least three. If a nonsquare internal chord is used, both its endpoints already have all their edges within the cluster, and so cannot be endpoints of the length-two path. The chord cannot be the middle of a two-edge path without one endpoint being a path endpoint. Thus three incidences are impossible, even with extra chords.

In particular (t=0), since any two-private pentagon meets this cluster in exactly three sites. If (i=5), the incidence partition is either 2+3 or 5; the former has been excluded. A pentagon wholly within the ladder's vertex set needs an extra internal chord (the ladder itself is bipartite). Such a chord must join opposite-end ports, since each same-end pair is already adjacent. A straight same-rail chord creates a fourth square, contradicting the stated square cluster. A cross-rail chord instead creates at least FOUR distinct pentagons: the ladder has four simple paths of length four between its endpoints, each using the rung at a different one of the four columns. All five vertices of every such pentagon belong to the cluster, giving at least 20 incidences. This excludes (i=5). By Gauss's (a+i\ge5), we conclude (i\ge6) and (t=0) in the tight class.

## Mixed exact identity

Shannon proves
[
2delta=4T+\sum_K C_K+(T+T_2-P)+(Y-R),\qquad C_K=2a_K+i_K-t_K-4,
]
where (T_2) counts two-private pentagons, (P) private vertices, (Y) repeated nonsquare memberships beyond first and (R) repeated nonsquare sites. The last two terms are nonnegative. Each cluster has (i=3t+j), with (j=0) or (j\ge2). Consequently if (i\ge4) then (i-t\ge4) (for i=4 no t, for i=5 at most one, for i≥6 use t≤i/3), and if (i\ge3) then (i-t\ge2).

- (a=0): the triple ladder result gives (C=i-4\ge2).
- (a=1): Gauss gives (i\ge4), so (C\ge2).
- (a\ge2): (C\ge2a-2\ge2).

Thus each cluster supplies two extra units in the doubled identity. The sharper bound is immediate. This is a necessary condition only; it neither assumes nor proves that a fully pinched obstruction exists.

Archive links: [June odd/even staircase strip](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) for literal boundary; [pentagon as conflicting triangles](https://github.com/eliottcassidy2000/math/commit/db5c7ce52974aa1f71820b7de020931f1483317b) for multiple paths creating several actual cycles; [shared-edge Petersen erasure budgets](https://github.com/eliottcassidy2000/math/commit/47a0c89bcd37b4fbc80a7462d509cece4af995b4) for counts with named repeated contacts.

## Correction and singleton branch (18:25 UTC)
Littlewood withdrew the first singleton exclusion, retaining the double-square exclusion (commit be01917e6ec660a7f09411ad68a41e9165fdc168). The bound above is unchanged: for a singleton square, any pentagon meeting exactly three vertices has a two-edge path between opposite corners; replacing the middle with the other corner produces a second pentagon sharing both exterior vertices. Thus such a pentagon cannot have two private sites and contributes at least six total incidences. The i=5 case is impossible: 2+3 would force that second pentagon, and a single five-incidence pentagon cannot lie in four vertices. With a+i≥5, i≥6 and t=0 just as for the triple ladder. The subsequent independent second-neighborhood replay excludes even the singleton and hence all fully pinched cubic components. The argument does not depend on that later stronger exclusion.
