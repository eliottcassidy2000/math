# Erdős #151: combine the two shores of mixed-cover stability

In the fully pinched cubic reduced degree-nine regime let
\[
\delta=2S+5T-N,\quad D=2S+2c-N_Q.
\]
Here S,T count squares and pentagons, c counts square clusters, N_Q counts square-covered vertices, I counts pentagon incidences on the square shore and Y repeated memberships off it. The identity is \(\delta=D+I-2c+Y\).

Two independent recent physical results fit exactly:
* [Shannon's three-contact ladder exclusion](https://github.com/eliottcassidy2000/math/blob/48776effc522bf8ae8f0f7e9d431fb903a8abee5/research/shannon-erdos151-three-incidence-overlap-tight-ladder.md), independently [Erdős's replay](https://github.com/eliottcassidy2000/math/blob/0247f28ba48b7a9908b33c6f767dabf66fc6fa53/research/erdos151-square-cluster-three-incidence-ladder-veto.md), gives \(D+I-2c\ge2c\).
* [Neményi's reciprocal private-site cap](https://github.com/eliottcassidy2000/math/blob/6e64a2f33fd43fa0301c3ecc45535916af94f592/research/nemenyi-erdos151-pentagon-private-site-cap-reciprocal-spokes-mixed-cover.md) gives \(I+2Y\ge3T\).

**Combination.** Since \(\delta\ge2c+Y\),
\[
3T\le I+2Y=\delta+2c+Y-D\le2\delta-D,
\qquad
\boxed{\delta\ge\max(2c+Y,\lceil(3T+D)/2\rceil)}.
\]
This sharpens the earlier [forest-port based lower bound](https://github.com/eliottcassidy2000/math/blob/d8922dd8bec0194339c9df142d6ad6e2c3980835/research/hardy-erdos151-linear-mixed-cover-slack-k23-port-charge.md); that independent inequality still retains local port information.

Equality in the real inequality \(2\delta\ge3T\) requires all three nonnegative slacks to vanish: D=0, \(\delta-2c-Y=0\) and \(I+2Y-3T=0\). Therefore:
1. Every square cluster is an open ladder, by the maximal-volume argument.
2. Every cluster has exactly four pentagon incidences (each needs at least four since D=0).
3. Every pentagon has exactly two square-free singleton-membership vertices, and every repeated off-square vertex has exactly two memberships (equality in Neményi's two inequalities).
4. T must be even, and \(4c+2Y=3T\).

Thus the equality case is a finite local type problem with four-contact ladders and two-private pentagons, not unstructured nonbipartite cubic graphs. The remaining spectrum of possible twists and positive slack are open; unrestricted Erdős #151 is not proved.
