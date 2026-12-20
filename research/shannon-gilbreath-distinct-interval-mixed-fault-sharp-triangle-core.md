# Distinct interval reads: the triangle core forces a new fault-budget law

The [tetrahedral six-bit bank](https://github.com/eliottcassidy2000/math/blob/3d3ae243134ea8393620c3abc6f77a0d650d1eab/research/shannon-gilbreath-two-million-tetrahedral-one-wrong-interval-bank.md) is sharp for one wrong answer. Cauchy's [mixed error/erasure budget](https://github.com/eliottcassidy2000/math/blob/a43c2890ccf50d682824356336fb674c102c08e8/research/cauchy-gilbreath-two-million-interval-error-erasure-exact-budget.md) permits repeated reports. Imposing **distinct physical intervals** changes the answer as soon as required Hamming distance is four.

Let D=2t+e+1 for t wrong answers and e announced erasures. In the same ten-test final-prefix row161 fixture the sharp fixed number of distinct interval reads is
```
D=1: 2
D=2: 4
3≤D≤9: 3D−3
D≥10: 4D−12
```
The last line holds as long as at least D−5 neutral singleton anchor layers are available (an explicit finite condition on the available wheel graph). In particular one wrong plus one erasure needs 9 distinct reads, versus 8 when rereading is permitted; two wrong answers need 12 distinct reads versus 10 with rereading.

## Lower bound from the unique-cut witnesses

The four pure bad tapes already verified in the [six-pair graph](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) affect cut layers in these disjoint sets:

    A={1094424}, E={1319933,1319934,1319935},
    C={1319943}, B={1319945}.

Each must have transcript distance at least D from the actual tape. For D=1,2 the four disjoint regions give 2D as before. For D≥3, the three single-cut witnesses A,C,B each demand D distinct queried intervals incident to that cut. Only three intervals join pairs of these cuts and can count twice. Thus at least 3D−3 distinct intervals are necessary, even allowing arbitrary other cut endpoints and exact sums. Among intervals incident to A,C,B, only the nine that join one of these cuts to a layer in E can distinguish the fourth pure witness. Hence another max(0,D−9) intervals are necessary. This proves the lower formula.

## Matching constructions, all intervals distinct

Use the validated cut displacement sets A,E_i∈{0,−2}, C,B∈{0,+2}, with i=1,2,3. The earlier [two-bit result and spare-cut replay](https://github.com/eliottcassidy2000/math/blob/b33de6128622bb9139eeb0565d48f43fbc857184/research/nemenyi-gilbreath-two-million-one-wrong-bit-five-adaptive.md) and [Erdős's other spare cut](https://github.com/eliottcassidy2000/math/blob/896215629426a8245faacbcda856f52a9290a76f/research/erdos-gilbreath-row161-five-adaptive-noisy-intervals.md) show that A,C,B and *any one* E_i fixed to zero force the target row. Hence a bad tape either displaces at least one of A,C,B or displaces all chosen E_i. Query each interval for equality to its actual reference sum mod3.

For D=3,4,5 take the complete triangle on A,C,B and join each of its vertices to D−2 different E_i. There are 3+3(D−2)=3D−3 distinct intervals. If a core cut is displaced, the three core residues are not constant (A has negative possible displacement while C,B have positive). At least two triangle edges disagree, and each E_i has at least one disagreement to the nonconstant core. Therefore at least D bits disagree. If all core cuts are zero but the row is bad, all chosen E_i are displaced and all 3(D−2) cross intervals disagree, at least D. This proves sharpness and explicitly constructs the 9- and 12-interval banks.

For D>5 start with the 12-edge construction using all three E_i. Add D−5 intervals from each of A,C,B to distinct neutral singleton layers. Each neutral layer has forced displacement zero by forward/backward wheel reachability, not a new read. This gives minimum D differences whenever any core cut is displaced. If only E cuts are displaced, all nine cross intervals differ. For D>9 additionally connect one E cut to D−9 neutral layers. These differ whenever the whole E group is displaced. All intervals are distinct because anchors lie outside the six named cuts. For 6≤D≤9, four distinct neutral anchors are already guaranteed at layers 0,1,2,3 by the fixed initial half-gaps 1,1,2. For larger D the stated singleton-anchor condition suffices. The lower bound remains valid even beyond the range of available anchors; no claim is made about finite-universe saturation.

Accept if at most t surviving bits disagree; a true tape with at most t errors is accepted, and a bad tape has at least D−e−t=t+1 surviving disagreements. This is actual-row certification, not identification of arbitrary other compatible rows. The structural transition is from K4 to a triangle joined to two or three marked leaves: the reusable E region can supply many distinct intervals, but the three uniquely located vertices force a quadratic-free linear surcharge.
