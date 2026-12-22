# Erdős 151: nonadjacent private pentagon sites are incompatible

In the established fully pinched cubic physical reduction, use [Nemenyi's adjacent-private lemma and opposite-center pinning](https://github.com/eliottcassidy2000/math/blob/6e64a2f33fd43fa0301c3ecc45535916af94f592/research/nemenyi-erdos151-pentagon-private-site-cap-reciprocal-spokes-mixed-cover.md). A P-private vertex belongs to precisely one pentagon and to no square. A square-free pentagon privately occupied at two nonadjacent vertices is impossible: in fact this holds for all pentagons, irrespective of the other vertices. The resulting pentagon-side and square-side ledgers combine to give N <= 2S+3T, as well as N <= 2S+5T-2c. These are necessary bounds, not a complete exclusion of fully pinched cubic components or a proof of #151.

## The opposite-endpoint return

Number a pentagon cyclically v0,v1,v2,v3,v4; e_j joins v_j to v_(j+1), and s_j is the spoke at v_j. Suppose v2,v4 are P-private (every nonadjacent pair is equivalent). As in Nemenyi's lemma, the center of s4 is e1=v1v2, because its two inward named returns cannot be an ordinary low or high neighbor, and their two middle paths close the unique pentagon. The physical center relation is reciprocal at e1: the known low relation is symmetric and e1 meets P-private v2, so it is in no square and its four ordinary labels are distinct. Thus e1 has the unique extra center s4.

Write b_j=0 when the actual matching at e_j matches its two neighboring pentagon edges, hence also its spokes. At a private vertex v_j, its two inward returns force b_(j-2),b_(j-1),b_j,b_(j+1)=0. The two private vertices together force all five bits to vanish.

Now launch a return from e1 along e2=v2v3. The opposite matching on e2 sends e1 to s3=v3w. Its actual matching sends e2 to an edge y=wz at the outer endpoint w. This is a forced physical adjacency e1,y.

* It is not the center s4. The endpoint w cannot be v4, because v3v4 is already a pentagon edge, nor the other endpoint of s4, because that gives a triangle through v3,v4,w.
* It is not high-face: an identification of an endpoint of y with v1 or v2 would make a triangle or square through v2 (w cannot be either, for the same reason). It cannot be e1 itself either.
* It is not an ordinary known low label. Such a label requires an actual closing connector between an endpoint of e1 and an endpoint of y. The possible connectors v2w,v2z,v1w,v1z create respectively a triangle v2-v3-w, a square v2-v3-w-z, a square v1-v2-v3-w, or a pentagon v1-v2-v3-w-z. Any shortening due to coincident vertices is an already forbidden high-face contact or triangle. Every listed cycle contains the private v2, and the last uses the new spoke s3, so it cannot be its unique pentagon.

There is no remaining slot. This is precisely the reciprocal-center obstruction, reading from the opposite edge endpoint rather than the neighboring private vertex.

By the earlier adjacent-private lemma, two private vertices on a pentagon can only be adjacent, and then the remaining three are square-covered and the two edges joining these three vertices belong to squares. Thus those three square vertices belong to a single square cluster. In the three-letter necessary mask bank P/R/Q, the admissible counts are now 32 (no P), 80 (one P), 5 (two adjacent P and three Q): 117 rather than 157 out of 243. In a square-disjoint pentagon there are only six private-site masks (empty or one site). No realizability assertion.

## Coupled density inequality

Let A=sum_K a_K, a_K=2s_K+2-v_K. Let I=sum_K i_K count square-side pentagon vertex incidences and let Y count repeated off-square pentagon memberships beyond the first. Let T2 count pentagons with two private sites, t_K the number of those whose three square vertices lie in K, P the total private vertices, and R the repeated off-square vertices. Then

    P <= T+T2,  R <= Y,  5T-I=P+R+Y.
    2Y >= 4T-I-T2.

Use [the overlap-tight three-incidence veto](https://github.com/eliottcassidy2000/math/blob/48776effc522bf8ae8f0f7e9d431fb903a8abee5/research/shannon-erdos151-three-incidence-overlap-tight-ladder.md), independently [replicated by a relaxed replay](https://github.com/eliottcassidy2000/math/blob/0247f28ba48b7a9908b33c6f767dabf66fc6fa53/research/erdos151-square-cluster-three-incidence-ladder-veto.md). Every cluster has i_K>=3, and if a_K=0 it has i_K>=4.

Each T2 pentagon contributes exactly three incidences on its unique square cluster. Every other pentagon touching a cluster contributes at least two. Thus i_K=3t_K+j_K where j_K is either zero or at least two. We claim 2a_K+i_K-t_K>=4:
- a_K>=1: i_K>=3 and t_K<=i_K/3.
- a_K=0, i_K=4: t_K=0, because j_K cannot be one.
- a_K=0, i_K=5: t_K<=1.
- a_K=0, i_K>=6: t_K<=i_K/3.

Summing yields 2A+I-T2>=4c. Insert in the exact cover ledger D=2S+5T-N=A+I-2c+Y:

    2D >= 2A+2I-4c+4T-I-T2 >= 4T.

Therefore D>=2T, so N<=2S+3T. The prior bound D>=2c+Y is retained separately.

A sharpened exact equality ledger uses E=T+T2-P>=0, B=Y-R>=0, and C_K=2a_K+i_K-t_K-4>=0. Then

    2D = 4T + sum_K C_K + E + B.

Hence equality requires every pentagon to carry one private vertex unless it has exactly two, all repeated nonsquare vertices to have precisely two pentagon memberships, and every square cluster to pay its minimal C_K=0 cost. The possible cluster profiles are (a,i,t)=(0,4,0),(0,5,1),(0,6,2),(1,3,1). Higher i or a cannot attain equality. The last profile is a one-overlap-defect cluster with a single adjacent-private pentagon; two other narrow profiles remain for the ladder geometry. Equality analysis is a concrete target, not an existence statement.
