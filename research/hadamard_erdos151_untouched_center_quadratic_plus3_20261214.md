# One unmarked maximum-degree center suffices at the quadratic boundary plus three

**Restricted theorem.** For every d>=10, a graph of maximum degree d and order n>=floor(d²/2)+3 has a safe (d+1)-set if a degree-d vertex is unmarked. No restrictions on which of its neighbors are marked. Free means in no triangle; unmarked means incident with no free edge; safe means containing no ambient maximal clique of size at least two. At d=9 the same order formula is [the separately proved order-43 theorem](https://github.com/eliottcassidy2000/math/commit/33f62ac8f18cb2bac51f69e31c59399a135b3660). This improves [the uniform plus-four theorem](https://github.com/eliottcassidy2000/math/commit/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055) by a hand argument; the full Erdős problem is not resolved.

Keep the center v, its link S, and enough outsiders to have n=floor(d²/2)+3. Unmarkedness is retained because the witness triangles for its edges lie in N[v]; safety lifts from the induced graph. Under failure let w be the number of simple mates at distinct parents. Set x=d-w, delta=d mod 2, and write H for the simple-parent support graph built from all exact two-contact outsiders. Let h=e(H). The exterior supply is at most d(d-2)-delta, and 2u minus that cap is four, where u=n-d-1. Thus w>=4, and at least u+4-2w outsiders have exactly two contacts. By the [same two-shore count](https://github.com/eliottcassidy2000/math/commit/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055), h>=(w²-6w+12-delta)/2. The support graph is triangle-free and K_(2,3)-free.

For w>=10 the last lower bound exceeds Mantel. For w=8 or 9 it gives h>=14 or 19, incompatible with the common-neighbor inequality sum binom(deg,2)<=2[binom(w,2)-h]. Thus only w=4,5,6,7 remain. Use the [small support ceilings](https://github.com/eliottcassidy2000/abstract-structures/commit/792cadd0fc0244acae32b0123e83744a10ee8839) 4,5,7,9 on those four widths. The exact-contact lower bound gives respectively h>=2,4,6,9. In particular H contains an edge.

## A single simple support concentrates all nonsimple supports

Let T_a be the simple support neighbors of a nonsimple parent a. Put q=sum|T_a| and z=wx-q, the number of missing mixed pairs. Each such pair is unique if represented. Let r count exact-two outsiders with both parents nonsimple, counting multiplicities. From q+2r<=x(d-2) and the exact-two demand,

    A := 2h-w²+6w-12+delta  >= z,
    r >= [x(x-2)-A]/2 + z.

For any edge ij of H, every nonsimple representative must touch the set of nonsimple parents that miss i or j as a mixed partner. Indeed if an occupied pair ab had i,j both in T_a and T_b, the [common-partner swap](https://github.com/eliottcassidy2000/math/commit/33f62ac8f18cb2bac51f69e31c59399a135b3660) forces its representative to meet both M_i and M_j by free edges. Their mate edge is already free, impossible. Choose ij so that its exceptional set has size b<=floor(Delta(H) z/h); this follows by distributing each missing pair across the H edges incident with its simple endpoint. A parent in this exceptional set has at most d-2 exterior slots, of which |T_a| are already spent. Thus r<=b(x-2)+z. Combining yields

    (x-2)(x-2b) <= A.

This uses the actual overlap with a named simple-support edge; just counting support densities on the two shores would not bound r this way.

## Finish the small table

Upper bounds valid at both parities are:

| w | h | A at most | b at most |
|--:|--:|--:|--:|
|4|2|1|1|
|4|3|3|3|
|4|4|5|2|
|5|4|2|2|
|5|5|4|2|
|6|6|1|1|
|6|7|3|1|
|7|9|0|0|

The nontrivial degree facts in the last column are: four edges on four sites force a square; five edges on five sites force maximum degree at most three (a degree-four site has an independent neighborhood); and seven edges on six sites also force degree at most three (a degree-four site has four independent neighbors and the remaining site meets at most two of them, giving at most six edges). The degree-five subcase has at most five edges. For d>=11 substitute x>=11-w in (x-2)(x-2b); in every row the resulting lower bound is already greater than A and is increasing thereafter. At d=10 take delta=0, decreasing each displayed A bound by one. For w=4 the worst remaining b is two; for w=5 it is one; at w=6 it is zero; w=7 is impossible because A<0. Again the inequality fails. This completes the proof.

The exact quadratic boundary and the all-marked case remain open here.
