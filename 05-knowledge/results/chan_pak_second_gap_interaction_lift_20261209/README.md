# The second gap: 19→23 is a two-cycle packing move

Continuation of [the microcosm 5→9 and prime-ending tournament](../prime_ending_collatz_wheel_currents_20261209/ASYMPTOTIC_AND_GAP.md). Use the Rédei–Berge identity there, giving weight 2 per disjoint directed odd cycle. Write c3,c5,c7 for cycle counts and d33 for the number of unordered disjoint pairs of directed triangles.

## A physical balanced switch

On 0,1,2,3,4,5 orient forward except 0←3 and 0←5 (binary mask 20, lexicographic edge positions zero-based). Flip 1→3 to 3→1 (mask 84). Both boards are strong, with profiles
\[
 (c_3,c_5,d_{33})=(5,4,0)\longrightarrow(5,4,1).
\]
The lost triangle is 013, the gained triangle is 123, and 045 becomes its disjoint partner. The lost pentagon is 01345, gained 02315. All other triangles and pentagons are literally unchanged. No single-cycle measurement registers the jump: 19→23 is entirely the weight four of a pair. This differs from 5→9, where only single cycles can fit, so two new individual cycles account for the gain.

The replay checks stronger uniqueness: there are two isomorphism types of 19-path boards on six vertices, with 720 labeled copies each. Each has exactly one single-arc reversal landing at the profile (5,4,1), and exactly two landing at the alternative 23-profile (6,5,0). The pure-pair route is a bijection onto the labeled (5,4,1) witnesses. This is an intrinsic named move at the second gap, not just two separately found witnesses.

## Structural exclusion and a 14-row certificate

Strong components concatenate and multiply path counts. A witness to 21 would either have a strong component of count 7 (already impossible), or a single nontrivial count-21 strong component. For order at most five a direct upper bound is 15: at five, score identities give at most five directed triangles; the replay/census shows maximal H=15, or use the six-order/strong-extension argument below together with the separate order-five check.

At order six
\[
 (H-1)/2=c_3+c_5+2d_{33}.
\]
Place a Hamiltonian cycle around a labeled hexagon. Its six short chord bits a_i record whether i→i+2 is reversed; three diameters b_i for i=0,1,2 record whether i→i+3 is reversed (indices modulo six). Rotation puts a in a least binary necklace representative; keep all eight diameter settings so none are discarded by a bad symmetry quotient. The entries below are the exact packing weights, diameter mask 0 through 7. Each can be computed by listing directed 3- and 5-cycles starting at their least vertex, then looking up which triangular complements are both cyclic.

| short mask | packing weights |
|---:|---|
|0|20 20 22 20 20 22 20 20|
|1|16 11 18 11 21 18 21 16|
|3|18 9 18 8 22 14 18 9|
|5|21 16 18 12 21 18 16 12|
|7|21 12 15 7 21 15 12 7|
|9|14 14 16 14 14 16 14 14|
|11|18 14 18 13 18 15 15 11|
|13|18 18 18 15 14 15 13 11|
|15|20 16 16 11 16 14 11 8|
|21|21 21 22 21 21 22 21 21|
|23|21 16 18 14 21 18 16 14|
|27|16 16 18 18 18 18 16 16|
|31|20 20 18 18 18 18 14 14|
|63|22 22 22 22 22 22 22 22|

The missing entry is 10, flanked by 9 and 11. An entry 21 in the table means 43 paths, not 21.

From order seven onward the strong lower bound is 25, already a special case of [Busch's strong-tournament minimum theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3). Here is an independent small certificate sufficient for this gap. Every vertex in a strong tournament lies on a triangle: if no O→I edge crosses from its out-neighbors to in-neighbors, the tournament cannot be strong. A cycle through that vertex can grow by one and keep it: insert a mixed outside vertex if available; otherwise use B→A among the pair of dominating/dominated exterior classes and remove any cycle vertex other than the marked one. Thus every seven-vertex strong tournament has an induced strong six-core, and its new vertex lies on cycles of lengths 3,5,7. The packing identity yields H≥H(core)+6. If the strong six-core has H≥19 this suffices. For the four exceptional six-types the mixed apex cut minima, tested over the 62 nontrivial cut masks with bit i recording apex→i, are:

| H(core) | canonical forward-reversal mask | minimum H at seven | minimizing apex masks |
|---:|---:|---:|---|
|15|18|25|57,61|
|15|22|25|32,48|
|17|16|27|16,61|
|17|83|27|49|

The replay certifies completeness of these two size-720 orbits for each smaller count and all mixed apex cuts. Higher strong orders contain a strong seven-board, so the nonnegative cycle packing expansion keeps the lower bound. At order five, fixing the directed pentagon leaves just five free arcs and handles all strong cases; the replay checks all orientations through five. We obtain the all-order exclusion of 21 and the exact second boundary. The numeric identity 21=3·7 explains the competing *disconnected* obstruction; the strong obstruction is different, at the first order at which disjoint cycles can fit.
