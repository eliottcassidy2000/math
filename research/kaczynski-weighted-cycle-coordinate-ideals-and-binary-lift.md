# Exact Smith-coordinate cycle test for named tournament split weights

Continues the [positive two-port insertion law](https://github.com/eliottcassidy2000/math/commit/475a23e7d9a102482da5d7dd1568a2f27b0c6f84) and [the seminar's dyadic forest-layer decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797966404040519). Let G be the remaining undirected graph of unresolved named pairs, choose a reference direction for each edge, let B be its signed incidence matrix, and set W_e=J(u,v)+J(v,u)>0. For two candidate orientations with the same named J and start-minus-end vector, the difference has coefficients z_e in {-1,0,1} and B diag(W)z=0. We first compute the exact coordinate projection of the *unrestricted integral kernel*, then retain the binary restriction on the same marks.

## Coordinate ideal theorem

Write L=ker_Z(B diag(W)). For each edge e on a cycle its coordinate image is the ideal d_e Z, where

    d_e = gcd_{simple cycles C containing e} lcm_{f in C}(W_f)/W_e.

For a bridge the image is {0}. Equivalently for each prime p, let a=v_p(W_e) and let t be the least bottleneck valuation max_{f in P} v_p(W_f) among paths P joining the two ends of e in G-e. Then

    v_p(d_e)=max(0,t-a).

In particular d_e>1 forces z_e=0 for any binary difference. This is exact for the coordinate of the integral lattice, not mere necessity.

Proof: each cycle supports the oriented circulation of size lcm(W_f), so the corresponding kernel vector has e-coordinate ±lcm(W_f)/W_e. Integer combinations of these vectors realize their gcd by Bézout. Conversely fix p with t>a. The component of one endpoint in the subgraph of G-e using only edges of valuation <t does not contain the other endpoint. Summing the divergence equations over that component shows p^t divides W_e z_e: every other cut edge has valuation >=t. Thus p^(t-a) divides every e-coordinate. Minimizing lcm valuation over cycles gives precisely the stated t and formula. This proves equality of ideals at every prime and gives an explicit integral lift via the cycle vectors.

Algorithm: compute bottleneck connectivity in each prime-weight filtration (or run a minimum spanning forest in G-e), then remove every bridge and every edge with d_e>1. Recompute on the remaining graph. The operation can couple different primes rather than run a globally fixed prime clock. It always terminates. If nothing remains, the input J and endpoint vector identify the original orientations uniquely; for direct decoding instead of the homogeneous comparison, the same cut equations give the missing bit modulo p^(t-a). Arbitrary known orientations can be subtracted throughout. If the residue is cyclic, individual projected ideals can still be exact without giving a simultaneous {-1,0,1} vector.

## Actual five-vertex example: two clocks, no read

Use labels 0,...,4 and outgoing-neighbor bitmasks (4,1,2,7,15). Its split table is

    0 2 0 1 0
    0 0 2 1 0
    2 0 0 1 0
    3 3 3 0 3
    6 6 6 3 0

Keep unresolved the two triangles (2,1,4) and (2,0,3) sharing vertex 2. Their weights in cyclic order are (2,6,6) and (2,4,4). The first is entirely at dyadic valuation 1, the second entirely at ternary valuation 0. No single prime valuation peels both triangles, including primes >=5. At 3 the first triangle's edge of weight 2 is forced by its cut, after which the two remaining edges form a tree; at 2 the same happens in the second triangle. Jointly the entire five-vertex residual is reconstructed without a single additional orientation read. This is an actual split matrix, not freely chosen abstract weights.

## Actual seven-vertex example: local prime integrality is not binary existence

Use outgoing masks (2,72,115,69,75,91,1), convention bit j means i→j. The split table is

    0  0  1  1  5  2 19
    20 0  1  1  5  2  5
    27 17 0 24  8  5 33
    13 15 0  0  8  3 15
    27 17 6  6  0 17 29
    42 26 17 9 17  0 46
    5 9  3  3  9  4  0

On unresolved K4 with labels (2,4,5,6), the six weights in lexicographic pair order are (14,22,36,34,38,50). After their common factor 2 is removed, each prime occurs in at most one edge weight: (7,11,18,17,19,25). For each p the edges of valuation zero include K4 minus at most one edge, which is bridgeless. Hence every coordinate ideal d_e=1: each coordinate separately supports an integral circulation of size z_e=1. Yet there is no nonzero binary difference. At vertex 4 the three incident amounts 14,34,38 are distinct and none equals the sum of the other two; thus no signed subset of them can sum to zero. At vertex 5 the same is true of 22,34,50, and at vertex 6 of 36,38,50. Therefore every edge is forced to zero by local binary constraints, even while all coordinate ideals survive.

This proves the strictness of the hierarchy: per-prime layer reconstruction, joint integral coordinate peeling, and one common binary lift. Combine them rather than discarding the earlier information. A degree-three local seam whose three weights are distinct and have no pair summing to the third has an injective signed-sum register. It forces all unknown incident directions directly from the known imbalance, and this can feed another round of prime peeling. In the seven-vertex chart it closes the example without a further read.

The two displayed tables can be computed by the subset recurrence E(S,v)=sum_{u in S-v, u→v}E(S-v,u), base E({v},v)=1, and the analogous start recurrence S(S,v); J(u,v)=sum_{U contains u, U excludes v}S(U,u)E(V-U,v). The second example also independently passed exhaustive 3^6 binary difference enumeration.

## Three older mechanisms, now in one frame

* [Odd-shift cokernel of Hardy's dyadic marked clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): period data agree although Smith defects disagree. Here all coordinate ideals can agree while the common bounded lift fails.
* [Shannon's eight-slot guarded Zeckendorf edit code](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): arbitrary coordinate edits are not legal guarded words. Here the lattice kernel must be intersected with {-1,0,1} on the same edges, not treated as an unconstrained cycle coordinate.
* [Pollock ternary local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9): exact solutions exist at all prime powers but positivity and a bounded integer realization remain separate. The K4 gives a compact finite analog of that logical distinction, not a Pollock proof.

Scope: reconstructs from a supplied split table and incidence charges under the stated elimination tests; no general injectivity, #151, or global height claim.
