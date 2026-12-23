# Conditional Moore57 maximal matching residual: signed local 9-regular graph and distance-three layer (pass 156)

Directory 000095: operational technology excluded. Independent sequel to [induced matching saturation](https://github.com/eliottcassidy2000/math/commit/73d8db8caed23dff0cf3acffe20569e5d9c00c11). All statements conditional on degree57 Moore graph with induced matching225 (the spectral maximum). Let S450 matched endpoints, T2800 outside degree48, B its endpoint/block incidence, C exterior adjacency and M matching involution.

## Signed group incidence and local orientation
Group each two matched rows of B; let G sum the two rows, W subtract with a named mate orientation. Each T-column has nine entries1 in G and corresponding ±1 in W (cannot contain both mates). Exact identities from BB^T=55I+J−M:

    G G^T=108 I+4J, W W^T=112 I, W G^T=0,
    G C=2J−2G, W C=0.

Thus the unsigned group design is a 2-(225,9,4) design (blocks2800, replication112). For every pair of groups, the four blocks contain all four opposite/same sign patterns exactly once; this is the endpoint GDD, stronger than unsigned design. For each outside vertex x, its 48 neighbors cover each absent group exactly twice, one of each sign, and its nine present groups zero times. Hence W restricted to columns N_T(x) is literally an oriented vertex-edge incidence matrix (transposed) of a 9-regular multigraph H_x on 48 named neighbor vertices: each of the 216 absent groups is an edge connecting its two opposite sign occurrences. No loops, multiplicities allowed. H_x has every connected component of even order (odd regular degree); its incidence rank is 48−number of components over every field. The local Gram is

    W_N^T W_N = 9 I − A(H_x).

This is a precise conditional local Moore geometry, not just a group-design existence requirement.

## Distance-three graph and exact path multiplicities
Put K=B^TB, D=B^T M B (opposite-partner overlap). Last Moore block yields K=56I−C+J−C². Since BC=J−(I+M)B, multiply to obtain

    C³ = 55 C −2 C² +40 J +56 I + D.

For distinct outside vertices x,y sharing an actual S endpoint, C_xy=(C²)_xy=0 by girth, so (C³)_xy=40+D_xy>0. If nonadjacent and no shared endpoint, unique common neighbor lies in T; adjacency already gives distance1. Hence T diameter3, and H=K−9I is precisely its distance-three adjacency matrix. Every vertex has 495 distance-three neighbors; distance layers 1,48,2256,495. Spectrum H derives from K: 495^1,47^225,45^224,−9^2350. Every distance-three pair has between40 and48 distinct 3-paths in T, since D<=8 when an actual point is shared. The counterpart HS saturated T is cubic GQ with d−q−? term zero, permitting distance4; this is an explicit degree7→57 geometric transition.

For fixed x,
    sum_y D_xy=504, sum_y D_xy²=576,
    sum_y binom(D_xy,2)=36.
Reason spectrum or direct mate-pair design: 9 mates each in56 blocks and every pair of the nine mates occurs in exactly one. D=0 on adjacent x,y (otherwise a 4-cycle through matching edge). On dist3 vertices sum D_xy=9*8=72: choose which shared endpoint q from x and another p from x, unique block containing q and mate(p). Remaining sum432 at distance2. Hence at least423 of 495 dist3 vertices have D=0 (exactly40 three-paths). At local H_u, a pair of neighbors x,y shares u and has no other common neighbor, so D_xy is its group-edge multiplicity. This gives global exact multi-edge budget, not an abstract simple graph assumption.

T has 24,124,800 pentagons and 929,320,000 six-cycles, from trace C^5/10 and [trace C^6−2800*48*(5*48²−6*48+2)]/12; use conditional spectrum 48^1,7^1280,0^225,−2^224,−8^1070. These counts are necessary if saturation holds; none provides contradiction yet.

## Atlas roots
- [Balanced spectral compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md): retain actual complement when deleting marked sites.
- [Affine complement check kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): local signed frame exposes a smaller graph code.
- [CRT phase exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-phase-exclusion-replaces-local-packing.md): named overlap rather than unsigned counts.

Gauss's marked Smith rectangle work motivates keeping the 225 group signs separately from the 450 endpoint incidences. Shannon's Moore Gram projectors suggest this exact local adjacency as another discrete representation. The graph and saturated matching remain hypothetical at degree57.
