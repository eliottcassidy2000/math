# The signed rank-45 match exists over Q, but costs index four over Z

The [width-45 curried cut](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) has a full 45-dimensional end block at {7,11}. Its simultaneous negation has signed dimensions 23+22, as in the [signed-rank analysis](https://github.com/eliottcassidy2000/math/blob/f1713bac477c7dad13cd60f792d4a5b023b74958/research/gilbreath-wheel-width45-sign-sectors-petersen-control.md). The usual **unsigned** nine-clock switch module does not match these dimensions. But there is a different, literal signed carrier that does: orient the edges of KG(6,2), use the usual negative sign on reversal, and apply the two-transposition half-turn fixing the sixth symbol. Even that match does not extend over Z: the least possible index of an equivariant inclusion in either direction is **four**.

The comparison is with the natural lattice of all integral right-hand contrasts on {7,11}, not an assertion about the image lattice or Smith factors of every integral realization of the tensor train. It identifies a specific involution, not a common S₅ or two-involution action.

## The residue lattice

On 2r symbols paired by a fixed-point-free involution, the zero-sum lattice decomposes as (r−1) regular involution modules plus one negative line. A basis consists of e_(i,+)−e_(r,+), e_(i,−)−e_(r,−) for i<r, and e_(r,+)−e_(r,−). The first two vectors in each pair are exchanged; the last is negated. The natural cut lattice is the tensor product of the zero-sum lattices on the six and ten units modulo 7 and 11. A regular module tensored with a regular module under the diagonal action gives two regular modules; tensoring a regular module with the sign line gives one regular module. The sign lines tensor to a positive line. Thus
```
cut right contrast: 22 regular + 1 positive line.
```

## The actual oriented switch lattice

A switch edge is an unordered pair of disjoint duads on six symbols. Use one orientation basis per edge with its opposite orientation equal to its negative. Under (12)(34), three edges fix their endpoints individually, two are fixed as sets but exchange their endpoints, and the remaining forty form twenty two-element orbits. On each two-element orbit choose the transported orientation as the second basis vector. Thus
```
oriented switch: 20 regular + 3 positive lines + 2 negative lines.
```
For example the two reversing edges have endpoint pairs (13,24) and (14,23). This is the actual switch-edge orientation, not the orientation obtained by transporting an exterior square of the ten Petersen vertices through an **unsigned** 45-element address map. That other signed carrier has trace −3 at the half-turn, as shown in the [Petersen and Baer comparison](https://github.com/eliottcassidy2000/math/blob/ee1a6fd333995aaef8549d557e786a814d116545/research/petersen45-signed-crt-baer-height-and-oriented-read.md). For the present oriented-switch carrier the trace is +1, matching the cut right-contrast carrier's +1.

## Minimum integral index

Write s for the involution. On reduction mod 2, rank(1+s) counts the number of regular summands: 22 for the cut and 20 for the oriented switch module. If a full-rank equivariant map reduces to a map with nullity t, either by restricting 1+s to its image or by passing through its kernel, these ranks can differ by at most t. Thus t≥2, so the index is divisible by 4. Conversely identify the twenty common regular summands and the common positive line. The remainder consists of two regular modules on one side and two positive-negative pairs on the other. On each pair the sum/difference matrix gives an equivariant index-two embedding in **either** direction. The resulting index four is optimal. In particular over Q, or over Z with 2 inverted, the two carriers are isomorphic for this involution; over F₂, they are not. Equivalently their positive norm quotients have ranks 1 and 3 over F₂, and their negative norm quotients ranks 0 and 2.

The index-four statement uses two independent binary sign gluing defects, not one cyclic order-four defect. Compare the [9/4 quarter-trace archive](https://github.com/eliottcassidy2000/math/blob/906e94b244fe095e51c7e7634576aa872154549b/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md), where the denominator is produced by a different operation, and the [Petersen torsion/Ogg separation](https://github.com/eliottcassidy2000/math/blob/72f507a0cd2439d3157dfa9e4400a4af16e06d22/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md). The common-sign obstruction mod 21 survives inverting 2, unlike the one-involution lattice comparison. None of these identities reconstructs the actual prime histogram beyond the width-45 read or solves Gilbreath.
