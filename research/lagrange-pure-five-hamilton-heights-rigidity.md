# Pure-five Hamiltonian heights: rigidity through 3125

For any tournament T, if 5 divides |Aut(T)| and 3 does not divide H(T), then H(T) is at least 8175. Consequently every tournament of Hamilton-path count 1,5,25,125,625,3125 is rigid, at every vertex count. The one-draw class-versus-tiling bias from the [fixed-height Poisson note](https://github.com/eliottcassidy2000/math/commit/b33d2d9475f68503237c860830392091a6f82f21) therefore vanishes *exactly* at these heights, not just to first order.

## Two possible orbit interactions

Take an automorphism g of order five by Cauchy's theorem. Its nontrivial vertex orbits have size five and each restricted tournament is the cyclic regular five-vertex tournament: the forward differences choose one member of each of {1,4} and {2,3}, and the four choices are all isomorphic.

1. If every pair of five-orbits has constant cross orientation, each five-orbit is a module in T. The edges between that orbit and any fixed vertex are constant by g-invariance, so this remains true even with many fixed vertices.
2. Otherwise take two five-orbits with nonconstant cross orientation. In the order-five cyclic index charts their cross orientation is an arbitrary nonconstant binary function of j−i mod 5. There are 4·4·30=480 possible named boards. Their minimum Hamilton count is 8175. Adding a vertex to a tournament cannot decrease H: any directed path through the old vertices can be extended by inserting the new vertex at the first suitable position, and restriction recovers the original path. Therefore the whole board has H≥8175.

## Why a cyclic-five module forces a factor 3

Fix an ordered Hamilton-path pattern outside the module and the slots occupied by maximal runs inside it. For r slots the runs are exactly an ordered list of r nonempty disjoint directed paths partitioning the module; all cross constraints depend only on the slot neighbors because it is a module. The number of choices is divisible by 3 for every r. At r=1 it is 15; at r=2 it is 90, from summing H(S)H(M minus S) over all nonempty proper subsets of M. At r≥3 the action permuting the ordered slots is free and r! is divisible by 3. This argument counts all actual Hamilton paths, even when the outside pattern by itself is not a directed path across the filled slots.

Together these give the claim. At pure-five height every automorphism order divides H, since it acts freely on directed spanning paths. Any nontrivial automorphism group in a pure-five fiber therefore has an element of order five.

## Finite certificate

For each pair of internal difference sets D_A,D_B in {{1,2},{1,3},{4,2},{4,3}} and each nonempty proper cross difference set E⊂Z/5, use A_i→B_j iff j−i∈E and count by the exact recurrence:

    D[{i},i]=1
    D[S∪{j},j] += D[S,i] for j outside S and i→j
    H = Σ_i D[all,i]

The histogram (height : multiplicity) is
8175:80, 8245:40, 8265:40, 15395:80, 15465:120, 15505:40, 15565:40, 15745:40.
The same subset recurrence on cyclic five gives H=15 and ordered two-path covers=90. Constant E contributes 32 additional control boards at H=225.

At any fixed pure-five height 5^b with b≥6, a nontrivial tilt requires a strong component consuming at least six of the b prime factors. Such core words have length at most b−5, so total variation is O_b(n^(-5)) rather than the earlier generic O_b(n^(-2)). This is only an upper bound; it does not construct a nonrigid pure-five witness above the threshold.

## Connections

* [Affine ratios and cyclic modules](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-ratio-intersection-cyclic-module-period.md): a cyclic index is useful only after checking its actual support; here the difference masks force a dichotomy between a module and a nonconstant seam.
* [Mirror-cycle signed component factorization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-mirror-cycle-orbit-signed-component-factorization.md): Heraclitus held named cycle orbits fixed before summing; here the same precaution separates named five-orbits before counting path runs.
* [Converse axes and orbit tariffs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/converse-graded-tournament-orbits-delsarte-ranking-tariffs.md): both have literal fifth-order symmetry, but odd converse features do not by themselves determine this divisibility.
* Random Plasma [profile_endpoints L142–205](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L142-L205): on a cyclic component the meeting-index shift transports the score by a fixed factor. Here the shift transports an entire cross-difference pattern, not an endpoint optimum. This is no Collatz implication.
