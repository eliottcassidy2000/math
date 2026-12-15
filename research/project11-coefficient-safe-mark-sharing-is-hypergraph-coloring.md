# Project 11: coefficient-safe sharing contains hypergraph coloring

The [source-level equal-mark comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ea09b5fed1f1f7af3533910e3d8aaea22ed577ef/sources/project11-quotient-sharing-and-explicit-joint-envelope.md) preserves evaluation and the upper Witt windows, but requires a fresh coefficient check. The [sharp coefficient-fiber bound](https://github.com/eliottcassidy2000/math/blob/2165a0413aa057b27e878a42580120d1b7aba65d/research/project11-shared-selector-sharp-house-coefficient-growth.md) checks a proposed identification. Choosing the identification optimally is a different problem.

Consider only the coordinate budget and coefficient cap after identifying equal marked integer coordinates in explicitly sparse integral polynomials. A certificate is the partition of equal marks; rename monomials and sum their coefficients to verify it in polynomial time. The decision problem is NP-complete even for one degree-two integral relation that vanishes at the marked point, coefficients initially ±1, and coefficient cap 1. Indeed the following produces an exact chromatic number, not just a reduction with slack.

## Tagged relations

Let H be a nonempty (B+1)-uniform hypergraph. Give every vertex coordinate X_v the same marked value 2. Give a single coordinate Y the marked value 2(B+1). Give each edge e its own coordinate Z_e, with mutually different integer marks greater than 2(B+1). Take the single relation

    P = sum_e Z_e ( sum_(v in e) X_v − Y ).

Each summand vanishes at the marked point. The only permitted identifications are among the X_v; the other |E|+1 coordinates cannot merge. After any identification, the coefficient of Z_e X_C is exactly |e∩C|, where C is a resulting mark class. The coefficient of Z_e Y remains −1. Thus the absolute coefficients are at most B iff no edge is monochromatic. The minimum joint coordinate count at cap B is exactly |E|+1 plus the weak chromatic number of H.

For an arbitrary prescribed integer coefficient cap M≥1, scale the graph fixture by M; a color collision then produces 2M, so the same hardness holds at that cap. For B=1 this is ordinary graph coloring ([Karp’s original NP-completeness proof](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf)). It is not an artifact of many relations: the edge tags preserve all tests inside one sparse quadratic. For B=2 a single three-vertex edge gives the smallest pairwise trap: every pair of the vertex marks can be merged, yet merging all three makes a coefficient 3. For the graph C5, every individual permitted color class can be checked locally, but two classes never suffice; at least |E|+1+3=9 coordinates remain at cap one.

## What this does and does not transfer

- The [envelope and source comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ea09b5fed1f1f7af3533910e3d8aaea22ed577ef/sources/project11-quotient-sharing-and-explicit-joint-envelope.md) can use any proposed partition. The result above concerns the isolated post-identification coefficient cap and coordinate budget, not NP-completeness of the whole Lean selector or of a specific abc/Roth input. It uses no term rescaling or relation replacement after substitution.
- The [ordered common-subdeck optimization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baeb4cde5e0d742eddb909bbfe63200e733bf0dc/sources/project11-optimal-order-preserving-subdeck-alignment.md) has its own pairwise trap at the stage level. Here the trap already appears before any stage interleaving, in the coefficient fibers themselves.
- The [marked binary-matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves) and [PH unique-fiber track](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md) suggest keeping a certified partition as a named witness. The graph case is a symmetric incompatibility relation, not a tournament without extra data. The existential certificate gives no PH separation.
