# Multiple free winding phases: exact localization in small edge-flow windows

[Euler's one-extra-cycle rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bea23a0ef90f488c0ec21de4bb66912bcdd2f42a/notes/exact-joint-winding-repair-at-one-extra-cycle.md) checks integer neighbors of crossings. For r free phases, simply rounding intersections coordinatewise has no justification. The right window is in **the named edge-flow coordinates**, not in the chosen coordinates on the phase lattice.

## Exact localization theorem

Fix a connected finite physical graph, a root, positive edge traversal prices, and a feasible marked winding target. Let f(z)=f₀+Hz run over all integral circulations with that target, using an integral basis of the winding-zero lattice and z∈Z^r. H has full column rank, f₀ and H are integral. For r=0 there is one solution; assume r≥1. Put
`
Δ = max {|det H_J| : J is a set of r physical edges}.
`
This is independent of the chosen integral basis of the kernel. There is a physical optimum f(z) at which **r independent edge rows satisfy |f_e(z)|≤Δ**.

Consequently enumerate independent sets J of r rows and test each vector u∈[−Δ,Δ]^r∩Z^r as the actual edge flow on J. Solve H_J z=u−(f₀)_J and retain integral solutions only. At most binom(E',r)(2Δ+1)^r candidates suffice, with E' the number of varying edges. Price each using the exact [traversal-plus-connection formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fb70d7aa2d2a9329ca4d8aac0c3104056eb47e44/notes/unit-clock-repair-circulation-and-steiner-cost.md). No bound on the size of f₀ or the unknown optimal phase is used. This is a candidate bound, not a polynomial-time claim for connectors or binary-encoded Δ.

**Proof.** Choose a globally optimal integer phase, and restrict to its exact sign pattern on the physical edges. Impose f_e=0 on zero edges, f_e≥1 on positive edges and f_e≤−1 on negative edges. On this integer region the support is fixed, hence the connector term is constant and traversal cost is affine. There are finitely many minimizing integer phases because all prices are positive and H has full column rank. Choose a vertex z of their convex hull.

If the rows with |f_e(z)|≤Δ span fewer than r dimensions, extend a basis of them to r−1 independent rows of H (allow the empty selection for r=1). A cofactor vector v of these r−1 rows is nonzero, integral, and annihilates their span. Its scalar product with any edge row is, up to sign, an r-row minor, so |H_ev|≤Δ. All near rows have unchanged flows at z±v. Every other row starts with |f_e(z)|≥Δ+1, so its sign is unchanged as well. Both phases lie in the same exact sign region. The average of their affine costs is the optimum, so by global minimality both are optimal. This contradicts extremality of z. Thus the near rows span r, proving the claim. Unlike independently rounding a real solution, this argument does not leave the marked integer fiber.

## Read the window directly from winding and incidence

Let k=d+r be cycle rank, B the physical-edge-by-fundamental-cycle matrix, and W the d-by-k winding matrix in these cycle coordinates, of row rank d. Put g=[Z^d:W Z^k], the positive gcd of the d-rowed maximal minors of W (g=1 for d=0). For any set J of r physical edges,
`
           |det H_J| = |det [W; B_J]| / g.
`
Indeed choose a Z-basis of ker W and append lifts of a Z-basis of W Z^k. They form a unimodular basis of Z^k, and the stacked determinant is block triangular in that basis, with diagonal determinant magnitudes g and |det H_J|. In particular g alone does not price the window; one needs the **same** stacked W/physical-edge minors.

For a further bound, when B_J has rank r choose r pivot columns with minor ±1. This is possible since a fundamental cycle matrix is totally unimodular (for a square minor of its tree-edge part, replace the corresponding columns of the reduced tree incidence matrix by the selected chords; chord rows form an identity). Solve B_J x=0 using each free coordinate once. In these d kernel basis vectors the pivot entries are 0 or ±1 by Cramer's rule and there are at most r+1 nonzeros per vector. Completing the B_J rows by the d coordinate rows on free entries is unimodular. Hence |det[W;B_J]| is the determinant of W evaluated on those d basis vectors. With L=max |W_ij| and d≥1, Hadamard gives
`
                 Δ ≤ d^(d/2) ((r+1)L)^d / g.
`
Dependent B_J rows give zero. If Δ=1, only the three exact edge flows −1,0,+1 need be tried in each marked independent coordinate, *regardless of the affine offset*. For one free phase the original 3E' rule is usually stronger; this theorem covers all r without pretending overlaps have zero cost or that real minima round in the phase chart.

This isolates a finite comparison algorithm. It provides neither a cross-prime bound on the stacked minors nor an absolute shtuka.
