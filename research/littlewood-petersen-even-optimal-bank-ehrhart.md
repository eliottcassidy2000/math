# A five-dimensional lattice polytope counts the even-distance Petersen banks

The [two-local classification](./weil-petersen-fixed-two-local-optimal-bank-classification.md) identifies every optimal bank at distance 2m with a labeled multigraph on five flags, all degrees 2m, each edge multiplicity at most m. The exact generating function for their number N(m), starting with the empty m=0 chart, is

`Σ N(m) z^m = (1+6z+16z²+6z³+z⁴)/(1−z)^6.`

Equivalently N(m)=1+11·choose(m,1)+50·choose(m,2)+100·choose(m,3)+90·choose(m,4)+30·choose(m,5). The leading term is m^5/4. At distance 12 there are 4,347 labeled optimal banks, or at distance 16 there are 15,069. The normalized volume is 30, not the number of states or of physical pair types.

## Why this is a polynomial, not a parity fit

Use the polytope P in ten named K5 edges, with unsigned incidence Ax=2·1 and 0≤x≤1. A lattice point of mP is exactly a bank. The unsigned incidence matrix has rank five (a triangle kills any nonzero linear dependence among rows); x=1/2 strictly satisfies every inequality, so the polytope has dimension five. At a vertex, the columns of A indexed by non-bound edges must be independent. A component of that free graph is then a tree or an odd unicyclic graph: a connected component with two cycles has too many edges, and an even cycle gives an alternating dependence.

After setting the bound edges to 0 or 1, the remaining integer degree vector has even total. Peeling leaves determines integral tree-edge values, preserves this parity globally, and leaves at most one odd cycle (five vertices cannot contain two disjoint odd cycles). The alternating cycle equations have halves only when the residual cycle degree sum is odd. It is even, so every vertex is integral. Ehrhart's lattice-polytope theorem now makes N(m) a polynomial of degree five. Six exact enumerations suffice, yielding forward differences 1,11,50,100,90,30. Those enumerations can be read from the prior classification; at m=0 there is one empty solution.

There is also a structural explanation of the palindromic numerator. The lone interior point of 2P is the all-one edge vector. Translate by it: the new polytope is the cube [-1,1]^10 cut by the five-dimensional integer incidence kernel. Each facet has equation ±x_e=1, a primitive lattice covector at lattice distance one (a square switch takes x_e=±1). Thus the translated dilation is reflexive. This is the same square-switch geometry as the marked-seam lattice, but counts positive degree-constrained repair banks rather than linear obstructions.

The odd-distance unconstrained and capped counts are not used in this proof; they are inhomogeneous degree slices and should not be deduced just by replacing 2m with 2m+1.
