# Erdős #7: a shape-sensitive envelope for simultaneous tower elimination

**Status: PROVED finite deterministic bound.** This supplies a geometric
input for pricing several eliminated prime axes at once; it does not
prove the distortion sum is below one, or resolve
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

The single-axis tower reduction in
[Eriksson's preprint, Proposition 3.1](https://airr.science/papers/ARR-2026-392V98PPV884X8SR/versions/v1/)
bounds convex stage costs by compressing cylinders in the surviving
fiber. A mixed mask from moduli supported on two or more removed primes
has genuine geometry: its size alone loses information. The following
extension keeps some of that geometry at the same simplex-extreme-point
cost. It uses only the deterministic fiber problem, not any of the
numerical distortion certificates in that paper.

## Finite compression

Let G be a product of finite prime-power residue spaces G_i, with
N_i=|G_i|. Use the order on each G_i given by lexicographic order
of its digits starting at the *least* significant digit; every
zero-prefix cylinder is an initial segment. A rectangle is a product
of cylinders, allowing the full space as a cylinder. Let S⊆G be
any surviving mask. The load is

    L(x) = a + Σ_j w_j 1_{R_j}(x),  a,w_j≥0,

where the rectangle side lengths d_{ji} are specified but the labels
of R_j are arbitrary. For coordinate i, define C_iS by replacing its
intersection with each i-axis fiber by the initial segment of the
same cardinality. Define L* by replacing every side of every R_j
by the initial segment of the same length. For every permutation π of
the coordinates and every increasing convex Φ,

    Σ_{x∈S} Φ(L(x))
      ≤ Σ_{x∈C_{π_last} ... C_{π_first} S} Φ(L*(x)).

The compressed mask on the right is a down-set in all coordinates.
One may minimize the bound over orders, even separately for each
realization of the nonnegative stage weights.

**Proof.** Freeze the other coordinates and write s for the number
of survivors in the i-line. The active rectangles on this line give
one-dimensional load a+Σ_j w_j 1_{A_j}, with |A_j|=d_{ji}.
On any t sites its sum is at most a t+Σ_j w_j min(t,d_{ji}).
After aligning the A_j as prefixes the first t sites attain that
value simultaneously for every t. The s sorted loads on the
original survivors are therefore weakly majorized by the first s
loads on the aligned line. More explicitly, for a hinge (u−b)_+
the sum on the survivors equals the maximum over 0≤t≤s of
their top-t load sum minus tb, so the inequality holds for every
hinge. A constant plus a nonnegative linear combination of
the linear term and hinges agrees with any increasing convex
Φ on the finite set of relevant loads, by piecewise-linear
interpolation. This proves the step. Iterating leaves all
rectangle positions aligned. If the mask was already compressed
along coordinate k, its i-line membership sets are nested as k
varies; their sizes are nested too, so compressing i preserves
the previous k-compression. This proves the down-set assertion.

## Tier capacities and a strict test

Suppose labels at a fixed exponent vector e carry nonnegative loads
with total at most Z_e: the weights live in a simplex, since every
distinct original modulus contributes to just one label on that
tier. For increasing convex Φ, the summed cost is convex in all tier
weights. It is bounded by its maximum on the product of simplex
vertices. Hence it suffices to put the full Z_e on one rectangle
per tier, which is precisely the bound above. This allows arbitrary
caps by exponent vector; in particular a deficit on the zero tier
need not be subtracted on any nonzero tier. This is a conditional
per-stage calculation: it applies wherever comparison on the
remaining coordinates has already provided simultaneous caps.

On Z/3 × Z/5, delete row 0, column 0, and the point (1,1). These
are three admissible distinct moduli 3, 5 and 15 supported on the
removed axes. Seven sites survive. For unit caps on the four tiers,
the load is one plus a movable row, column and singleton. Either
coordinate order compresses the mask to row lengths 4,3,0. The
aligned loads on it are

    4, 2, 2, 2, 2, 1, 1.

This envelope is attained on the original mask: choose the
fullest surviving row 2, column 2, and their intersection. By
contrast, retaining just seven sites with no shape restriction
gives the aligned profile 4,2,2,2,2,2,2. The exact total is
14 instead of 16 before division by seven, and the strict gain
also applies to the hinge (u−1)_+. An exact finite check is to
loop over 3 row choices, 5 column choices and 15 singleton choices
and sum each hinge over the explicit seven sites. The maxima
for hinge thresholds 0,1,2,3,4 are respectively 14,7,2,1,0.

**Connection and limit.** The marked prime-adic sibling
[certificate](erdos7_prime_fiber_certificate_erdos_20261210.md)
keeps simultaneous activity on the same quotient coordinate.
Here line compression retains section counts through successive
axes, but forgets their labels and can still exaggerate the
attainable joint stage costs. The next step is to feed actual
3×5 survivor masks, then 3²×5, into directional-convex stage
bounds with the tier deficits retained. The full odd covering
problem is still open.
