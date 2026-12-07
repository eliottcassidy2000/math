# What 56 and 61 actually measure: the golden trace on Moore graphs and the simplex shelf

The earlier [cycle/simplex axes](../cycle_simplex_axes_20261206/README.md), [mixed simplex bases](../simplex_tournament_mod18_20261205/MIXED-SIMPLEX-BASES.md), [63–65 tied shelf](../simplex_tournament_mod18_20261205/DETERMINANT-SIMPLEX-63-64-65.md), [golden quintic](../golden_quintic_recursive_colors_20261203/QUINTIC.md), and [smooth/cork comparison](../zagier_odd_turn_tournament_and_cork_boundary_20261206/README.md) name several meanings of the same numbers. Keep four axes separate: graph degree, affine simplex dimension, degree of a simplex-number denomination, and smooth sphere dimension.

## 1. A Moore neighborhood really produces a simplex

For a diameter-two Moore graph of degree d the order is N=d²+1, there are no triangles or squares, and every nonadjacent pair has exactly one common neighbor. The adjacency matrix satisfies
    A²+A=(d−1)I+J.
The nonprincipal eigenvalues are λ,μ=(-1±sqrt(4d−3))/2. Hoffman and Singleton force d∈{2,3,7,57}; the first three exist, degree 57 is open ([original paper](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)).

This gives a literal simplex, not just a numerical d−1: project each coordinate vector e_x orthogonally to the positive nonprincipal eigenspace, writing p_x for the result. Its projector is
    E=(A−μI−(d−μ)J/N)/(λ−μ).
The d neighbors of any vertex are mutually nonadjacent, so their p_x have the same squared norm and constant pairwise inner product. The difference between the diagonal and off-diagonal Gram entries on that set is −μ/(λ−μ)>0. Centering them therefore gives a regular (d−1)-simplex, with centroid (λ/d)p_v before centering (use EA=λE). This is an exact local affine dimension, not the dimension of the whole graph. The four possibilities are 1,2,6,56, with the last conditional. In the degree-57 case the simplex boundary would have dimension 55, not 56. A 56-dimensional affine simplex is not a smooth 56-sphere.

For comparison the positive/negative global eigenspace multiplicities are (2,2), (5,4), (28,21), and conditionally (1729,1520), from their sum and the zero trace of A. Local dimension, global multiplicity and count of vertices are different readouts.

## 2. The same golden quintic gives an exact Moore filter

The golden polynomial is D₅(X)−3, with D₅(X)=X⁵−5X³+5X. Its trace identity is D₅(u+u⁻¹)=u⁵+u⁻⁵, and 3=φ²+φ⁻². The earlier [S₅ neighbor work](../golden_quintic_calegari_artin_neighbors_20261204/README.md) concerns Galois/Artin information of a polynomial. Evaluating D₅ on a Moore adjacency matrix is a different operation, but the quadratic reduction makes this connection exact:
    D₅(A)=(d−2)²A − 2(d−1)(d−3)I + (d³−7d+6)J.
On the centered subspace reduce X²=(d−1)−X; the affine remainder is (d−2)²X−2(d−1)(d−3). The value at d supplies the J coefficient. In particular:

- On the Moore pentagon C₅, D₅(A)=2I. The two nonprincipal golden conjugate eigenvalues are both collapsed to 2. This is the trace identity at fifth roots of unity.
- On Petersen, D₅(A)=A+12J. So this quintic preserves all adjacency information after removing the constant channel. Its row sum is D₅(3)=123=φ¹⁰+φ⁻¹⁰. The lower odd coordinate of 123 is **61**, since 123=2·61+1.
- In every degree >2 the coefficient (d−2)² is nonzero, so knowing the labeled quintic matrix, N and d recovers the entire adjacency matrix. The special collision is in degree two, not a generic loss from passing to a quintic.

Since every closed walk of length five in a girth-five graph runs around a pentagon, tr D₅(A)=tr A⁵=10 times the number of pentagons (tr A=tr A³=0). Each diagonal of D₅(A) is d(d−1)². This gives 1,12,1260 pentagons for the three actual graphs, and conditionally 58,094,400 for degree 57. The [replay](replay.js) verifies the matrix identity on three explicit graphs. The spectral identity is a necessary test, not a construction of the degree-57 graph.

## 3. What the simplex scaffold 2,3,6,18,36 does

The finite graph reading of its midpoint pairs is recovered in the [cycle/simplex axes](../cycle_simplex_axes_20261206/README.md). If t=sqrt(4d−3), the genuine Moore pairs (t,d)=(5,7),(15,57) lie at arithmetic centers 6 and 36. The middle pair (15,21) at center 18 is the dilation by three of (5,7), not a third solution of the Moore equation. That tests a proposed identification instead of accepting every pair of nearby labels.

There is a separate exact representation reading. With S_d(j)=binom(j+d−1,d) and S_d(0)=0, degrees 2,3,6 are critical by the reciprocal-sum counting bound: 1/2+1/3+1/6=1. Replacing 6 by the Moore label 7 makes the exponent 41/42, so almost all integers would be missed. Adding the two higher axes gives 13/12, extra 1/12; this is a count of available index choices and not a universality proof. The observed first missing height on the critical (2,3,6) alphabet is **61**. There is a short exact check: S₆≤61 gives 0,1,7,28, leaving 61,60,54,33; none lies in the sum of the two small shelves S₂ and S₃. The replay checks all smaller heights.

Now tie the two higher axes at j=2. They supply S₁₈(2)+S₃₆(2)=19+37=**56**. The residual 5 at the hole 61 is 3+1+1 on ranks 2,3,6. Thus the all-positive five-axis repair is
    61=3+1+1+19+37.
The same tied 56 shelf already supported the archived 63→64→65 handoff. It does not supply a pointwise lower bound for all targets. The [earlier unsigned census](../simplex_tournament_mod18_20261205/STAIRCASE-FOREST-FIVE-RANKS.md) finds the rank-18 and rank-36 repairs separately through a large finite interval; this says neither axis is uniquely responsible for universality.

## 4. Where smooth Poincaré really enters, and where it does not

The known positive smooth dimensions are 1,2,3,5,6,12,56,61. [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) settle the odd-dimensional uniqueness list and the 61-stem result used there; [Behrens–Hill–Hopkins–Mahowald](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12301) establish the even list below 140, leaving dimension 4 unresolved. The assertion excluding all further even dimensions is not proved by these results. Do not read uniqueness of a smoothing as automatic vanishing of every stable homotopy invariant. A homotopy-sphere obstruction and a labeled graph spectral projector do not have the same input or output.

There are exact overlaps worth retaining: the possible local Moore simplex dimensions 1,2,6,56 lie in the known positive list; the golden/Petersen trace produces 12 as a pentagon count and 61 as a half-height; the simplex basis has its first hole at 61 and a tied shelf 56 that repairs it. Conversely smooth-positive dimensions 3,5,12,61 would require unsupported Moore degrees 4,6,13,62 if one tried to invert d−1. And the simplex denomination ranks 18 and 36 are not in the smooth-positive list. Thus there is no equivalence of exceptional sets. The productive common question is which response is still observable after taking a quotient: a Moore spectral projector, a simplex-dimension budget, and a stable smoothing invariant preserve different information.
