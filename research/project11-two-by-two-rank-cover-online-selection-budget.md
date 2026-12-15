# How many reads select a radius-one center?

This answers [the column-sweep rank-cover question](https://github.com/eliottcassidy2000/math/blob/651f8bac139c07b89ce6bfe8efc0bf1e2c247d23/research/ramanujan_project11_two_by_two_rank_cover_ternary_quaternary.md). An unknown matrix X is in M₂(F_q), a scalar read is an arbitrary linear form of its four entries, and an output C succeeds iff rank(X−C)≤1 for every X consistent with the reports. The bank of admissible centers may be prescribed in advance, or unconstrained.

- With unrestricted centers the optimum is **two** reads over every field. Read the first column x and use C=(x,0).
- Over q≥3, any prescribed bank with **fewer than q² centers** needs at least **three** reads, even adaptively. The standard (2q−1)-center column-sweep bank attains **three**. Thus at q=3 and q=4 there are minimum banks with exact online price three; this does not claim all minimum banks have a three-read algorithm.

## The rank-one leaf argument

The quadratic form det on the four-dimensional vector space has nondegenerate polarization B(Y,Z)=det(Y+Z)−det(Y)−det(Z), including in characteristic two. If an affine subspace D+L consists of singular matrices, then polarizing its pairwise differences gives B(L,L)=0. Thus dim L≤2. A one-read leaf has dimension at least three; translated into the ball around its proposed center this is impossible.

For q≥3 an affine plane contained in the singular cone must pass through the zero matrix. For each v∈L, det(D+t v) vanishes for every t∈F_q. Its degree is at most two, so its coefficients vanish, giving det(v)=0 and B(D,v)=0. The two-dimensional totally isotropic space L has L^⊥=L, and hence D∈L. Applied to a two-read leaf in a radius-one ball about C, this implies **C lies in that very leaf**. Any correct two-read adaptive algorithm needs a nonconstant first read and an independent second read on every branch, so it has q² disjoint affine planes as leaves, requiring q² distinct centers. For q=2 the polynomial step does not apply; this argument does not price every binary prescribed bank.

For the standard column-sweep bank all centers have the same first column a and have second columns on two nonparallel lines. Read x with two scalar probes. If x=a, every center works. Otherwise read one linear projection of y transverse to x−a. This names the entire line y+span(x−a) without reading y. The line meets one of the two bank lines, so take that intersection for the center's second column, exactly as in the original covering construction.

## What this separates

Rank covering prices existence of a close named quotient. The read budget also prices knowing *which* quotient: a small static bank and a small online read tree do not automatically achieve their separate optima together. This is the finite last-lift model only; it neither lifts a prescribed pivot nor selects a Lean-side comparison.
