# The chord and the arc give two Young diagrams and a 9/4 tournament ratio

Set the center at the origin. The inner corner on the arc is (R−a,R−c). The interior diagonal of length b is the other diagonal of the rectangle whose center-to-corner diagonal has length R. Hence b=R and (R−a)²+(R−c)²=R². The new chord d joins (R,0) to (0,R), so d=√2 b. The quadrilateral with sides a,b,c,d has area [R²−(R−a)(R−c)]/2=(a+c)R/2−ac/2. The inner diagonal and d are parallel precisely when a=c; in general neither may be substituted for the other.

## One boundary, two exact readings

For positive integer R≥2 take the positive lattice cells in the quadrant under the chord (i+j≤R) and under the arc (i²+j²≤R²). They give two Young diagrams, λ_ch and λ_arc, both with first row and column of length R−1. The chord has R(R−1)/2 cells. If G(R)=# {z∈Z²: |z|≤R}, then

    G(R)=1+4R+4|λ_arc|
        =1+2R(R+1)+4|λ_arc minus λ_ch|.

Consequently the circle error is exactly 4 times the cap's cell count minus its quadratic area term, with the displayed linear boundary correction. One can fold each quadrant to the 1/8 wedge: the strict positive wedge occurs eight times, the positive axes four times, and the positive diagonal four times. Neither boundary orbit can be discarded if the goal is an exact count.

Here is an exact transfer to [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), not an implication between the two conjectures. Compile any Young diagram into the inversion board of a binary apex word, with 1-rows in increasing word order and 0-columns in decreasing word order. Such a word exists: interleave the fixed orders so each successive 1 has precisely its row length of 0's after it. In an inversion cell, the letters strictly between the 1 and the 0 are precisely the cells on its right and below in its hook. Thus hook length h is the distance between its two ends. The [archived single-apex formula](../05-knowledge/results/chanpak_fixed_prefix_exact_gap_20261209/README.md) gives the Hamiltonian path count

    H(λ)=1+Σ_cells (2^(h−1)+[h=1]).

The ordinary Gauss read counts cells with weight one; the Chan–Pak read counts the same cells with exponential hook weight. In this family the attached transitive spine has length 2R−2 on either diagram, so the two tournaments have the same order 2R−1.

## The 9/4 distinction comes from the shared corner, not the outer area

On the chord staircase h=2R+1−2(i+j). There are R−1 corner cells. Summing the finite geometric series gives

    H_ch(R)=(4^R+6R−1)/9.

On the arc, h≤2R−1−i−j, since no row or column exceeds R−1. For each i,j ≤ floor(√(2R−1)), equality holds: the i-th row and j-th column still have length R−1. After division by 4^R, the exponential weight in that whole corner is 2^(−2−i−j); outside the corner it is bounded by the same summable weights. The constant 1 and at most R−1 hook-one corrections are negligible. Therefore

    4^(−R) H_arc(R)=1/4+O(2^(−√(2R)+O(1))),
    H_arc(R)/H_ch(R)→9/4.

This is an exact mechanism for the 9/4 echo, not a matrix-multiplication exponent. Nor can an area estimate substitute for the marked hooks: the diagrams (4) and (2,2) each have four cells, but their apex tournaments have respectively 17 and 11 paths. The global Chan–Pak target still requires an exact selector, not just control of a total or a density.

## What carries back to Collatz

The [moving 1/8 multiplication-table wedge](./collatz-moving-wedge-first-hit-and-long-signed-joins.md) uses 1≤i≤j≤2u+(s−1)/2 at current height u on signed rail s. Place the marked seed at (q,q), q=2n+(s−1)/2. With a circular boundary of radius √2·(2u+(s−1)/2), the same diagonal point lies in the closed octant exactly when u≥n; indeed it belongs to the circular wedge or the straight chord wedge of the same radius. The two boundaries agree on that marked ray, although away from it their cell counts differ. So the circle deformation preserves the first-hit predicate as long as the mark is kept, but its unmarked Gauss discrepancy supplies no reason that a positive orbit must exit.
