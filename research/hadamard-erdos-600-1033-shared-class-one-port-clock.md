# Exact shared-class book balancing when one side has one port

This handles a first overlapping case of the [matching-of-partial-blocks result](https://github.com/eliottcassidy2000/math/blob/69409dea9db7e4ac8f739d0228a6c7deb8bb1e49/research/hardy-erdos-600-1033-balanced-sparse-blocks.md). It is a template result connecting the objectives in Erdős #600 and #1033, not a general extremal theorem.

Use three independent sets A,B,C of sizes a,b,c, with B×C complete. Every vertex of A has exactly one neighbor in B and t neighbors in C, where 1≤t≤c. Let B_max be the maximum number of triangles through any edge. Then

    min B_max = max(t, ceil(t·ceil(a/b)/c)).

A fill with every edge supported by a triangle exists exactly when

    t·floor(a/b) ≥ c.

The very same construction attains both properties and has maximum triangle degree sum at most one above the optimum for this template. It attains the exact optimum whenever b divides a or c divides at.

## Keep the shared class and the global column clock

Let n_j count A-vertices assigned to the j-th B-vertex, and set these counts to floor(a/b) or ceil(a/b). Process the groups in order. On one continuous cyclic clock of length c, give each successive A-vertex the next t consecutive distinct C-vertices and advance the clock by t. Do not restart the clock at group boundaries.

The codegree on AB edges is t and on AC edges is 1. On edges from the j-th B-vertex across to C, it is floor(n_j t/c) or ceil(n_j t/c), since the whole group is one consecutive interval of n_j t visits. On the C shore the total A-degrees are also balanced, since *all* the groups together make one interval of at visits. These are simultaneous rather than separately rounded guarantees.

In any fill some n_j≥ceil(a/b); that group's maximum BC codegree is at least ceil(n_j t/c) by averaging. Likewise some n_j≤floor(a/b); if n_j t<c, its BC edges cannot all be covered. The construction therefore proves both optimality assertions.

## What the same fill gives the triangle degree sum

Write m_l for the number of A-neighbors of the l-th C-vertex and D₀=b+c+1+t. Every triangle has degree sum D₀+n_j+m_l. Across the at triangles the average degree sum is

    D₀ + (t∑ n_j² + ∑ m_l²)/(at) ≥ D₀ + a/b + at/c.

Thus every fill has maximum at least D₀+ceil(a/b+at/c). The single-clock construction makes the maximum at most D₀+ceil(a/b)+ceil(at/c), proving the one-unit bracket and the exact cases. Independent balancing of the two blocks alone does not imply this: it can leave an entire B×C cell uncovered. The retained mark is the clock phase across group boundaries.

Example: a=6, b=2, c=4, t=2. Each group has six visits and gives codegrees 1 or 2 on BC while the global C column counts are all 3; the maximum triangle degree sum is exactly 15 and the largest book has 2 pages. Restart a locally balanced clock for both groups and the global C column counts become 4,4,2,2, increasing the maximum degree sum.

## Small exact audit

An exhaustive check of 20,494 labelled fills across 72 size profiles (1≤a≤4, 1≤b,c≤3, 1≤t≤c) confirmed the book optimum and the no-uncovered-edge criterion. The triangle-degree upper endpoint was optimal at 71 profiles. At (a,b,c,t)=(4,3,3,1), the four placements (0,0),(0,1),(1,2),(2,2) give the lower endpoint, since the only high B and high C columns do not meet in an A-row. This last example need not cover all BC edges; the coverage theorem separately characterizes that condition.
