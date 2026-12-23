# Exact union of increasing paths: balanced interval-cut tariff

Read the mathematical acyclic increasing-step counting argument of [note 155](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000155-nondeterministic-bp-beyond-nechiporuk/README.md). The source is about encoding selected steps; here we give an exact combinatorial theorem for the maximum number of physically distinct steps that can be shared by r increasing paths. No new general branching-program or determinant lower bound.

Place N=h+1 named vertices 0,...,h in a total order. Each allowed arc i->j has i<j. Let E(h,r) be the largest cardinality of the union of r paths from 0 to h, where paths may be repeated. Then
```
E(h,r)= min_{b=1,...,N} [r(b-1)+(b-s)C(q,2)+s C(q+1,2)]
q=floor(N/b), s=N-bq.
```
This is an exact balanced-block formula, not an asymptotic upper estimate.

## Interval formulation

An arc i->j occupies exactly the consecutive elementary gaps i,...,j-1. A union of r increasing paths has at most r arcs occupying any gap. Conversely any set of distinct arcs with that property can be colored in r colors so overlapping gap intervals have different colors: sweep from left to right and give each newly active interval an unused color; the capacity bound ensures one exists. Each color is a chain of non-overlapping intervals, completable to a path from 0 to h by jumping across gaps between its intervals. Thus optimizing selected distinct arcs with capacities r on every gap gives exactly E: a maximum such collection is itself the union of the completed paths (extra arcs would contradict maximality).

## Exact dual

Choose each interval at most once. The linear relaxation has constraint matrix with consecutive ones in every interval column, plus individual bounds 0<=x_e<=1. It is totally unimodular: for any subset of gap rows, alternating signs in their increasing order gives column sums 0,+1,-1; identity rows preserve the property. Therefore the LP and its dual have integral optimum. The dual has nonnegative integer cut prices y_t and upper-bound prices z_e, minimizing r sum y_t + sum z_e subject to sum_{t in e} y_t+z_e>=1. We can truncate all integer prices to 0 or1 without loss. For fixed selected cut positions, optimal z_e=1 precisely for intervals missing all cuts.

If b-1 elementary cuts are selected, they partition the N vertices into b nonempty consecutive blocks of lengths L_i. The arcs avoiding every cut are exactly sum C(L_i,2). Minimizing this count given sum L_i=N forces balanced block lengths: if L_i>=L_j+2, moving one site from i to j strictly decreases cost. Minimizing over b proves the formula. Saturation to the entire complete acyclic graph begins exactly at r=floor(N²/4), the largest possible single-gap load.

## Infinite-size density and triangular breakpoints

Fix r, write r=k(k+1)/2+s with 0<=s<k+1. Then
 lim_{h->infty} E(h,r)/h = k+s/(k+1).
Indeed the dual cost per vertex of a long balanced division into blocks of length L is r/L+(L-1)/2 (boundary subtraction r is O(1)). Its minimum over positive integer L is at L=k+1, or also k at the triangular equality. More formally for any lengths L_i the dual objective is sum_i L_i*(r/L_i+(L_i-1)/2)-r >= N*minimum-r, while using blocks of length k+1 and one residual block attains it up to O_r(1). A direct primal construction takes every interval of length <=k and s starting residue classes modulo k+1 of intervals of length k+1. Every gap sees at most k(k+1)/2 short intervals and s long ones; boundary only helps. Their edge density tends to the same minimum.

This is the triangular threshold implicit in the paper's short/long-step heuristic, with an exact constant, finite boundary and actual multi-path witnesses. At r=3 density 2, at r=6 density 3, at r=10 density 4. Intermediate s interpolates linearly rather than by an unmarked square-root approximation.

## Verification
Enumerated all 2^C(h+1,2) interval collections for h=1,...,5 (33,866 collections) and checked full maximum edge census for all r through saturation:
- h=1: 1
- h=2: 2,3
- h=3: 3,4,5,6
- h=4: 4,6,7,8,9,10
- h=5: 5,7,9,10,11,12,13,14,15.
Every exact dual value agrees.

## Archive joins
- [Grassmann nearest-pencil metagraph](https://github.com/eliottcassidy2000/math/commit/17de0bc3606bef46b385a0bc2ec56cb85cbb564a): the fixed named incidence pattern determines a graph invariant rather than just cardinality.
- [Random forest rank staircase](https://github.com/eliottcassidy2000/math/commit/f80a78ef4b8984094babb6a0ea23c13823566508): path structure has an exact extremal recurrence; here capacities at each ordered cut replace independent edge retention.
- [Missing forest comparison tariff](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): preserving comparison paths and retaining distinct physically available arcs are different operations, each with a sharp count.
- Gauss's recent rank-two label-interval layer bound and the user's Young staircase axes are directly relevant: all overlap capacities here are intervals, and the exact optimal dual is a balanced partition of those same axes.
