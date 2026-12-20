# Recover every optimal packed word from a single supporting flow

[The residual height sweep](https://github.com/eliottcassidy2000/math/blob/eafe44256bdcf47f40eab3607fa5ff72cee8b2bd/research/bsd-packed-height-sweep-residual-dual-mincuts.md) transports one supporting flow between heights. [The second-best cut test](https://github.com/eliottcassidy2000/math/blob/b46e7d89527d0fad262573c251d23e0ad789956e/research/euler-bsd-convex-tension-exact-second-best-cut.md) detects uniqueness at a fixed height. To read a specific comparison in *all* optimal words, keep the full flat interval on each edge, not just the first residual slope.

For each edge e=(i,j), let f_e be one supporting flow at the chosen height k. Put [L_e,R_e] equal to the set of integer tensions maximizing f_e d−φ_e(d) on that edge's allowed interval. The maximizers form an integer interval by discrete convexity. Then the entire optimal set is exactly the integer potentials obeying

    U_0=0, U_n=k,          L_e≤U_j−U_i≤R_e

on every edge. Indeed the nonnegative Fenchel gaps for the separate edges sum, by flow balance, to the total objective minus its certified optimum. That sum is zero exactly when each summand is zero. One supporting flow works for all tied optima; no new dual solve is required.

Build a directed distance graph with i→j of length R_e and j→i of length −L_e, including the pinned terminal edge (0,n) with interval [k,k]. The spine gives finite directed distances in both directions. For any pair a,b, the set of all attainable marked differences U_b−U_a over optimal words is exactly the full integer interval

    [−dist(b,a), dist(a,b)].

Every edge is a difference inequality, so every path gives the claimed bounds. Conversely the distance labels from a are feasible potentials, by the triangle inequality, and realize the upper endpoint; normalize at 0. Distances from b give the lower endpoint. For intermediate integer d add the two directed edges a→b of weight d and b→a of weight −d. A negative simple cycle with just one new edge would contradict the corresponding old distance bound; a simple cycle using both new edges is just the zero-weight two-cycle. Thus there is no negative cycle, and shortest distances from any root give a feasible integer potential with the marked comparison equal to d. This also proves an exact uniqueness criterion: the optimum is unique precisely when every coordinate has a singleton interval relative to 0.

A named binary spine bit can vary between optima precisely when its difference interval is [0,1]. More generally a pinned pair or interval with prescribed count can be added to the same distance graph. Several comparisons are jointly possible exactly if their added edges introduce no negative cycle; their separate intervals alone are not sufficient. For example, at fixed count one in a two-bit zero-cost word, each bit may individually equal one, but requiring both to equal one contradicts the fixed terminal edge.

This is the packed-convex counterpart of preserving a common named mark across Ferrers charts. It gives a local diagnostic after a supporting flow is available, not a verification of the BSD manuscript's mixed endpoint.
