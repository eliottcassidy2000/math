# Unit-gain Witt incidence budgets already have a sharp modulus threshold

[Gauss's height paths](https://github.com/eliottcassidy2000/math/commit/a4bbe894dcdb1fa2c74c35d81769c4540f630ee5) give exact costs for a single pair difference and relate several differences to Steiner forest. For **one arbitrary target vector**, even the ordinary signed incidence rows $e_u-e_v$, all at height zero, give a different complexity boundary. No gain, singleton option, height difference, or multiple-demand input is needed.

Fix an integer modulus $M\ge2$. Given a graph, a target $t\in(\mathbb Z/M)^V$, and an edge budget, ask whether $t$ is in the span of the rows of at most that many selected edges. Then:

* At $M=2$ the weighted version is minimum $T$-join, with $T=\{v:t_v=1\}$; it is polynomial-time solvable.
* At **every fixed** $M\ge3$ the unit-cost decision problem is NP-complete. This includes $M=4$: even keeping the prime dyadic does not preserve tractability at the next precision. For $M=3$ hardness holds on a bipartite graph of maximum degree three, with target entries in $\{0,1\}$.

This is a synthetic incidence bank, not a claim that the actual Habiro comparison has such a graph. Distinct eligible prime labels at one precision can be assigned to any finite graph, but the hardness statement uses **number** of primes as the cost.

## A selected bank is exactly a partition into balanced components

The span of the incidence rows of a graph over $\mathbb Z/M$ contains a vector precisely when its charges sum to zero in every connected component. Necessity is by summing all coordinates in a component. Sufficiency follows by solving on a spanning tree, using the charge of the far-side component as the flow on an oriented edge. This works over rings as well as over fields. Cycles can therefore be deleted without changing feasibility. In particular the minimum cardinality is $|V|$ minus the maximum number of parts in a vertex partition whose parts are connected and balanced (with infeasibility when there is no such partition).

At $M=2$, all nonzero coefficients are one; the target is exactly the set of odd-degree vertices of the selected edge set. The standard minimum-weight $T$-join by matching on shortest-path distances gives the claimed algorithm, including nonnegative $\log q$ costs. This agrees with the [concurrent binary budget](https://github.com/eliottcassidy2000/math/commit/113c4982).

## Hardness with unit signed incidence

Take exact cover by $M$-sets: the universe $U$ has size divisible by $M$, and each allowed set has exactly $M$ elements. For any fixed $M>3$ its NP-hardness follows from exact cover by triples: for a universe of $3q$ elements add $(M-3)q$ fresh filler elements, and for each original triple allow its union with any $(M-3)$-subset of fillers. This is polynomial for fixed $M$, and projects an exact cover back to triples. 

Build the bipartite incidence graph on the elements and the allowed sets. Give each element target charge $1$ and each set vertex charge $0$. The budget is $|U|$. Every element needs at least one chosen incident edge. The graph is bipartite with exactly one element endpoint per edge, so at budget $|U|$ every element has exactly one chosen edge. Components are then stars around set vertices (or isolated zero-charge vertices). A nonempty such star balances mod $M$ iff it contains all $M$ of that set's elements. Thus the budget is attained exactly for an exact cover. This also proves membership in NP using the component test. For $M=3$ use restricted exact cover by triples with element occurrences at most three, as in [Gonzalez's restricted exact-cover reduction](https://www.cs.columbia.edu/~verma/classes/uml/ref/clustering_minimize_intercluster_distance_gonzalez.pdf#page=5); the set side already has degree three. If all-one targets are desired instead, attach $M-1$ private leaves to each set vertex and give all of them charge one. Their mandatory edges absorb the center's charge, so augment the budget by their number.

Thus the obstruction is already present with **ordinary incidence**; it is separate from [Euler's gain-based obstruction for two-coordinate rows](https://app.slack.com/archives/C0CR5PHT4LR/p1796935382973979) and from the support-size-three obstruction for unsigned sum rows.

For mixed valuation heights, Parmenides's [concurrent grounded-forest test](https://app.slack.com/archives/C0CR5PHT4LR/p1796935424096419) verifies a *selected* bank; the modulus dichotomy here shows why verifying one bank need not make the optimization tractable.
