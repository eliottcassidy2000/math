# Four reads per allowed lie, from the cube bipartition

In the [three-bit punctured carry model](https://github.com/eliottcassidy2000/math/blob/55fd7111672ef89964cc4dc1a5215e29fe94e0de/research/moore57-punctured-latin-adaptive-carry-through-three-faults.md), an affirmative answer to any informative query picks out an edge of the three-cube: the query fixes two of the three literals. An adaptive strategy correcting e adversarial answers needs at least **4(e+1)** queries, for every e, including repeated queries.

Follow its all-zero branch. An orientation remains possible precisely when at most e queried cube edges on this branch are incident to that orientation. Each cube edge hits exactly one even and one odd orientation. With fewer than 4(e+1) questions, neither set of four orientations can all have been hit e+1 times. Thus the all-zero branch still has at least one even and one odd candidate, so the branch is feasible and the strategy cannot yet stop. Constant queries only make this lower bound stronger, by taking their truthful answers and ignoring them.

The bipartition is essential: counting incidences without distinguishing the two classes only yields ceil(7(e+1)/2). This settles the uniform lower bound but does not prove a matching strategy beyond the four checked budgets.
