# The exact fixed tetrahedral probe budget for any number of lies

Generalize the [one-lie tetrahedral decoder](https://github.com/eliottcassidy2000/math/blob/5768862c3be4521083aad242def9eba94e7d53d9/research/gilbreath-pascal-tetrahedral-component-exact-read-budgets.md) and [two-lie mixed bank](https://github.com/eliottcassidy2000/math/blob/014599f6dbb3c15827e2cc1cd9c205da7c0aaf3d/research/gilbreath-pascal-tetrahedral-two-lie-mixed-bank.md). The hidden object is one of the six edges of a specified tetrahedron. There is one physical incidence test at each of its four vertices and m physically distinct equality tests per edge, with no rereads. For any t≥1, correcting t lies is possible iff m≥t, and the sharp fixed budget is
```
6t+2.
```
Every optimal bank uses all four vertex tests, uses t−1 equality copies on each edge of one opposite pair, and uses t copies on each of the other four edges. Thus the number of optimal physical banks is `3 binom(m,t−1)^2 binom(m,t)^4`. This is for a named component and fixed tests, not an adaptive result or a prime-gap bound.

## Lower bound and uniqueness of the count pattern

Let s be the number of selected vertex probes and x_e the number of equality probes on edge e. Let X=Σx_e. Two response words must differ in at least 2t+1 positions. For adjacent tetrahedral edges e,f, this means x_e+x_f+d_ef≥2t+1, with d_ef the number of selected vertex coordinates separating them. There are 12 adjacent pairs (the edges of the octahedral graph). Each selected vertex probe separates exactly six of them: it separates nine pairs in total, including each of the three opposite pairs. The total adjacency slack is therefore
```
4X+6s−12(2t+1).
```
It is at least 4: on any triangle of the octahedral graph the d_ef sum is even, as is the sum of its three x_e+x_f. The three required distances sum to an odd integer, so nonnegative triangle slack is at least 1. There are eight triangles and each graph edge lies in exactly two. Hence requiring total bank size X+s≤6t+2 gives total slack at most 2s−4, which is below 4 if s≤3. With s=4 a bank of smaller size has total slack below 4 too. Also adjacent edge words have distance at most 2m+2 even with all vertices, so m<t is impossible.

At size 6t+2 with all four vertices, adjacent pairs require x_e+x_f≥2t−1 while opposite pairs require x_e+x_f≥2t−3. If some x_e≤t−2, its four neighbors must have x_f≥t+1 and its opposite must have x_f≥t−1, which gives X≥6t+1 (a smaller x_e makes this worse). But X=6t−2. Thus all six entries are at least t−1 and the four extra copies above that amount must be spread over at least four entries: edges with no extra copy cannot be adjacent, so only one opposite pair can lack extras. Exactly the stated pattern follows. The distances in that pattern meet all requirements, and choosing physical copies gives the stated count.
