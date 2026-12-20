# Exact randomized balance gap for short overlapping stride windows

[Erdős's discounted-flow obstruction](https://github.com/eliottcassidy2000/math/blob/61905f0e474a3be32c650dc3602cd555a725fb2c/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md) gives the TV lower bound (1−r)(1−2^(−d))/(1+r) from the marked start, where d is the number of overlapping bits and r is the geometric ratio. We can compute the **exact convex relaxation** when 1≤d≤m, with stride m. In this range the overlap graph is complete directed with equal edge multiplicities (including loops). The formula below is sharp for an expected occupation measure, not necessarily for a single tape.

Let V=2^d, a=1/V, and set b=a(1−a), Delta=(1−r)(1−a). Minimize the TV distance to the uniform distribution on the full visible window, among expected discounted occupations of random arbitrary tapes with a fixed initial overlap state S. The exact answer is
```
gap = Delta/(1+r)   if r ≥ (V−1)/(V+1),
      Delta−r b    if r ≤ (V−1)/(V+1).
```
In particular at the first one-bit overlap the crossover is r=1/3, and the lower bound in the first line is exactly sharp in the convex relaxation through the entire interval [1/3,1).

## Reduction to a four-entry transportation problem

A window has m+d coordinates and the first and last d are disjoint. The overlap state consists of d bits. Each ordered pair of states labels exactly 2^(m−d) parallel edges by the middle coordinates. For an expected discounted edge law x, at each vertex
```
out_x − r in_x = (1−r) delta_S .
```
Conversely every nonnegative edge law with this relation is realized as the expected occupation of a Markov policy. Choose outgoing edges proportional to x from each visited vertex. The row marginal of x solves the discounted state occupancy identity for the resulting kernel, and that identity has a unique solution since r<1. The filtered-tape realization of legal paths then supplies the random arbitrary tape.

Average over simultaneous permutations of the V−1 nonstarting states and over parallel edges. Uniform comparison and the flow identity are preserved, and TV cannot increase. Collapse the ordered state pair to SS, SO, OS, OO (O denotes any other state). Their reference masses are a², b, b, (1−a)². Their contribution to the marked flux has respective coefficients 1−r, 1, −r, 0. Its target increase over the reference is Delta. Symmetry means that satisfying the marked coordinate satisfies all other flow coordinates automatically.

Mass can do the most work by moving from OS to SO, gaining 1+r per unit, but the donor has only b mass. Thereafter the best remaining donor is OO with gain 1. These two donors always suffice since (1+r)b+(1−a)²≥Delta. More formally a cost t measured in TV can increase marked flux by at most min((1+r)t,t+r b); the greedy transfers attain both pieces of this bound up to Delta. Solving gives the displayed answer. The single-tape minimum is at least this and at least the first-term excess max(0,1−r−1/2^(m+d)). The latter can exceed the flow bound. Neither relaxation attainment nor single-tape attainment implies attainment on primes.
