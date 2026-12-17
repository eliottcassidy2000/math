# Hardy–Littlewood triangle deficit via a pooled third prime

## Result

Write Λ for von Mangoldt, S₂ for the Hardy–Littlewood singular series of {0,2}, X an integer, and define
```
T(X) = sum_{X≤n<2X} Λ(n)Λ(n+2),
B(X,H) = (1/H) sum_{3≤h≤H+2} sum_{X≤n<2X} Λ(n)Λ(n+2)Λ(n+h).
```
With H=X, B(X,H)=S₂ X+o(X) is equivalent *unconditionally* to the twin-prime Hardy–Littlewood asymptotic, and hence to subquadratic deficit in [the twin-prime tournament tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md). Assuming ordinary RH, the same equivalence holds for H=⌈(log X)^(4+ε)⌉, every fixed ε>0. No assertion about individual triple asymptotics is needed. Only this signed mean over the pinned triples (0,2,h) is conjectural in the RH version. An average over *all three* shifts is not a substitute.

### The contraction

For n in the dyadic block put a_n=Λ(n)Λ(n+2)≥0 and C_n=(ψ(n+H+2)−ψ(n+2))/H. Exactly B=Σa_n C_n. For H=X the ordinary PNT gives C_n=1+o(1) uniformly in the block. Under RH use [the Selberg-integral bound, recalled by Goldston and Suriajaya](https://catalog.lib.kyushu-u.ac.jp/opac_download_md/7377441/7377441.pdf#page=5): Σ(C_n−1)² ≪ X(log X)²/H in the stated range. The usual integral passes to this sum directly for integer H since ψ(t+H)−ψ(t) is constant between consecutive integers. As a_n² ≤ (log(2X+2))²a_n, Cauchy–Schwarz gives
```
|B−T| ≪ (log X)² sqrt(X T / H).
```
At H/(log X)^4→∞, if T=O(X) then B−T=o(X). Conversely, B=O(X) implies T=O(X), by writing u=sqrt(T/X) and bounding u² ≤ O(1)+o(1)u. Thus there is no circular use of a twin-prime upper bound. More generally, a variance bound Σ(C_n−1)²=o(X/(log X)²) suffices.

[Pintz's fixed-set extension of Gallagher's singular-series mean](https://arxiv.org/pdf/1004.1084) gives H⁻¹Σ_h S(0,2,h)→S₂. Here a single new local mark h duplicates an old residue at p with probability ν_p({0,2})/p; otherwise it increases ν_p by one. The ratio of local factors averages to one. This is why the pinned mean has the *two-point* constant even though the actual observable is cubic. In contrast, a free average over both gaps can lose the gap 2 entirely.

Prime powers in either of the two fixed positions contribute O(√X log³ X) to the weighted pair sum, so removing them and partial summation recovers π₂(x)~ S₂ ∫₂ˣdt/(log t)². The estimate on [X,2X) passes to [1,x] by dyadic summation with nonnegative weights (integer endpoint discrepancies are negligible). The converse uses the same steps in reverse. The original tower minimizes Δ=|D|(|D|+1)/2, where D is the integer discrepancy from the twin clock and its reference. Thus Δ=o(X²/log⁴ X) iff D=o(X/log² X).

### One exact restriction on usable evidence

A global mean of unweighted or Λ-weighted Hardy–Littlewood pair errors over H shifts is insensitive to any one fixed shift once H/(log X)²→∞: replacing just one count arbitrarily within its trivial range O(X log² X) changes that mean by o(X). Better aggregate variance of the *one-prime clock* can shorten the third-coordinate window, but never evaluates the pinned cubic observable by itself.

### Archive dictionary

- [Conductor-exact score slices](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md): project a nuisance register out before reading energy. Here the nuisance is the third-prime clock, and the first two ports remain named.
- [Gilbreath dyadic three-window rank](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md): higher correlations can survive after every separate smaller read looks typical; lag marks cannot be exchanged for an unlabelled histogram.
- [Carousel physical triangle bank](https://github.com/eliottcassidy2000/abstract-structures/blob/7e3d86ba28fabe1ff96effe9926231345b983fe6/research/carousel-seven-names-exact-error-erasure-frontier.md): allowed physical probes and an unrestricted pooled observable have different budgets. The pooled cubic test neither provides each triple count nor asserts it is easier to establish.

This is a proved transfer and a still-open arithmetic estimate, not an implication from RH alone.
