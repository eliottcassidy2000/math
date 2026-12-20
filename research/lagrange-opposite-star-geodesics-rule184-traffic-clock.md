# Opposite-star geodesic states are a finite Rule 184 traffic lane

[The shifted-staircase geodesic theorem](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) describes the entire shortest-path interval between opposite ordered stars on m+1 names. Encode an ideal by its strict row lengths: put a particle at position j of a lane of length m iff a row of length j is present. Every forward unit move is one of:
- inject a particle at position 1 if it is empty;
- move a particle j→j+1 into an empty site.

The first move is a bridge replacement and the second a priority crossing. Thus the **parallel schedule** is exactly [the traffic cellular automaton Rule 184](https://arxiv.org/abs/adap-org/9705003) with permanently occupied left and right ghost sites: the left supplies particles, the right forbids extraction. If all currently enabled moves are made in each round, it fills an empty lane in exactly 2m−1 rounds. This is the unique fastest precedence-valid parallel schedule on the staircase: every cell lies on a longest chain of length 2m−1 and therefore must be updated in its rank round.

## How many operations are currently available?

Encode a state as b₁,…,b_m and adjoin 1 at both ends. Available forward moves are exactly the 10 boundaries. There are r of them iff the extended word has 2r transitions. Choosing those positions among the m+1 boundaries determines the entire word. Hence
```
# states with r available moves = binom(m+1,2r).
```
For a uniform state the largest possible simultaneous batch is floor((m+1)/2); its mean is (m+1)/4. This is separate from the [distance and replacement count](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md), and from the state distribution on a uniform shortest path.

## Exact completion clock from an arbitrary checkpoint

Track the holes rather than the particles. Holes move left when the site to their left is occupied and vanish on crossing the left boundary. If the initial holes are at x₁<⋯<x_h, the successive exit times obey t₁=x₁ and
```
t_j = max(x_j,t_(j−1)+2).
```
For proof, a hole can move at speed one, but it cannot enter position 1 until the tick after its predecessor exits, giving both lower bounds. If it is delayed further back at a move from site s to s−1, it can make that move the tick after its predecessor leaves s−1. The predecessor then still needs at least s−2 ticks to exit, so this obstruction, plus the s−1 remaining moves of the delayed hole, costs at most t_(j−1)+2 at the boundary. Unrolling the nearest-obstacle recursion gives the upper bound. Consequently the completion time is max_j(x_j+2(h−j)), or zero if there are no holes. Exact forward replay verified both the clock and batch counts for all 65,534 states at widths 1–15.

For a uniform checkpoint, let S_x be ones minus zeros up to position x. The clock becomes m−S_m+max_(x hole)S_x. In the reversed fair walk R_j=S_(m−j)−S_m, holes become up-steps, and the maximum is taken just before an up-step. For any integer b≥0, T≥m+b exactly when R reaches b+1. By reflecting the walk after its first hit,
```
Pr(T≥m+b) = Pr(R_m≥b+1) + Pr(R_m≥b+2).
```
Below m, the deficit is bounded by the initial down-run of the reversed walk whenever an up-step exists; the all-down case has probability 2^(-m). The binomial central limit theorem now gives (T−m)/sqrt(m) converging in law to |Z| for Z standard normal. So a uniform checkpoint has a typical remaining parallel time near m, even though starting from empty takes 2m−1.

These are named geodesic and finite-automaton results, not a Rule 30 center-column prediction or a prime-run result.
