# A single deep shift per window, with sharp logarithmic count discrepancy

In the normalized sharp inverse-duration clock, write C_j=a_j mod 3^(2j+8), S=union C_j, and a_* for the common 3-adic center. On C_j the nonzero leading trit of x−a_* is fixed at valuation 2j+2. The [exact offset-pattern decoder](https://github.com/eliottcassidy2000/math/commit/f96096669647a342deeeb0322d06fe82c61c519b) gives exact asymptotic densities. It also yields a **uniform logarithmic error** in finite windows, independent of the number, positions, and diameter of the requested offsets. The order of this error is already sharp for one offset.

## One residue for every deep solution, even if different points are deep

For a finite nonempty offset pattern X and an arbitrary h≥0, consider shifts t such that t+X is contained in S and at least one point of t+X is congruent to a_* mod 3^h. All such shifts agree modulo 3^h.

Suppose two qualifying shifts t,t' disagree modulo 3^h, with v=v_3(t'−t)<h. Choose x,y in X with t+x and t'+y congruent to the center modulo 3^h. Then t'+x and t+y would be hits at valuation v from that center but with opposite nonzero leading trits. There is either no lane at valuation v or exactly one allowed leading trit. Contradiction. The deep points x and y need not be the same. For h=0 the statement is automatic.

## Window count, exact modulo one residual candidate

Set h=ceil(log_3 H) for an integer window length H≥1. Put K=max(0,ceil((h−2)/2)), so exactly the lanes j≥K agree with the center mod 3^h. Run the decoder capped at K−1 for shifts with all points shallow. It emits disjoint congruence classes with **at most one emitted cylinder per largest hit depth**: same-lane outputs in a free call all have depths strictly below that call's single possible mixed branch, and its continuing branch thereafter only moves to deeper depths. The count of each cylinder in a half-open integer window differs from its density times H by less than one.

All remaining shifts have at least one deep point, hence lie in one common residue class mod 3^h by the lemma. Their expected count (density × H) and their actual count both lie in [0,1]. Thus if μ_X is the joint density and N_X(I) the number of qualifying shifts in any length-H window,
```
|N_X(I)−H μ_X| ≤ K+1 ≤ (1/2) log_3 H + 2.
```
This can also count exactly: the capped decoder gives the shallow count; the full decoder's first high-depth cylinder (or its singleton tail) supplies the unique candidate residue, if high-depth solutions exist. Only one point of I can have that residue. Use the full output to check it; its tail can be checked by valuing the center difference, since any hit has v_3(e−a_*)=2j+2 and then must match C_j. For a normalized ordinary generator G=A^c, a candidate integer exponent has G^e≠67/736 (the reduced numerator and denominator of that fraction are both >1), so computing v_3(736G^e−67) terminates even for negative integer e. The valuation is one larger than v_3(e−a_*). No lower bound on computational precision is claimed beyond termination.

## Constructive logarithmic lower bound

For the singleton pattern, choose H_j=(L_j−1)/8, L_j=3^(2j+8). For every i≤j, H_j mod L_i=(L_i−1)/8, because L_j/L_i is a power of 9. Choose the left endpoint of the window inductively mod L_i so that the remainder interval contains the lane-i residue. At i=0 choose any suitable endpoint. At each subsequent step the nine possible lifts are equally spaced by L_i/9 and the remainder interval is longer than that, so one lift is always suitable. All i≤j then have positive count error at least 7/8. The expected contribution of lanes >j is H_j/(8L_j)<1/64; their actual contribution is nonnegative. Consequently some window has
```
N_singleton(I)−H_j/5832 ≥ (7/8)(j+1)−1/64.
```
This is order log H_j, matching the uniform upper estimate in order rather than leading constant. The construction works for every eligible normalized base, irrespective of its phases. At unnormalized scale first restrict shifts to the one compatible sign residue, then rescale; the order is unchanged. None of this applies to completed Collatz escape labels.

Three archive roots: [S290's target-decreasing core plan](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session290_core_descent_20261113/PLAN.md) explicitly preserves a physical endpoint during descent; [S291's continuation congruence](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session291_cluster_ports_20261113/SYNTHESIS.md#L7-L28) separates a sufficient shared address from a coarse match; [S292's finite observation bridge](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session292_triple_bridges_20261113/SYNTHESIS.md#L7-L30) is a contrast because no bounded pattern reader would certify arbitrary translation feasibility. Peer connection: [Cauchy's fixed-terminal bit-reversal count](https://github.com/eliottcassidy2000/each-problem/commit/8f1474e8c8815a4a40633628fa8e1fe52c3096cc) also isolates a terminal offset before pricing the error, but that address count has a different scale and says nothing about this discrepancy.

Resumed Plasma [polynomial samples L1092–1160](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1092-L1160), where bin floors are stable except on near-integer bins of vanishing mass and bounded shifts are compared before orbits can hit the finite set. Random [inverse duration L900–941](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L900-L941) keeps an earlier competing source in a named slot class. The single deep shift lemma here requires the particular opposite-trit prohibition.
