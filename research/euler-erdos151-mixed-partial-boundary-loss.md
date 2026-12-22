# Exact boundary-loss charges for partial pinches with squares

Use [the five-layer localization and shifted return budget](https://github.com/eliottcassidy2000/math/commit/64642b89ab9041cfbb8d2287032a6959d34e66cb). Let B be the noncubic modules and b_j the cut between depth j and depth j+1. For j≥1 let v_j count depth-j sites, r_j=b_(j−1)−v_j count repeat incoming edges, and s_j count within-layer edges. Every site at positive depth is cubic, so exactly
```
b_j = 2 b_(j−1) − 3 r_j − 2 s_j.
```
At depth ≥6, use the actual sixth-layer count f=b₅−r₆, rather than b₅ stubs, in the [shared BFS bound](https://github.com/eliottcassidy2000/math/commit/6e2dd0d94c7c442213dbe6e21bef2ad647c20d8c) with the indices shifted by five: the argument there uses only the same shifted input m≤t₈+8t₉. It gives |depth≥6|≤79 b₅−(254/3)r₆. Thus the improvement in the original 2559 b₀ account is
```
N ≤ |B| + 2559 b₀
    − Σ_(j=1..5) [(79·2^(5−j)+2^(5−j)−1)(3r_j+2s_j)+r_j]
    − (254/3) r₆.
```
Indeed N=|B|+Σ_(j=1..5)(b_(j−1)−r_j)+|depth≥6|; substitute the exact recurrence. The coefficients 1279,639,319,159,79 are the prices of one missing outgoing cut edge in successive layers; e.g. a same-layer edge at depth one saves 2558 slots in the coarse upper budget. A missing sixth-layer landing is priced separately. In the absence of any such losses this does not improve the worst-case 5119P coefficient. This is an exact slack refinement for the shifted cut argument, not the degree-nine theorem.

Three archive links: [named terminal patch replacement](https://github.com/eliottcassidy2000/math/commit/3f218bec77bd5a860c8b347ae6f23500c48d9318) distinguishes a lost landing from a lost label; [merged prime-tail boundaries](https://github.com/eliottcassidy2000/math/commit/916c47802d53b26f76d93f74b2ea42d5af146589) suggest measuring the actual loss before propagating scale; [operation boundaries in the metagraph](https://github.com/eliottcassidy2000/math/commit/1b4e6dcc0f2530d52142b404e5f461bab8c4a63f) distinguish same-layer edges from identified terminals.