# Sharp growth of simultaneous marked-carry budgets

This extends the [22-carry thresholds](https://github.com/eliottcassidy2000/math/blob/dbc0f70523fe52ba0d73e6eebee797564bf2d2b4/research/hadamard-marked-tower-22-live-carry-optima.md) beyond a finite table. For fixed h≥2, let M_h(k) be the minimum number of leaves supporting k vertex-disjoint named witnesses of length h, divided by 2^(h−1). The same notation h=∞ means that the infinite rays must be disjoint, with the same normalized costs. Then
```
M_h(k) ~ [ρ/(ρ+1)] [(ρ+1)D_h]^(-1/ρ) k^(1+1/ρ),
D_h = [1/(-ζ'(ρ))] ∫_(2)^∞ g_h(u) du/u^(ρ+1),
ζ(ρ)=2, ρ>1.
```
The exponent is about 1.58. The continuous piecewise-linear-in-1/u function g_h comes from the existing tree recursion, is zero below 2 and between zero and one elsewhere. The constants are strictly positive. They converge as h→∞ to the corresponding infinite-ray constant, with error O(2^(−ρh)) in D_h.

## Local root bonus and global summation

A source type of product w with starting arity r costs rw in normalized units. At price t give a witness reward 1−rw/t. Drop witnesses with nonpositive reward; this is legal because a subset of disjoint paths is disjoint. Write F_h(t) for maximum total reward in the tree rooted at product 1. Only sources with w<t/2 and arcs with rw<t can participate. If no witness starts at the root, the child subtrees optimize independently, with optimum Σ_(r≥2) F_h(t/r): a source below the root can only descend. Define g_h(t) as the difference to the unrestricted optimum. This bonus lies in [0,1]: remove the root's witness from a maximizing family and the rest is feasible without it. It equals 1−2/t on (2,4), when no other source can score positively. On compact t-intervals only finitely many lists and rewards appear, so the optimum, and the bonus, are continuous and piecewise-linear in 1/t.

Iterating the recursion gives the exact formula F_h(t)=Σ_w f(w)g_h(t/w), where f(w) counts all ordered lists of factors ≥2 of product w, including the empty list. With the [ordered-factorization asymptotic](https://renyi.hu/~p_erdos/1941-03.pdf), Σ_(w≤x)f(w)~x^ρ/[-ρζ'(ρ)], the weighted Riemann sum on ε≤w/t≤1/2 tends, after division by t^ρ, to the integral against y^(ρ−1)dy/[-ζ'(ρ)]. The discarded lower tail is O(ε^ρ), by g_h≤1 and the same summatory bound. Substituting u=1/y gives F_h(t)~D_h t^ρ.

Two witness rays can conflict only when one source lies on the other; for t<2^h every eligible source has depth ≤h−2. Thus g_h agrees with g_∞ there, giving the stated error on the constants by integrating the tail. The Riemann limit is also uniform across h: on each compact u window the g_h are a finite collection of functions, since beyond its depth cap they agree identically with g_∞. Both the integral and summation tails are uniformly small. In particular one may let h grow with k.

## Recovering an exact count, not only a relaxed optimum

Let G_h(t)=tF_h(t)=max_k (tk−M_h(k)). It is convex, with G_h(t)~D_h t^(ρ+1). Any optimizing count k_t is a subgradient; squeezing it by the two secants at (1±ε)t, and then letting ε→0, gives k_t~(ρ+1)D_h t^ρ. The optimizing cost is therefore tk_t−G_h(t)~ρD_h t^(ρ+1). For desired k take t_0=(k/[(ρ+1)D_h])^(1/ρ). The lower bound M_h(k)≥t_0 k−G_h(t_0) gives the claimed constant. For the upper bound use any optimizer at (1+δ)t_0, where it eventually contains ≥k witnesses; discard surplus witnesses to reach exactly k without increasing cost. Send δ to zero. The lower bound for D_h from (2,4) is uniform in h, so the same secant and deletion argument works when h grows.

This concerns simultaneous live witnesses, not an upper bound on the ultimate height of their surrounding tower. It uses the same ordered-factor-list entropy as the dyadic-band census, but the exponent here reflects the prices of distinct named sources rather than the entropy of the leftover padding.
