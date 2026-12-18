# Exact first cross rung for every balanced even shore size

For two labelled shores of equal even size s≥4, require that every cut meeting both shores oddly have size at least 2s−1. The exact minimum number of fixed pair reads is

    s² − s/2 + min { k≥1 : k(k+1)≥s }.

In particular **allowing more than s cross edges never improves the best minimum-cross budget**. This closes the unrestricted first rung above the [entire low band](https://github.com/eliottcassidy2000/math/blob/1ef7e14769d04dc2e81ca3121b6b1abf741d2e53/research/gilbreath-balanced-pair-xor-complete-low-band-and-cross-edge-jump.md), extending the [small-shore cases](https://github.com/eliottcassidy2000/math/blob/06b5c37b62c8f8ee9050f9363cbfc91324f79a31/research/weil-gilbreath-first-cross-rung-minimum-cross-and-sharp-small-shores.md) and the [previous four-case extension](https://github.com/eliottcassidy2000/math/blob/3fd6d72a85ed8b940e7f0dc8efd32ed7563bcb54/research/heraclitus-gilbreath-first-cross-rung-sharp-through-twenty.md). This is a fixed pair-read observation theorem, not a statement about actual prime gaps.

## Lower bound from mixed pairs alone

Write E=s²−s/2+k. For a vertex v let c_v be its cross degree, h_v its omitted within-shore degree, and δ_v=c_v−h_v, i.e. its total read degree minus s−1. For every mixed pair ab the cut constraint gives

    δ_a+δ_b ≥ 1+2 x_ab,     Σ_v δ_v=s+2k,

where x_ab is 1 on a cross edge and 0 otherwise. In particular k≥0. If k≥s/2, then k(k+1)≥s already. Otherwise the two shore minima sum to exactly one: they sum to at least one by the pair inequalities, and a sum of two would require total δ≥2s. Orient the shores so the minima on A and B are m≥1 and 1−m.

Subtract those respective minima. The nonnegative labels now have total 2k; on any cross edge the label sum is at least two. On A let a be the number of strictly positive labels, u the number of labels at least two, and L_A the sum of the labels at least two. Use b,v,L_B for B. A zero-labelled A vertex must have cross degree at least m and can only meet one of the v high vertices on B. Thus 1≤m≤v. We also have

    a≥u, b≥v, K:=u+v≤k, a+b+K≤2k,
    L_A+L_B≤2k−(a+b−K).

Let x count edges from zero-labelled A vertices to high B vertices, and y the reversed type. Every cross from a zero goes to a high vertex, so the total within-A omitted degree at zero-labelled A vertices is exactly x−m(s−a). The high A vertices have at least y crosses, and total δ equal to mu+L_A. Hence their omitted degree is at least y−mu−L_A. Its part incident to zero-labelled A vertices is at most x−m(s−a), and its part incident to positive-labelled A vertices is at most u(a−1), counting high-high incidences at both endpoints. Consequently

    y−x ≤ −m(s−a−u) + L_A + u(a−1).

Similarly x−y ≤ −(1−m)(s−b−v) + L_B + v(b−1). Add the two inequalities and substitute the label-sum bound. This gives the single integer inequality

    s ≤ 2k + a(m−1+u) + b(v−m) + mu +(1−m)v.       (*)

## Optimize the bound

For fixed a,b,u,v the right side is affine in m, so only m=1 and m=v need checking. Both give at most

    2k + (2k−K)(K−1) ≤ k(k+1),

the last inequality following since K≤k and (2k−K)(K−1) increases on the integer interval 1≤K≤k.

* **m=v**: the coefficient of b is zero. Use a≤2k−K−v; the bound reduces exactly to 2k+(2k−K)(K−1)−2v(v−1).
* **m=1**: the coefficients of a,b are u and v−1. If u≥v−1, take b as small as allowed, b=v, and allocate the remaining budget to a. The resulting expression is below 2k+(2k−K)(K−1) by (v−1)(2k−2v). If u<v−1, instead take a=u and allocate the rest to b. The result is 2k+(2k−K)(v−1)+u(u−v+2), no larger than the stated bound.

This proves the lower bound for arbitrary cross-edge counts.

## Attainment

The [minimum-cross construction and proof](https://github.com/eliottcassidy2000/math/blob/06b5c37b62c8f8ee9050f9363cbfc91324f79a31/research/weil-gilbreath-first-cross-rung-minimum-cross-and-sharp-small-shores.md#exactly-s-crosses) gives a bank with s crosses and E=s²−F(s), where

    F(s)=max_r min{binom(r,2),s/2−r}.

For the smallest k satisfying k(k+1)≥s, choose r=k in that formula. Then binom(k,2)≥s/2−k, so E≤s²−s/2+k. The new unrestricted lower bound gives equality. In this calculation the upper bound changes when the number of star centers changes; the proof of (*) explains why spending additional cross edges cannot jump that threshold.

## Equality at the natural breakpoints s=k(k+1)

At these sizes **every** optimal bank has exactly s crosses. Up to choosing the center shore it is the union of the two shore cliques with the center clique on k vertices removed, and k disjoint cross stars of size k+1 partitioning the opposite shore. In particular the number of labelled optimal banks is exactly

    2 binom(s,k) s! / ((k+1)!)^k,     k≥2.

For equality in the lower bound, K must equal k. The label budget then forces a=u, b=v, all positive labels exactly two, and no labels one. Inspecting the two endpoint optimizations in (*) now leaves only (u,v,m)=(0,k,1) or (k−1,1,1). (For the v-endpoint equality requires v=1; for the m=1 endpoint the losses shown above vanish only in these cases. The affine expression has no other maximizing m on those profiles.)

* If (u,v)=(0,k), every A vertex is zero-labelled and has δ=1. B's zero-labelled vertices have no cross neighbors at all and δ=0, so omit nothing. Each of the k B highs has δ=2, and their total internal omitted degree is at most k(k−1). The total cross count is therefore at most 2k+k(k−1)=s, and at least s because all A vertices need a cross. Equality forces all A vertices to be cross leaves, all B-high internal omissions to form the full clique, and each center to have exactly k+1 leaves.
* If (u,v)=(k−1,1), every zero-labelled A vertex has precisely the sole B high as its cross neighbor and omits nothing. The A highs have δ=3 and hence at most k+1 crosses each. Equality in the degree accounting requires the whole internal omission clique on the A highs. They then have k²−1 crosses in all. The B high has k²+1 zero-A neighbors, so it omits at least k²−1 edges within B. Each such omitted edge ends at a B zero, whose omitted degree equals its cross degree. All available cross incidences from A highs are therefore used by distinct B zeros, with none from an A high to the B high. Now take the cut consisting of one A high and **all** B zero-labelled vertices. Its two shore counts are 1 and s−1, both odd. The internal A contribution is s−k+1, the internal B contribution is k, and the cross contribution is k²−1−(k+1) (all other A-high stars), with no B-high star crossing. The cut size is 2s−2k−1, below 2s−1. Equivalently the mixed complementary-singleton cut kills this profile. Thus the second formal equality profile is infeasible.

Label the first case's center shore and choose its k centers, then give each its distinct labelled leaf set. This counts each optimum exactly once. The formula starts at 600 labelled banks for s=6. It is the unrestricted optimum count at these breakpoints, not just a count of distributed-star examples.
