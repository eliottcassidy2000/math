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
