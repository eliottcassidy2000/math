# Exact wild budget with one fewer Frobenius generator

This extends Euler's rank-six two-generator result to every odd p and e=pm with m≥2, in O=Z_p[π], π^e=up, u a unit. The prescribed first generator reduces to π^p. The largest order with that residue image is A=Z_p[π^p]+pO. Among charts with a marked lift and p−2 further generators, the sharp index valuation is

`e−m + m − 1_{p∤m} = e − 1_{p∤m}`.

In particular, when p|m, changing the lift cannot save a digit at this presentation size.

## Lower bound, including more general generator counts

Let y=π^p+p a be the marked lift and subtract polynomials in y from each of the d−1 other generators so that they lie in pO. Work modulo p². Products of two hidden generators vanish. Reduce powers of y using H=y^m−up, which lies in pO. Then H/p mod p is m t^{e−p}a(t); this is killed by t^p and vanishes entirely if p|m. Thus the first digit in pO/p²O of the order spans at most:
- m directions from p times the visible powers;
- m(d−1) directions from the visible powers times one hidden generator;
- one direction from H if p∤m, none otherwise.

Indeed, the only remaining candidates modulo p² are constants times y^i, 0≤i<m, and these are independent mod p, so any combination of them in pO already has coefficients divisible by p. The first-digit deficiency in pO/p²O is at least e−md−1_{p∤m}, giving at least that many extra digits beyond the unavoidable e−m base cost. Apply d=p−1.

## Sharp generators

Use z_j=pπ^j, 1≤j≤p−2. If p∤m, set y=π^p+pπ^{p−1}; otherwise set y=π^p. The normalized columns y^i and z_j y^i, 0≤i<m, fill every residue rail except exponents p−1 mod p at cost zero or one. On the omitted rail use z_1 z_{p−2} y^i, with cost two. When p∤m the top omitted slot e−1 already arrives for cost one using H (its normalized image mod p is m t^{e−1}), so omit the top cost-two column. Divided columns give the full monomial basis of F_p[t]/t^e, which proves equality and the Smith list: m zeros, e−m−m+1_{p∤m} ones, and m−1_{p∤m} twos.

For the unrestricted order A, the displayed first-digit bound also proves that p−1 generators including a marked lift cannot suffice: m−1_{p∤m}>0. The p generators π^p, pπ,…,pπ^{p−1} attain A.
