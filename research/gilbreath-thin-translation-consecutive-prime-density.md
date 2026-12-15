# Thin translations sharpen the consecutive-prime tent sieve

[Littlewood's rank sieve](https://github.com/eliottcassidy2000/math/blob/466ce6cce955bfe9b8adc23f3ed46ee48e240c69/research/gilbreath_tie_chamber_rank_sieve_and_sharp_tent_density.md) bounds all two-parameter tents. Here the two parameters have different ranges. Fix a finite dictionary of nonnegative integral shapes z of length n and positive sum. Among consecutive-prime packets ending by X, count those with half-gaps h_i=m+s z_i for positive integers m,s and m≤C(1+s)^β, 0≤β≤1. The count is
```
O_{dictionary,C,β}(X/(log X)^((n+1)/(2+β))).
```
At bounded additive excess over the admissible optimum this gives exponents 7 and 9 for sharp-width mod-five and mod-seven tents, instead of 14/3 and 6 without a span-optimality restriction. For excess O((1+s)^β) the interpolated exponent applies. None of these bounds asserts any occurrences.

## Rectangular singular-series estimate

Let B_i be the sum of the first i coordinates of z and put P_i=2im+2B_i s, i=0,...,n. The offsets are distinct. For 1≤m≤M, 1≤s≤H and 1≤M≤H, their singular series sums to O_z(MH), even when M is bounded.

For a prime q>2(n+1) with no coincident offsets, the normalized local factor is at most one by Bernoulli's inequality; otherwise it is at most (1−1/q)^(-(n+1)). Small factors are bounded by a constant. With f(u)=u/φ(u), we thus have S(P)≤C_n ∏_(i<j) f(P_j−P_i)^(n+1). Every fixed positive moment of f has bounded average over initial intervals: expand f(u)^A=Σ_(d|u)g_A(d), with g_A squarefree-supported and g_A(q)=(1−1/q)^(-A)−1=O_A(1/q). The series Σ_d g_A(d)/d converges by its Euler product.

Apply Hölder across pairs. Each difference is c m+d s with fixed c>0,d≥0. If d=0, use the initial interval through cM for the m average and multiply by H. If d>0, hold m fixed: the H arguments are distinct positive integers at most (c+d)H, so the whole initial-interval moment bound gives O(H) uniformly in m. In both cases a pair moment costs O(MH). This does not assume independence of pair collisions or nonparallel coefficient directions.

## Sieve and long-span tail

For span at most Y, positivity and sum(z)>0 imply s=O(Y) and m=O(Y^β). Use the rectangle bound and [Chojecki, Lemma 2](https://www.ulam.ai/research/erdos852.pdf), the uniform Selberg tuple sieve, to get O(Y^(1+β)(1+X/(log X)^(n+1))) short packets. The sum of spans of all consecutive n-gap windows is at most nX because each prime gap is counted at most n times. Thus O(X/Y) packets are long. Set Y=(log X)^((n+1)/(2+β)).

The [mod-five](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) and [mod-seven](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) admissible optima have bounded periodic shifts along their eventual slopes. At each sufficiently large fixed s, every admissible competitor has shape sum at least the winning slope coefficient divided by two. Consequently within O((1+s)^β) excess the shift m is O((1+s)^β); finitely many small scales are harmless. This does not address occurrence, or the [nonconsecutive prime tuple construction](https://github.com/eliottcassidy2000/math/blob/8e58c860a82ce46e1d45e23d9454e1eb3960fcba/research/gilbreath_sharp_width_prime_tuples_near_eventual_span_20261215.md).
