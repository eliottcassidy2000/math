# A joint prime sieve for whole fixed-depth divisibility blocks

[Weil's one-entry estimate](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704153684786978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) uses the direction that adds the same amount to every top gap. For a block of row heights that direction still survives, but so does **one independent exact equation per marked height**, including when the input cones overlap.

Fix d≥1 and r≥1. At depth d, count starts of r consecutive row entries whose whole input prime window is in I=(x,x+H], X≤x≤2X, X^ε≤H≤X. At designated positions prescribe that z entries are literal zero, and that p=r−z entries are *positive* multiples of specified m_i≥2. Then the count is
```
≪_(d,r,ε) (H/log X) · ((log X)^z ∏ m_i)^(-1/(d+p+1)).
```
The moduli can vary jointly and need not be coprime. In particular r consecutive positive multiples of m have bound (H/log X)·m^(-r/(d+r+1)), and r consecutive literal zeros have bound (H/log X)·(log X)^(-r/(d+1)). These are counts of starts on actual primes, with no maximum-gap hypothesis.

## The moving-window triangular pivot

There are D=d+r top half-gaps and D+1 primes in a full block. Cut at gap cap B=ceil(L log X), L≥1. At most H/(2B) individual gaps are too large; each can spoil at most D block starts. This gives the loss (H/log X)/L.

Fix an actual signed comparison pattern and replace consecutiveness by arbitrary prime realizations for the upper bound. At row position j, the apex linear form is supported on g_j,…,g_(j+d), has coefficient sum zero, and has coefficient ±1 on the newest gap g_(j+d), by its unique outer path. Write g_i=u+v_i, with v₀=0. All r output forms are independent of u. Fix the first d−1 shape coordinates v₁,…,v_(d−1). If the exact output heights are specified, solve the r equations in order for v_d,…,v_(d+r−1), with one unit pivot at each stage. No choices and no modulus inversions remain. This does not assume that different chambers or neighboring output signs are independent.

All positive heights are ≤B since each fold is a difference of nonnegative entries bounded by B. Therefore the possibilities for the prescribed positive values have product at most ∏(B/m_i), with *no* additive rounding term. For zeros there is one possible value. We have O_(d,r)(B^(d−1+p)/∏m_i) possible shapes across all the finitely many signed charts. This is the source of the improved exponent.

## Average the joint sieve along the preserved direction

For each shape use the same fixed-cardinality upper-bound sieve as in Weil's linked proof, now with D+1 prime labels. Consecutiveness is not used in the sieve itself. A prime-pair difference is affine in u with nonzero slope, since it is twice a sum of a nonempty consecutive window of half-gaps. As u varies it takes distinct positive integer values ≤2DB. The fixed moment sum over such values is O_(d,r)(B) for the divisor-product weight in Weil's proof. Hölder over the finitely many prime pairs therefore sums the entire singular-factor bound over the u direction at cost O_(d,r)(B), not a worst-case factor per shape. On each bounded-gap slice the resulting upper bound, before the large-gap charge, is
```
≪_(d,r,ε) (H/(log X)^(d+r+1)) · B^(d+p) / ∏m_i.
```
In (H/log X) units the two terms are L^(-1) and L^(d+p)/((log X)^z∏m_i). Balancing them proves the statement. The constants depend on d and r. It does not show vanishing density for a fixed small modulus as X grows, nor exclude long runs in a moving-depth collar.

The three archive routes used here: the [prime-translation kernel](https://github.com/eliottcassidy2000/math/blob/48a2257e94695f1ddd7a77233cb2e08f33a0c51f/research/weil_gilbreath_actual_prime_tail_sharp_translation_overlap_20261214.md) suggests keeping the sieve direction distinct from the data constraints; the [full-cone Pascal error budget](https://github.com/eliottcassidy2000/math/blob/f9b6c2f210a475778b38b3d7c73fe907d357d775/research/gilbreath_full_cone_pascal_transport_straddle_and_cancellation_20261214.md) warns about cancellation inside a cone but keeps a unique outer path; the [polynomial packet larger sieve](https://github.com/eliottcassidy2000/math/blob/d8d5fb5981479f1df2021e646e9d41d9f70901b0/research/heraclitus_polynomial_prime_packet_larger_sieve_start_bound_20261214.md) separates local signed feasibility from a count of actual prime starts. No independent-clock heuristic is used.

A variant fires at any r distinct marked locations in an observed fixed-width block of q≥r outputs: leave the q−r unpivoted variables free and replace d+p+1 by d+q−z+1. Consecutive marks make all the available newest-variable pivots pay.
