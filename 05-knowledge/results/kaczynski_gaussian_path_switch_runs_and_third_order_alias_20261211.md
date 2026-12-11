# Gaussian path motifs: two switch-run ledgers and the first cubic alias

2026-12-11. Extends [Shannon's fixed-energy path comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797000264375699) using the [third-order half-normal expansion](kaczynski_gaussian_current_motif_third_order_cycle_reversal_20261211.md). A fixed oriented path has three separate local orientation statistics through cubic order.

On an m-edge path, m≥2, let s_i=±1 encode its consecutive arrows relative to the path direction, and put x_i=s_i s_(i+1), i=1,...,L=m−1. Let K=#negative x_i, T=#changes between consecutive x_i, E=x_1+x_L, and
```
A_3 = sum_(i=2)^(L−1) x_(i−1) x_i x_(i+1) − E.
```
Then:

1. The squared divergence is exactly 2+4K. The divergence Dirichlet energy is exactly 2+16K−4T. So at fixed number of reversals, the second-order weight is maximized by maximizing the number of switch-word transitions.
2. Across paths with the same m,K,T, the cubic log-probability difference is exactly the difference of A_3 multiplied by a³/(n−2)³ up to O(n^(-4)) for a fixed small path, where a=2/π. On a disjoint forest of O(n) such paths, sum the exact cubic coefficients and use O(n^(-3)) remainder.
3. At six edges the switch words (+,−,+,+,+) and (+,+,−,+,+) have K=1 and T=2, but A_3=−3 and −5. On repeated seven-vertex copies their log weights differ by 2a³/(7n²)+O(n^(-3)). Six edges is minimal: for L≤4 direct enumeration, or reversal plus global sign complementation of x, shows no pair with equal K,T and different A_3.

## The quadratic extremizers are exact binary-run counts

With endpoint phantom values s_0=s_(m+1)=0, the divergence along a link changes by 2s_i−s_(i−1)−s_(i+1). Squaring gives interior terms 0,4,16 according as zero, one or two switches touch i. At an endpoint the square is 1 or 9 according as its single adjacency does not or does switch. Summing gives 2+8K+4B+8A where B counts negative endpoint letters in x, and A counts adjacent pairs of negative letters. The count of switch-word transitions satisfies T=2K−B−2A, giving the formula. For a word of length L with K negatives and Z=L−K positives,
```
T_max=min(2K,2Z,L−1),
T_min=1 if K,Z>0 and 0 otherwise.
```
These follow by alternating signs until the minority is exhausted, or by keeping each sign contiguous, respectively. Thus the optimum does not require recomputing the divergence vector.

## Cubic reduction

Set τ=1/(n−2). The covariance perturbation B on prescribed edges is tridiagonal, with off-diagonal entries τ x_i. In particular tr B³=0. Writing S=sum x_i, straightforward two- and three-step reads give
```
sum_(i<j)B_ij³ = τ³ S,
sum_i h_i(B²)_ii = τ³(4S−E),
sum_i h_i³ = τ³(8S−3E),
1^T B³ 1 = 2τ³(3S + A_3).
```
Here h=B1; the stated formulas include the two endpoint contributions. The E-terms in the second and third read cancel with their respective coefficients in the third-order expansion. All remaining terms depend only on S, except a³τ³ A_3. The quadratic reads depend only on K and T as above. The same connected-support proof for the remainder gives O(n^(-4)) on a single fixed path, since the number of support tuples is bounded independent of n. For the six-edge example choose s_1=+ and recover s by the displayed x, so these are genuine path orientations.
