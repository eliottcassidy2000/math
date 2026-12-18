# One nested deadline strategy attains the sharp asymptotic ratio

The [universal entropy lower bound](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) gives the infimum 3/[8(log 2)^3]. A fixed nonlattice split approaches but cannot attain it. **A single deterministic strategy does attain it:** split the longest current log gap (ties leftmost). At depth k of the binary split tree use proportions
```
p_k = 1/2 + 1/(4 sqrt(k)),    q_k = 1 − p_k,    k=1,2,...
```
The ratio of its capacity deficit to that of the unrestricted n-gap optimum actually converges to 3/[8(log 2)^3]. No equal-spacing assumption is made on the intermediate budgets. The cuts tend to bisection, but accumulated phase diffusion removes the dyadic oscillation.

## Random path is a proof tool, not a randomized insertion rule

Normalize the log interval length to one. A uniform sampled point sees independent left/right choices of probabilities p_k,q_k along its split-tree path, since proportions at each generation are common to all nodes. Write H=log 2 and S_m for the log reciprocal length of its depth-m interval. Its independent increments X_k take values −log p_k, −log q_k with probabilities p_k,q_k. Uniformly in k:
```
|X_k−H| = O(k^−1/2),
E X_k = H + O(k^−1),        Var X_k = O(k^−1).
```
The expectation is the binary entropy, so its first derivative at p=1/2 vanishes.

The phase S_m modulo H tends to uniform on the circle. For any fixed nonzero integer j set ω=2πj/H. The squared modulus of the k-th characteristic factor is
```
|E exp(iω X_k)|² = 1−4p_kq_k sin²((ω/2) log(q_k/p_k)).
```
For all sufficiently large k this is ≤1−c_j/k, with c_j>0. Independence makes every nonconstant circle Fourier coefficient tend to zero. The divergence of the sum of squares of the small split biases is essential: it keeps mixing the phase even though each individual split approaches the midpoint.

## The crossing is close enough to a fixed index

For a threshold t let τ(t)=min{m:S_m≥t} and U_t=S_τ−t. Put n=floor(t/H) and K=ceil((log(n+2))²). Chebyshev at n−K and n+K, using the O(log n) mean correction and variance, gives Pr(|τ−n|>K)→0. On the complementary event,
```
S_τ−S_n−(τ−n)H = O(K/sqrt(n)) = o(1).
```
Consequently U_t modulo H tends to uniform, since S_n modulo H tends to uniform and translating by −t does not change the vanishing of its nonconstant Fourier coefficients. Moreover 0≤U_t≤H+o(1) uniformly: the crossing index is at least a constant times t, since increments are uniformly bounded above, and the last increment differs from H by O(τ^−1/2). Thus U_t itself tends weakly to uniform on [0,H]. To see this last implication, any subsequential limit is supported on [0,H] and has uniform pushforward on the circle, so it assigns no atom to the identified endpoints and equals the uniform law.

## All insertion counts, including ties

Splitting every gap longer than exp(−t) gives a threshold partition with n_t leaves; the sampled path stops at τ(t). Each leaf of length l has sampling probability l. Therefore its count and cubic cost satisfy
```
n_t = exp(t) E exp(U_t),
c_t = sum l³ = exp(−2t) E exp(−2U_t).
```
It follows that n_t² c_t tends to `[(exp H−1)/H]²·[(1−exp(−2H))/(2H)] = 3/(8H³)`.

A longest-gap schedule can stop in the middle of a tie. Immediately before processing a tied length exp(−t), the total length of its tied leaves is Pr(U_t=0)=o(1), by the weak uniform limit. Processing any subset of those ties therefore adds o(exp t) leaves and changes the cubic cost by o(exp(−2t)); children are strictly shorter and do not join the same tie. Thus the limit holds at every n, not just at threshold boundaries. The largest gap goes to zero. The [exact log-gap capacity kernel](https://github.com/eliottcassidy2000/math/blob/715a226b885e5c0cc1bba0c38080e6bb817cf9cf/research/hardy-gilbreath-deadline-compression-exact-fixed-span-loss.md) has leading deficit proportional to cubic cost, uniformly as the maximum gap goes to zero, so the same limit applies to the capacity ratio.

The proof uses two distinct scales: the cumulative phase variance grows like log n, while the total deviation accumulated across the O(log² n) possible crossing offsets tends to zero. This provides an explicit attaining strategy for the continuum deadline model; it does not model the prime-gap process or preserve an externally imposed input prior.
