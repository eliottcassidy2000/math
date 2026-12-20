# Sharp logarithmic variance for partial Fermat square-test windows

The [two-rung kernel](https://github.com/eliottcassidy2000/math/blob/ad2159659151cf8c5de4d7f661a7f74eae35f1a8/research/heraclitus-fermat-higher-valuation-two-rung-correlation-kernel.md) gives strongly correlated individual tests. In a *consecutive window of rungs on one matching phase*, there is nevertheless exact cancellation: the variance of the number of passes is O_p(log(N+1)), and is Ω_p(log N) on an explicit subsequence. Power-of-p windows have bounded variance. This is a local Haar square-test model, not a proof that later Fermat numbers are composite.

Use the previous notation: e=ord_p(2) is a power of 2 at least 8, h=v_p(2^e−1), j=c+et and B_t=(A_j−M_c)/p^h. Test whether Y−B_t is square, with Y Haar on Z_p. Put μ=p/[2(p+1)] and θ_k=μ for k even, 1/[2(p+1)] for k odd. Let χ be the quadratic character mod p, including χ(0)=0. Set
```
C(r)=2 Σ_(l=1)^(r−1) (r−l) χ(l)
V_odd(r) = μ² r(p−r)/p²
V_even(r)= μ² r(p−r)/p² + r(p−r)/(4p) − μ C(r)/p .
```
Here V_k denotes the appropriate parity. Choose K with N≤p^K. For k<K put q_k=floor(N/p^k), f_k=(N mod p^k)/p^k. The *exact* variance is
```
Σ_(0≤k<K) [(1−f_k) V_k(q_k mod p) + f_k V_k((q_k+1) mod p)]
 + (N/p^K) θ_K(1−θ_K).
```
It is independent of the window's starting t. For N=p^K only the last term survives. Conversely for N=(p^K−1)/2, its first K digits are all (p−1)/2. At each odd k<K both allowed remainders give the same contribution μ²(p²−1)/(4p²). Hence the log bound is of correct order for every test prime.

## One-digit proof

Write g=2^e=1+p^h u with u a unit. For every integer m,
```
B_(t+m p^k) − B_t ≡ m p^k 2^c u² mod p^(k+1).
```
For valid nonnegative rung indices this follows by two binomial expansions, first g^(mp^k) and then g^[2^j(g^(mp^k)−1)]; for negative m in a valid pair use the inverse unit or reverse the difference. In particular t→B_t permutes residues at every depth, is affine on the next digit inside a depth-k cylinder, and the slope is square: p≡1 mod 8 because e≥8, so χ(2)=1. A Haar cylinder mod p^k therefore holds q_k or q_k+1 indices with probabilities 1−f_k,f_k. Among its p children, their counts are a common integer plus one on an affine interval E of r excess digits; the slope is a square and r is the parent count mod p. The intercept, and hence the start of the window, has no effect on any of the ensuing variances.

Expose the Haar digits one at a time. The conditional expected pass count is a martingale. On an odd depth k, only an unresolved child can contribute a future pass; its probability is μ, so the next conditional expectation has centered fluctuation μ(1_E−r/p). On an even depth the already settled contribution from the new digit b is the count of E on its square side, while the unresolved child contributes its count times θ_(k+1). After centering this is χ_E(b)/2−μ(1_E(b)−r/p), where χ_E(b)=Σ_(a∈E)χ(b−a). The common integer part cancels in both expressions. The identities Σ_b χ_E(b)=0 and Σ_b χ_E(b)^2=r(p−r) are the additive quadratic correlation; the cross sum Σ_(b∈E)χ_E(b)=C(r) is the oriented interval-difference count. This gives precisely V_k. Orthogonality of the martingale increments sums the one-digit variances. At depth K, no cylinder contains two unresolved tests; the remaining conditional variance is the stated Bernoulli tail. Every V_k is bounded for fixed p and only K=ceil(log_p N) terms are needed.

**Replay.** 42 exact comparisons used p=17,257; phases 0,1,e−1; window lengths 1,2,3,8,17,34,65; digit cuts K=3,2 respectively. Generate B_t modulo p^K by modular exponentiation at p^(2h+K), read resolved tests directly for each Y mod p^K, and add θ_K for each unresolved one. Compare the variance of this conditional expected count (omitting the final tail term on both sides). Multiplying by [2(p+1)]²p²p^(2K) makes both sides integers. The comparison is to full residue enumeration, not a sum of the previously derived pair kernel.
