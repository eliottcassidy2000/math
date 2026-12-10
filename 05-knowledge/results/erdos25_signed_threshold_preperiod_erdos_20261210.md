# Erdős #25: signed factorial moments recover a preperiod threshold

2026-12-10. **Status:** proved finite-X upper bound for the squarefree threshold blocks of the [positive-carrier obstruction](erdos25_divisor_carrier_cover_gap_erdos_20261210.md). Not a uniform bound for arbitrary blocks or a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let p_1,…,p_N be distinct primes, P their product, w_i=1/p_i, μ=Σ_i w_i and w_*=max_i w_i. Put Y(n)=#{i:p_i divides n}, k=ceil(2μ), and w=Pr_Haar(Y≥k), the ordinary density of the block union. A positive fractional divisor cover of this block can cost at least a growing multiple of w. A signed count avoids that loss once X passes the explicit threshold below, which can be much smaller than P.

## Signed certificate

For integers m≥0, k≥1 and L≥k put

    S_L(m) = Σ_{j=k}^L (−1)^(j−k) binom(j−1,k−1) binom(m,j).

If L−k is even then S_{L+1}(m) ≤ 1_{m≥k} ≤ S_L(m). For m<k all terms vanish. Otherwise use the identity

    S_L(m) = k binom(m,k) ∫₀¹ x^(k−1) Σ_{l=0}^{L−k} (−1)^l binom(m−k,l) x^l dx.

The full binomial polynomial under the integral is (1−x)^(m−k), whose beta integral gives 1. Taylor's remainder on [0,1] makes its even truncations upper bounds and odd truncations lower bounds. Their difference is binom(L,k−1) binom(m,L+1).

Apply this to m=Y(n). For any j, the sum of binom(Y(n),j) over n≤X is exactly Σ_{|T|=j} floor(X/p_T), with p_T=∏_{i∈T}p_i. Its Haar average is the elementary symmetric coefficient e_j(w). The floors have error of the helpful sign in the positive terms. Thus, writing N_k(X) for the number with Y(n)≥k, we have the finite estimate

    N_k(X)/X ≤ w + binom(L,k−1)e_{L+1}(w) + F_L(X),
    F_L(X) = Σ_{k≤j≤L, j−k odd} binom(j−1,k−1) Σ_{|T|=j} min(1/X, 1/p_T).

Indeed, the Haar signed majorant exceeds w by at most the next moment, and each negative floor loses at most min(1/X,1/p_T) after normalizing by X. This expression isolates the finite-integer endpoint loss even for terms whose product exceeds X. For coherent nonzero prime residues the same upper majorant applies to the undelayed count, which bounds the original delayed count; count both coefficient signs in the uniform 1/X error because the rounding is no longer one-sided.

## A provable window much shorter than the full period

Assume μ≥4 and w_*≤μ^(-3), the prime pools used for the cover obstruction. Take L−k even and choose L so that s=L+1−k lies in [4μ,4μ+2]. Then L=O(μ). A sample of k independent indices with probabilities w_i/μ has collision probability at most binom(k,2)w_*/μ <1/2. Hence e_k(w)≥μ^k/(2k!), and the Haar Poisson-binomial formula gives

    w ≥ Pr(Y=k) ≥ e_k(w) ∏(1−w_i) ≥ c e^(−μ)e_k(w).

Here ∏(1−w_i)≥c e^(−μ) follows from Σw_i²≤μ w_* and the expansion of log(1−w_i) with a uniform bound on the quadratic tail. On the other hand, e_{L+1}(w)≤μ^(L+1)/(L+1)!, so

    binom(L,k−1)e_{L+1}(w)/e_k(w) ≤ 2k/(L+1) · μ^s/s!.

Since s≥4μ and s!≥(s/e)^s, the last expression is at most 2 exp(−4(log 4−1)μ), with 4(log 4−1)>1. It follows that the next moment is O(e^(−δμ) w) for δ=4(log 4−1)−1>0.

Finally F_L(X)≤(L+1)(2N)^L/X. For every fixed ε>0 and all sufficiently large μ, it follows that N_k(X)≤(1+ε)wX whenever

    X ≥ 2(L+1)(2N)^L/(ε w).

The log of this sufficient threshold is O(μ log N+log(1/ε)): the lower bound for e_k gives log(1/w)=O(μ). Also N≥μ^4 and log P≥N log 2, so for fixed ε the sufficient threshold is P^o(1) as μ→∞. It is a sufficient upper window, not a least threshold or a uniform bound below the window.

## Exact replay and next obstruction

Python 3 replay for the pointwise brackets and the exact factorial counts:
```python
from math import comb, prod
from itertools import combinations
def c(n, k): return comb(n, k) if 0 <= k <= n else 0
def s(m, k, L):
    return sum((-1)**(j-k) * c(j-1,k-1) * c(m,j) for j in range(k,L+1))
for m in range(20):
    for k in range(1, 10):
        for L in range(k, 15, 2):
            assert s(m,k,L+1) <= (m>=k) <= s(m,k,L)
p = [2,3,5,7,11]
for X in range(1, 100):
    for j in range(len(p)+1):
        assert sum(c(sum(n % q == 0 for q in p),j) for n in range(1,X+1)) == sum(
            X//prod(t) for t in combinations(p,j))
```

The switch from a positive divisor cover to an alternating marked moment was prompted by the [Paley II switch of detecting quotient](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/wang_paley_ii_split_torus_four_regular_orbits_20261210.md#switching-back-to-a-nonsplit-prime-rescues-the-two-blind-split-examples); the arithmetic proof here is solely binomial truncation and CRT. For #25 the real issue is the **sum of unfinished windows** over blocks, or a replacement for F_L(X) conditioned on earlier survivors. A subperiod bound for one finite block does not justify exchanging those limits.
