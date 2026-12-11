# Erdős #49: power-saving exceptional square-root banks

2026-12-11. This joins Hadamard's disjoint lower-half bank for near-diagonal semiprimes to Euler's two-prime upper sieve by using one short-interval exceptional-set estimate. It concerns the exact prime-anchor problem, not a proof of prime maximality.

There is an absolute c>0 such that the near-diagonal band of [Hadamard's note](hadamard_erdos49_prime_anchor_gluing_semiprime_bank_20261211.md) obeys

    0 ≤ T_band(N)−π(N)−E(N) ≪ N^(3/4−c),

where E counts the prime squares with no blocker. Separately, in *any* prime-anchor path up to N, the total positive weight contributed by the edges between genuine prime anchors with right-left separation at most C√x (x the left anchor) is O_C(N^(1−c)). This does not bound edges of larger width, nor an edge to the final sentinel.

## Convert exceptional real starts to exceptional disjoint banks

Use [Bazzanella, Lemma 2](https://doi.org/10.1017/S1446788709000020): for some fixed θ>1/6 as close to 1/6 as needed, the real starting positions t∈[X,2X] with |ψ(t+t^θ)−ψ(t)−t^θ|>t^θ/2 have measure O(X^(1−c)), since (11−6θ)/10<1. Choose θ<1/2 and fix c>0 slightly smaller than the supplied exponent saving. The same bound on a fixed enlarging annulus follows by finitely many dyadic translates.

Let I=[a,b] be any interval in this annulus, of length L comparable to √X, with <c₀ L/log X primes for a sufficiently small absolute c₀. Its prime weights contribute at most 2c₀ L to ψ. Its prime-power weights beyond primes are o(L): at squares the spacing is ≫√X, and at integer k-th powers, k≥3, spacing is ≫X^(1−1/k), so there are O(log X) such powers in the interval in total, each contributing O(log X). For t∈[a,b−(3X)^θ], each probing interval (t,t+t^θ] stays in I. Integrating its ψ mass over all such t is ≤(3X)^θ ψ(I) by Fubini. If a positive fixed fraction of those t were nonexceptional, their masses would each be ≥X^θ/2, contradicting this bound for c₀ small. Thus I contains ≫L exceptional starting positions. The point is that one can probe a square-root bank with **sub-square-root** windows and still charge a fixed fraction of its length to the exceptional set. For disjoint prime-poor banks the total length is O(X^(1−c)), so there are O(X^(1/2−c)) such banks at square-root width.

## Apply to both square-root strata

For the dedicated lower bank L_s=[(s−1)²+1,s²−s] of the balanced semiprimes, at s²≈X one has demand d_s(N)≤√s=O(X^(1/4)), without any two-prime sieve. Any bank in deficit therefore meets the prime-poor criterion for large X. These banks are disjoint, so the dyadic contribution to Σ_s(d_s−|L_s|)_+ is O(X^(3/4−c)). Hadamard's matching bound and a dyadic sum give the first result. The finitely small cases alter the constant only, as does taking the cap N part way into a bank.

For the second result use Euler's square-root-rectangle bound O_C(√X/log²X) for the number of fitting composites. Every positive genuine-anchor edge has at least one fitting composite n, which implies width W≥n−φ(n)≥√n: the smallest prime divisor of a composite is at most √n. Strict inequalities and the endpoints can change the displayed width bound only by O(1). Thus W is comparable to √X, and if the edge is positive then the number of intervening primes is less than O_C(√X/log²X), so its interval is prime-poor for large X. The selected edges in any one anchor path have disjoint interiors. The number of positive edges in the dyadic block is O_C(X^(1/2−c)); their weights are at most O_C(√X/log²X) individually. Sum dyadically to conclude. This is a uniform bound on the square-root part of a path, not an assertion that narrow bad blocks do not exist.
