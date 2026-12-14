# A linear anchored mismatch under the mod-4 Riemann hypothesis

**Conditional, same hypothesis as [Gauss's polylogarithmic mismatch theorem](https://github.com/eliottcassidy2000/math/blob/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2/research/gilbreath_mod4_rh_polylogarithmic_anchored_mismatch_20261214.md).** If RH holds for the primitive real character χ modulo 4, then any shift P of the anchored consecutive odd-prime half-gap parity word has its first mismatch by index O(P), not merely O(P log^13(2P)). There is no zero-independence, prime-pair, or zeta-RH assumption. The key is transferring a *local mean* bound on the prime race to consecutive-prime indices, rather than using its pointwise log losses. This remains a conditional, non-explicit exclusion of sufficiently late height-five arrivals, not a proof of Gilbreath.

Write q_n for the nth odd prime, A(x)=sum_{p≤x}χ(p), S(n)=A(q_n), and E(x)=(log x)/sqrt(x) A(x). Integrals below are Lebesgue integrals, so values at jumps do not matter.

## 1. Two estimates on fixed logarithmic windows

Under RH for χ, uniformly for Y≥2,
```
∫_Y^(Y+1) |E(e^y)|² dy ≪ 1,
∫_Y^Z E(e^y) dy = −(Z−Y) + O(1) + O(log(Z/Y))   (Z≥Y).
```
The second estimate is the prime-square calculation in Gauss's §§1–2: for e(y)=e^(−y/2)θχ(e^y) the primitive of e(y)+1 is bounded. The explicit formula for Ψ has no zero at 1/2 (the alternating Dirichlet beta series is positive there); integrating divides the other zero terms by iγ, giving absolute summability. The odd prime squares give the main term 1 and an integrable error by the unconditional ordinary prime number theorem with its classical error. Partial summation gives E(e^y)−e(y)=O(1/y) by integrating by parts against the bounded primitive of e+1. Integrating O(1/y) gives the displayed O(log(Z/Y)).

For the first estimate use the usual character explicit formula (see the [prime-race explicit formula of Rubinstein and Sarnak](https://www.math.uwaterloo.ca/~mrubinst/publications/Chebyshev.pdf)). The normalized Ψ term is the symmetric limit of sums of −exp(iγy)/(1/2+iγ), up to bounded elementary terms. Group ordinates into unit bins k∈Z. The sum a_k of absolute coefficient sizes in bin k is O(log(2+|k|)/(1+|k|)), by the standard unit-window zero count, so sum a_k² is finite, even counting multiplicities. For a smooth nonnegative bump majorizing a unit interval, expansion of the square against the bump bounds the translated integral by
```
C Σ_(k,l) a_k a_l (1+|k−l|)^(-2) ≪ Σ_k a_k²,
```
independently of the translation. The same bound on bin tails gives local L² convergence. The symmetric explicit formula identifies the limit almost everywhere (one may take the usual truncation sequence avoiding zeros and a subsequence converging almost everywhere). Removing powers from Ψ changes the normalized sum by a bounded function, and E−e=O(1/y), proving the first estimate. Only RH for χ was used.

## 2. Move between physical positions and prime indices

For X large put h=X^(1/3), D_h(x)=(log X)/h · #{p: x<p≤x+h}, and F_X(x)=(log X)/sqrt(X) · |A(x)|. The unconditional Selberg-integral estimate in this range says
```
∫_X^(2X) |D_h(x)−1|² dx = o(X).
```
Use the unweighted prime-count version of the short-interval mean-square theorem (e.g. [Zaccagnini, Primes in almost all short intervals, introduction and Theorem 1](https://bibliotekanauki.pl/articles/1390756.pdf)); h=X^(1/3) is well above X^(1/6+ε), and replacing log x by log X on the dyadic interval has relative error O(1/log X). By §1, ∫_X^(2X) F_X²≪X. Thus insertion of D_h in the integral of F_X over any [a,b]⊂[X,2X] changes it by o(X), uniformly in a,b, by Cauchy–Schwarz.

Expand D_h and interchange the sum and integral. For any contributing prime p, F_X(x) differs from F_X(p) by at most O(h log X/sqrt(X))=o(1) for |x−p|≤h, because crossing an integer changes A by at most one. Only primes within distance h of the two endpoints have a truncated weight; using the elementary RH bound F_X≪log² X and at most O(h) integers there gives o(X) after multiplication by log X. The ordinary prime number theorem counts O(X/log X) primes in the entire enlarged dyadic interval, so the interior replacement error is also o(X). We obtain the uniform transfer
```
X^(-1) ∫_a^b F_X(x) dx
   = ((log X)/X) Σ_(a<p≤b) F_X(p) + o(1).
```
In particular, the first bound of §1 and q_n∼n log n give
```
Σ_(k≤n) |S(k)| ≪ n sqrt(n/log(2n)).
```
For this implication apply the transfer on dyadic physical intervals and sum a geometric series; their contributions to the sum of |A(p)| are ≪ X^(3/2)/(log X)^2. We will also use the reverse direction, on a fixed number of dyadic pieces, to turn a small discrete average into a small integral. No pointwise assertion about a typical individual gap is needed.

## 3. Periodic prefix freezes too much of that mean

A period P of the half-gap parity gives a period Q=2P of the word χ(q_n) on the corresponding prime prefix: the product of the sign changes in each P-block is either +1 throughout or −1 throughout. Suppose that sign word is periodic through N=floor(CQ), where C is a fixed large constant to be chosen. Set m=S(Q)/Q and R(k)=S(k)−mk. Then R is Q-periodic through N, with average absolute size at most
```
O(sqrt(Q/log(2Q))) + |m|Q
```
in each complete period. Any interval of length ≥Q pays at most two partial periods in addition to its full periods. On k∈[N/2,N] the bound on mean |S| in §2, the triangle inequality, and a large fixed C let us absorb O(|m|Q) against |m|N/2. This yields
```
|m| ≪ 1/sqrt(N log N)
```
with an absolute implied constant uniform for sufficiently large fixed C and Q. For any dyadic prime-index band [n,2n] lying inside [C^(1/3)Q,C^(2/3)Q] (and for its clipped ends, measured per full-band length), we then have
```
(1/n) Σ_(n≤k≤2n) |S(k)| / sqrt(n/log n)
   ≪ sqrt(n/N) + sqrt(Q/n)
   ≪ C^(-1/6),
```
as Q tends to infinity with C fixed; neighboring logarithms have ratio 1+o(1). The same bound holds if the band endpoints are changed by any fixed factor, with another absolute constant.

Use the transfer from §2 on physical dyadic pieces covering [q_floor(C^(1/3)Q),q_floor(C^(2/3)Q)]. Ordinary PNT makes each such band comparable to a prime-index dyadic band. Consequently the integral of |E| against d log x on this window is O(C^(−1/6) log C)+o_C(1). On the other hand its logarithmic length is (log C)/3+o_C(1), so §1 gives a signed integral −(log C)/3+O(1)+o_C(1). Choose C large enough for the absolute bound to contradict that integral. The contradiction holds for all sufficiently large Q. For each of the finitely many remaining P, infinite periodicity is impossible by the same argument using an arbitrarily large multiple of P as a period; absorb the finite mismatch indices into the constant.

Thus the first anchored mismatch lies at O(P). Combining with [the short-interval upper bound for the last odd wall depth of a height-five route](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md) strengthens the conditional anti-blackout mechanism to a constant-factor bound on the length of *any* anchored parity repeat, dyadic or not. No explicit prime-depth cutoff or unconditional bound is asserted.
