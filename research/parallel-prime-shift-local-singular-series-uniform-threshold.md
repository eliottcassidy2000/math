# Sharp short-interval threshold for a translated prime-pattern singular series

The [exceptional-shift extremum](https://github.com/eliottcassidy2000/math/blob/deb9f0b301f30bfb620c35ed835ab56eb33a14c7/research/hardy-littlewood-shift-exceptional-mass-exact-overlap-constant.md) prices rare sets in a prefix. At an arbitrary moving window there is an additional exceptional contribution: an aligned primorial shift can carry as much local-factor mass as a whole ultra-short window. The threshold below is unconditional and concerns singular-series weights, not counts of primes.

Let A,B be fixed nonempty admissible sets of integer offsets, K=|A|+|B|, D=A−B, and m=max_d |A∩(B+d)|. Let S(h) be the K-mark singular series and set it to zero at the finitely many exact overlaps h∈D. Write s=S(A)S(B). For integers T≥0 and H≥2,
```
sum_{T<h≤T+H} S(h)
= sH + O_{A,B}(H/log(2H) + [log log(T+H+e^e)]^m).          (1)
```
Thus uniform local-factor averaging holds as H→∞ when H≫[log log(T+H)]^m in the sense that the ratio tends to infinity. The scale is optimal for a uniform statement: for every fixed C>0 there are moving windows of length H~C[log log T]^m whose mean stays a fixed positive amount above s. For twin–twin shifts the threshold is (log log T)^2; for twin–single it is log log T.

## Low and medium primes: the location of the window does not cost accuracy

Take Q=H+C₀ with C₀ a fixed large constant depending on the offsets. Write S_Q for the truncated product, with the same exact-overlap convention. Uniformly over moving intervals of length H it has bounded fixed moments. For sufficiently large p the local factor differs from the generic factor by 1+O(1/p) only when p divides h−d for some d∈D. Hölder over the fixed D then reduces each moment to the positive divisor expansion for one translate, with coefficients O_r(1/p) per prime. A divisor occurs at most H/d+1 times even far from the origin. The H/d term yields a bounded Euler product; the +1 term divided by H is at most O_r((log(2Q))^O_r(1)/H), by [Mertens' product theorem](https://math.colgate.edu/~integers/graham17/graham17.pdf). This is bounded, uniformly in T. All finite small-prime factors can be bounded separately.

Choose y=c₀ log H with c₀ small enough that the prime product through y is ≤√H (for small H enlarge constants). The truncated mean through y has error O(P_y (log y)^m/H)+O(1/y), where P_y is that product. Indeed CRT supplies the mean exactly on a period, whose factor at each prime is the product of the individual A and B factors: at each prime, uniform (n,h) makes n and n+h independent uniform residues. Full periods leave fewer than P_y rows unaccounted for, each bounded by O((log y)^m). Exact overlaps remove only O((log y)^m/H). The product's tail toward s is O(1/y).

On rows unexcluded and not zero at the small primes, the absolute log ratio between S_Q and S_y is at most
```
C/y + C sum_{d∈D} sum_{y<p≤Q, p|h−d} 1/p.
```
The mean square of the inner sum for one translate is O(1/y²+(log log(3Q))²/H). Square it: distinct p,q occur at frequency at most 1/(pq)+1/H, and for each diagonal p the frequency is at most 1/p+1/H. Summing these bounds gives the claim. Use |e^u−e^v|≤(e^u+e^v)|u−v| and the uniform second moments to get a mean error O(1/y+loglog(3Q)/√H). For H large this proves the O(1/log H) local mean error for S_Q.

## Very large primes: many rows cannot all use the same budget

For p>Q, distinct differences in D remain distinct mod p, and each difference d can occur at **at most one row** of this interval. Let j_p(h) be the number of aligned ordered pairs at p in row h. Thus j_p(h)≤m and ∑_h j_p(h)≤|A||B|. After the common generic factor ∏_(p>Q)(1−K/p)/(1−1/p)^K = 1+O(1/Q), write the residual as exp(ell_h) with ell_h≥0.

Let P be the distinct primes p>Q dividing some nonzero h−d in the window, and set U=∑_(p∈P)(p−K)^−1. Rowwise ell_h≤mU and collectively ∑_h ell_h≤|A||B| U. Convexity on [0,mU] implies
```
sum_h (exp(ell_h)−1) ≤ (|A||B|/m)(exp(mU)−1).
```
If U=0 this is immediate. This is the key bound: the individual cap is m, even though the total crossing budget can be larger than m.

The product V of all nonzero |h−d| has log V=O(H log(T+H+C₀)). Put Z=max(Q,log V,3). The primes of P above Z contribute O(1/log Z) to U, since their distinct product divides V and each has log p≥log Z. The primes at most Z give at most log log Z−log log Q+O(1) by Mertens. As S_Q(h)≪(log Q)^m, the total positive excess from the residual is O((log Z)^m), which is O((log(2H))^m+[loglog(T+H+e^e)]^m). The first term is absorbed in H/log(2H) for large H. The generic-factor error is O(H/Q) by the bound on the low-prime mean. This proves (1).

## A single shift attains the threshold

For y→∞ choose h_y in [P_y,2P_y] attaining all maximizing local residues at p≤y, by CRT. Since log P_y≍y, we have log log h_y~log y. The exact leading-product computation in the linked exceptional-shift proof gives
```
S(h_y) ≥ (C_AB−o(1)) (log log h_y)^m,
C_AB=e^(mγ) product_p[L_p(1−1/p)^m] >0,
```
where L_p maximizes the p-th factor. Beyond y the generic product is 1−o(1) and overlaps only increase it. Take the interval starting at h_y, of length ~C(log log h_y)^m. The truncated mean through Q is s+o(1), while its contribution at the one row is at most O((log Q)^m)=o(H). All other rows retain at least their truncated values times the generic factor 1−O(1/Q). Restoring the marked row raises the mean by at least C_AB/C−o(1). In particular the uniform threshold cannot be lowered by a fixed multiplicative factor in the window length.

## Transfer and scope

The same proof gives a localized erasure estimate for E in one window:
```
sum_(h∈E) S(h)
≪_r H^(1/r) |E|^(1−1/r) + [log log(T+H+e^e)]^m + (log(2H))^m
```
for any fixed r>1, using the low-prime moment and the nonnegative total residual. Bounded-variation deterministic weights also pass through (1) by partial summation over window prefixes. This quantifies the unconditional local-factor input behind near- and far-diagonal moving rectangle tests. It gives neither the asymptotic nor a matching exceptional-mass constant for actual prime tuples, whose upper-sieve costs must be applied separately.

[BigInt CRT and incidence replay](checks/parallel-shift-moving-window-factor-audit.js): 30,425 exact toy-window identities. These check local algebra, not the analytic asymptotic.
