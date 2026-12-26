# Interior singular-series moments identify endpoint prime support with one height-adaptive moment

2026-12-26. Extension of the [uniform interior moment law](https://github.com/eliottcassidy2000/each-problem/commit/183f36aad30051ddeae2c9a59d6b380042b9346d). This is an exact unconditional statement about local Euler factors. It is not a triple-prime asymptotic or a Hardy–Littlewood triangle-deficit proof.

For a finite set S of odd endpoint primes write M_k(S) for the kth normalized interior moment Euler product in that result. Thus a prime in S has local collision multiplicity nu=1 and a prime outside S has nu=2. Put
```
u_p=(p−2)/(p−1),    v_p=(p−3)/(p−2).
rho_p(k)=m_(p,k;nu=1)/m_(p,k;nu=2)
        =(1/2) [1+(p−1)u_p^k]/[1+(p−2)v_p^k/2].
```
The exact expression follows by writing each local kth moment as
```
(p/(p−1))^k (nu/p) [1+((p−nu)/nu) ((p−nu−1)/(p−nu))^k].
```
It includes p=3, with v_3=0 for k>=1. Hence
```
M_k(S)/M_k(empty) = product_(p in S) rho_p(k).
```

**Theorem 1 (inverse of the entire moment bank).** The sequence of exact positive integer moments uniquely determines S, and has a constructive peeling inverse. Let Q_k=M_k(S)/M_k(empty). Then Q_k->2^(-|S|). If S is nonempty, set E_k=log Q_k+|S| log 2. For the largest prime P in S,
```
lim_(k->infinity) E_k^(1/k) = u_P = 1-1/(P−1).
```
After recovering P, divide Q_k by rho_P(k) and repeat. This identifies the actual odd prime support, not the exponents and not the power of two, which the normalized factors cannot see.

Proof: write e_p(k)=log(1+(p−1)u_p^k)−log(1+(p−2)v_p^k/2). It is positive (the first correction is strictly greater), and e_p(k)=(p−1)u_p^k(1+o(1)) for fixed p, since 0<=v_p<u_p<1. The u_p are strictly increasing. Thus the largest one is the unique slowest-decaying contribution to the finite sum E_k. The count and successive ratios supply the inverse.

**Theorem 2 (one integer moment for bounded prime support).** If every candidate prime is <=P where P>=3, then any integer k>=ceil(10 P² log P) (natural log in the cutoff) gives an injective M_k value on the full family of finite supports in the odd primes <=P. No pair-chord read, additional moment, or equal-cardinality assumption is necessary.

Proof: at such k, (p−1)u_p^k<=1/2 for all p<=P. Use log(1+x)>=2x/3 for 0<=x<=1/2 and log(1+x)<=x for x>=0. Since (p−2)/2<(p−1)/2 and v_p<u_p, we get the uniform two-sided bound
```
(p−1)u_p^k/6 <= e_p(k) <= (p−1)u_p^k.
```
For distinct supports S,T, take epsilon_p=1 on S−T and −1 on T−S, and zero otherwise. Their log-ratio is
```
−(|S|−|T|) log2 + sum_p epsilon_p e_p(k).
```
Here log2 denotes the natural logarithm of 2. If sizes differ, the magnitude of the correction is <=P² u_P^k<log 2, so cannot cancel the nonzero cardinality term. Otherwise let q be the largest prime in the symmetric difference. Its correction has magnitude >=(q−1)u_q^k/6. For q>3, all smaller primes contribute in total <=q² u_(q−1)^k, where the latter u expression is evaluated at the integer q−1 even if it is not prime. Because
```
log(u_q/u_(q−1)) = log(1+1/[(q−1)(q−3)]) >= 1/(q−2)^2,
```
their total divided by the leading lower bound is at most
```
6q²/(q−1) exp(−k/(q−2)^2) < 1.
```
For q=3 there is no smaller odd prime. Thus no exact moment alias survives this cutoff. The guarantee intentionally uses a crude height bound; it is not a sharp smallest-read theorem.

## Distinct information and limits

The first moment always equals one; the second moment distinguishes the known 5/77 chord alias, but its injectivity is unknown in general. The fixed-height high-order moment gives a universal finite decoder at that height, rather than a proof that a fixed integer moment (or a fixed finite bank independent of height) works for all primes. The high-order signal can be very small, so exact equality of Euler products is distinct from statistical estimation on actual prime windows. In particular the O_k(log^(2k)(2g)) error in the physical interior sum must be respected; this theorem does not supply a useful high-order numerical precision uniformly when k grows with g.

As a side observation, for each distinct finite support pair the analytic ratio of products in real k>0 is not identically one by Theorem 2. Its equality zeros are isolated, so a single real moment order outside the countable union of such exceptional sets distinguishes every finite support. This generic existence is not a specified integer order nor an effective low-moment algorithm.

## Archive lenses

- [Uniform chord moment law and 5/77 second-moment alias separation](https://github.com/eliottcassidy2000/each-problem/commit/183f36aad30051ddeae2c9a59d6b380042b9346d): exact local laws, not a reproduction of the earlier physical error estimate.
- [Triple-mark Fourier decoder](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/prime-gap-triple-mark-fourier-decoder-and-three-interior-read-census.md): named exterior marks and an unmarked moment bank are alternative read registers, not interchangeable precision claims.
- [Second-order prime-gap signature](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/ramanujan_a203069_second_order_prime_gap_signature_20261213.md): actual consecutive-gap corrections require separate prime estimates.
- [Fixed-lag spectral reconstruction](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/gilbreath-three-cut-switch-singular-series-ratio.md): the transferable distinction is retained local factors versus an aggregated chord alias. The slowest-decaying root identifies its source here by a direct positive separation argument.

No unconditional asymptotic for triple or consecutive prime counts is inferred. The general fixed integer bank question remains open here.
