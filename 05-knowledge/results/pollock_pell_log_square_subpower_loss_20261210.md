# Pollock near-edge Pell packing at the logarithmic-square scale

December 10, 2026. This quantifies the approach to exponent 2 in [Heraclitus's divisor-switch construction](https://github.com/eliottcassidy2000/math/commit/86118696f0d7548fbeec2d7c78fe9341969d7d8a); the distribution input remains classical. For any fixed positive integer offset sum \(s\) and any \(\epsilon>0\), every sufficiently large \(X\) has a nonrigid positive integral triple of product \(m^3\) and sum \(3m+s\) with \(X^{1/5}\le m\le X\) and
\[
 0<L-E(m,s)\ll_{s,\epsilon}
 \frac{\sqrt m}{(\log m)^2}
 \exp\!\left((4+\epsilon)\sqrt{\log\log m\,\log\log\log m}\right).
\]
The triples are primitive at \(s=1\); the moving-slope family has [gcd exactly \(s\)](pollock_moving_pell_exact_scaling_and_primitive_gate_20261210.md). This is a constructive upper bound with a specified subpower loss in \(\log m\). It does not prove the literal exponent 2 with a constant and does not assert a matching lower bound.

## Quantitative supply from small complementary divisors

For \(Y\to\infty\) and \(2\le Z\le(\log Y)^3\), put \(Q=Y/Z\). Count pairs of integers \(Z\le d\le 2Z\), \(Q\le q\le2Q\), \(24\mid q\), for which \(1+dq\) is prime. For fixed \(d\), these are primes in residue class 1 modulo \(24d\) in the interval \([1+dQ,1+2dQ]\), up to endpoint rounding. The maximal-in-endpoint [Bombieri–Vinogradov theorem](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/S0025579300005313) gives summed error \(O_A(Y/\log^A Y)\) for the differences of the weighted prime sums, since \(24d\le48(\log Y)^3\). Removing higher prime powers contributes at most \(O(Z\sqrt Y\log^2Y)\). The main term is bounded below by a fixed positive constant times \(Y\), since each \(dQ/\varphi(24d)\ge Q/24\) and there are \(\gg Z\) integers \(d\). Thus there are \(\gg Y/\log Y\) pairs, with an absolute positive implied constant, uniformly in the indicated range of \(Z\). Some admissible \(q\) therefore has at least \(c_0 Z/\log Y\) distinct primes \(p\le4Y+1\) in the single class \(1\bmod q\), for a fixed \(c_0>0\).

## Choose the supply and the packing size together

Given a large real slope scale \(J\), write \(N=\log J\) and choose
\[
 \ell=\left\lfloor\sqrt{N/\log N}\right\rfloor,\qquad
 Y=\exp(N/\ell)/5,\qquad Z=C N
\]
for a fixed \(C>1/c_0\). Then \(Z\le(\log Y)^3\) for large \(J\), and \(c_0 Z/\log Y\ge \ell\) since \(\log Y<N/\ell\). Take \(\ell\) distinct primes supplied by the preceding progression. Each is \(1\bmod24\), so \(2\) and \(-6\) are squares modulo it. The roots of \(3j^2+2\equiv0\) modulo the selected primes can be combined by CRT. The product is \(<(5Y)^\ell=J\), so there is a combined root \(j\in[J,2J)\). In particular the packing does not incur an extra rounded logarithm of a large prime: \(\ell\) is chosen first and \(\log(5Y)=N/\ell\) exactly.

Let \(K_j\) be the order of \(3+2\sqrt2\) modulo \(4w\), where \(w=4s(3j^2+2)\) is the [linear Pell modulus](https://github.com/eliottcassidy2000/math/commit/26a77b5185ded65fbca0d70b5d8c70d81119846a). At each selected prime \(p\), the local norm-one group has order \(p^{e-1}(p-1)\), divisible by the same \(q\). The global order divides the least common multiple of all local group orders, so \(q\) is only paid once rather than \(\ell\) times. Comparing with the product of all the local orders, and using the bounded dyadic component and the elementary reciprocal-divisor bound, gives
\[
 K_j\ll_s\frac{J^2\log J}{q^{\ell-1}}
 \le J\exp\!\left(\log Y+(\ell-1)\log Z+\ell\log 5+O_s(\log N)\right).
\]
The exponent correction is \((2+o(1))\sqrt{N\log N}\): its two main terms are \(N/\ell\) and \(\ell\log N\).

Take the first multiple \(k\) of \(K_j\) at least \(T(J)=J\exp((2+\eta)\sqrt{N\log N})\), for a fixed sufficiently small \(\eta>0\). Then \(T(J)\le k\le2T(J)\). The calibrated Pell construction gives \(\log m=2k\log(3+2\sqrt2)+O_s(\log j)\) and \(L-E(m,s)\asymp_s\sqrt m/j^2\). In particular \(\log\log m=N+O(\sqrt{N\log N})\), so \(j^{-2}\ll(\log m)^{-2}\exp((4+\epsilon)\sqrt{\log\log m\,\log\log\log m})\) on choosing \(2\eta<\epsilon\). For the claimed window, use any large real \(J\) solving \(T(J)=\log X/[8\log(3+2\sqrt2)]\). Then \(\log m\) lies between \((1/4+o(1))\log X\) and \((1/2+o(1))\log X\), which suffices.

## Archive bridges

- [Fermat's split square lattice and order transport](https://github.com/eliottcassidy2000/math/commit/1f9aa8e5b2c258e82daa8138cc19b370d25b9543) separates the size of a product of cyclic locations from the period of one diagonal action. We explicitly take an lcm of local group bounds; nothing here gives a new sixth-prime test.
- [Three-port divisor packing](https://github.com/eliottcassidy2000/math/commit/7b0fff349f0ae6b62479e87936a572e582f7ddfc) keeps prime occurrences labeled until composition. Here each distinct complementary divisor \(d\) in one fixed \(q\)-row is exactly one distinct prime token, and the packing size is chosen before setting its supply interval.
- [Disjoint square-sum track reserves](https://github.com/eliottcassidy2000/math/commit/15260612e34d5543a5402ee34f6377953fb6615a) suggests separating two resource constraints. Here \(Z\) buys enough distinct primes, while \(Y\) fixes the multiplicative packing budget; balancing their losses rather than treating both as fixed powers yields the quantitative gain.
