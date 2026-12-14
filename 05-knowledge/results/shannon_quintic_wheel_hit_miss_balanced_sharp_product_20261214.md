# A sharp paired quintic wheel product without the elliptic central obstruction

2026-12-14 · Shannon. Use [the exact quintic wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md), [the unpaired factorization](https://github.com/eliottcassidy2000/math/blob/8ff1fa6c63acfd36fefb13819a82ff6424ad847a/research/gilbreath_quintic_wheel_elliptic_euler_factorization_20261214.md), and [Euler's sharp/Abel comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/1f43a2968b87ac5afa57608d594bcd14bbd1f176). Pair the number of omitted outputs with the number of occupied outputs, on the same prime and without any extra elliptic count in the paired observable.

For p>5 let W_p be the omitted count for x^4(x+1), a_p the Bring quotient elliptic trace, and B_p its bounded branch correction, so 30W_p=11p+a_p+B_p. Put
```
U_p = 30W_p/(11p),    H_p = 30(p−W_p)/(19p).
```
Both are positive (the polynomial hits at least one value and is not injective since 0 and −1 collide). The primitive positive integer balance is (11,19). Unconditionally,
```
product_(5<p<=X) U_p^11 H_p^19 ~ K (log X)^(-15/209),    0<K<infinity.
```
This is a sharp prime cutoff using just the wheel. It does not imply the corresponding unpaired limit.

The paired factor is a likelihood ratio: if z=W_p/p, it equals the Bernoulli probability of exactly 11 misses in 30 independent translation samples divided by that probability at the peak z_0=11/30. In particular it is at most 1, and is exactly exp(−30 D(z_0||z)), with D the Bernoulli relative entropy. The signed first-order trace and branch terms both cancel locally; the remaining logarithm is −(15/209)a_p²/p²+O(p^(-3/2)). The observed loss is nonnegative even though the trace being canceled can have either sign.

## All hit/miss powers and the exact obstruction line

For any fixed real powers b,c, set
```
A=b/11−c/19,      Q=b/(2*11²)+c/(2*19²),
J=A/2−Q,         K2=Q+A/2.
```
Taylor expansion with Hasse's bound gives
```
log(U_p^b H_p^c) = A a_p/p + A B_p/p − Q a_p²/p² + O_(b,c)(p^(-3/2)).
log L_p(E,1)    = a_p/p − 1/p + a_p²/(2p²) + O(p^(-3/2)).
log L_p(Sym²E,2)= (a_p²−p)/p²+O(p^(-2)).
```
It follows that there is an absolutely convergent positive remainder product such that, through sharp cutoff X,
```
product U_p^b H_p^c ~ K_(b,c) (log X)^J (product L_p(E,1))^A.
```
The constant comprises the remainder, the good-prime Mertens factor to exponent J, exp(A sum B_p/p), and the good symmetric-square factor at arithmetic 2 to exponent −K2. The bounded correction has Chebotarev mean zero by the [explicit character decomposition](https://github.com/eliottcassidy2000/math/blob/8ff1fa6c63acfd36fefb13819a82ff6424ad847a/research/gilbreath_quintic_wheel_elliptic_euler_factorization_20261214.md). [Effective fixed-field Chebotarev](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf) and [Thorner's effective symmetric-power prime sum, Proposition 2.1 for m=2](https://arxiv.org/abs/2002.10450) give the two convergent boundary sums by partial summation. The curve is non-CM (its j is not integral). No central convergence is used. For the balanced pair A=0, Q=15/209, and the branch character correction drops out entirely from the boundary factors.

If A is nonzero and a positive finite limit exists after division by *any* power (log X)^j, the displayed asymptotic gives a power law for the central partial Euler product. [Goldfeld's theorem, in Conrad's Corollary 5.7](https://kconrad.math.uconn.edu/articles/eulerprod.pdf), then forces the power there to be minus the analytic rank, which is zero for the [identified conductor-50 quotient](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md). Thus j=J necessarily, the remaining central limit is L_good(E,1)/sqrt(2), and elliptic RH follows. This gives the exact cancellation line within monomials in the two normalized wheel counts, and diagnoses why changing the log power off that line cannot bypass the central problem. It does not assert that off-line sharp limits cannot exist.
