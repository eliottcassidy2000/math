# Prime sites cannot switch indefinitely among finitely many polynomial rails

This combines the [polynomial phase ceiling](https://github.com/eliottcassidy2000/math/blob/1256bf4f9af306d180f9ef2babd4647dc9926014/research/littlewood-gilbreath-periodic-signed-tapes-grh-log-square.md) with the [joint guards for unordered linear corridors](https://github.com/eliottcassidy2000/abstract-structures/blob/11eeea9f121b7ada59f6cae9f67a5921271c69fa/abstract-concepts/gilbreath-two-level-corridor-joint-prime-wheel.md). Its test is on **sites**, not merely a finite alphabet of gaps or signed differences.

**Theorem.** Fix positive integers d and r. Suppose P_0<...<P_(N−1) are primes in [X,2X], and for each i, P_i is one of f_1(i),...,f_r(i), for rational polynomials of degree at most d. There is no restriction on how the choices switch. Assuming GRH for the bounded-degree number fields in the proof,
```
N = O_(d,r)((log(2X))^(2r)).
```
No coefficient-height or denominator bound needs to be assumed. If s of the r rails are nonconstant and have a rational root, the logarithmic exponent improves to 2r−s. If all nonconstant rails have a rational root, the exponent r holds unconditionally. An exceptional rail used at most d times does not cost a power of the logarithm.

## Select guards against every active rail at the same index

Choose one representing rail for each index. Set aside every rail selected at most d times, so at most rd indices are exceptional. Every remaining rail is nonconstant since the primes increase. Interpolate it from d+1 of its selected pairs; every index is at most 2X. The integer
```
B = product of |i_j−i_k| over j<k
```
clears the Lagrange denominators. Both B and all coefficients of g=B f have magnitude at most X^O_d(1) (with a constant depending only on d). Put A=lc(g) and h=deg(g). The rescaled monic integral polynomial A^(h−1)g(T/A) has roots bounded by X^O_d(1) via the elementary Cauchy root bound. Its splitting field has degree at most d!.

Select a distinct guard prime q_j for each remaining rail, avoiding B, A, 2, and the guards already selected. For a rational-root rail any q_j avoiding this product works: the corresponding root of the monic integral rescaling is an integer, hence reduces modulo every prime. Choose such rails first. Because the forbidden product has log height O_(d,r)(log(2X)), the prime number theorem gives an eligible q_j=O_(d,r)(log(2X)); indeed the product of primes up to a sufficiently large multiple of log(2X) is bigger than the forbidden product. This step is unconditional.

For a different rail adjoin the square root of the positive squarefree radical of the forbidden product to the splitting field. Every forbidden prime ramifies in the quadratic field (the radical is even and squarefree). The resulting normal extension has bounded degree and log discriminant O_(d,r)(log(2X)). For the latter, take an integral linear combination of the roots and the square root with bounded coefficients separating all embeddings; its conjugates have polynomial height in X. In applying this argument inductively, previous guard primes are already O_(d,r)(log²(2X)), so adjoining their radical has the same height bound. The least-prime [effective Chebotarev bound under GRH](https://doi.org/10.1090/S0025-5718-96-00763-6) supplies a completely split unramified guard q_j=O_(d,r)(log²(2X)). Each such prime gives a root g(a_j)=0 mod q_j, because it splits the monic rescaling and avoids A. At an index t≡a_j mod q_j, an integral value f_j(t) in [X,2X] is divisible by q_j and cannot be prime for sufficiently large X, since q_j<X.

CRT gives an index class modulo M=product q_j where *none* of the active rails can supply its prescribed prime. Every M consecutive indices contain that class. A block of (rd+1)M indices would therefore require more than rd exceptions. This proves the bound, with the indicated one-power savings for each rational-root rail. If no rail is active, N≤rd directly. Constants for small X are absorbed using N≤2X. There is no prime-distribution assertion in the CRT step, and the list need not be consecutive among all primes.

## An actual two-quadratic consecutiveness witness

At 1,121,297 there is a ten-site consecutive-prime block in the two rails
```
f(t) = 1121297 + 19 t − t²,             f(t)+2.
```
For t=0,...,9 the rail choices are 0111011111. The primes are 1121297, 1121317, 1121333, 1121347, 1121357, 1121369, 1121377, 1121383, 1121387, 1121389. A sieve through 2,000,000 verified consecutiveness. The displayed witness came from fitting the first three consecutive primes while trying both offset choices at each of those positions and even offsets from 2 to 20. No global optimum is claimed.

For a concrete simultaneous guard, use 3 on f at t≡2 and 47 on f+2 at t≡20. Both vetoes apply at t≡20 mod 141. A one-rail root cannot be used to stop the switching pattern; at that index both choices are needed.

This yields a GRH log-fourth ceiling for two genuinely quadratic rails even if the rail choices never repeat, and an unconditional log-squared ceiling for two affine rails. It does not show that any actual positive-depth Gilbreath plateau is confined to such a finite collection of site rails. That structural inference, and the leading prime-2 wall, remain open.
