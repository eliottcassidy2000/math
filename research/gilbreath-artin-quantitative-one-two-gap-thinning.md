# Quantitative Artin thinning of one- and two-gap fastest reset menus

This extends [the fixed-prefix Artin product](https://github.com/eliottcassidy2000/math/commit/49faab9c26f78cfa4533dd6753c40cb9775eedf8) using [the exact two-edited-gap geometry and wheel](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5cb80e9ae5b5fc). Only wheel-admissible shapes are counted, not prime occurrences or their transport to the left wall.

Let P be the odd primes at which 2 is a primitive root and put P_A(x)=product_(p<=x,p in P)(1−1/p). Let A_1(k) count one-edit shapes and A_2(k) count two-edit shapes in the cited range 0<=u<=k−3, at cap 2^k. **Unconditionally**
```
 A_1(k) ≍ k P_A(k),       A_2(k) ≍ k^3 P_A(k)^2.
```
Under [Hooley's GRH hypothesis](https://doi.org/10.1515/crll.1967.225.209), let A be the density of P, and define K=lim_(x→infinity) (log x)^A P_A(x), which exists and is positive by Hooley's error term and partial summation. Put
```
 c = e^(gamma A) K / (2 Gamma(1−A)),
 B(A) = 2^(-A) + A integral_(1 to 2) (2−t)^(-A) dt/t.
```
Then the exact conditional leading terms are
```
 A_1(k) ~ 2c k/(log k)^A,
 A_2(k) ~ (4/3)c^2 B(A) k^3/(log k)^(2A).
```
The B(A) term matters: the quadratic window admits *one* forbidden prime above its wheel cutoff, which contributes on the main scale.

## Multiplicative counting and unconditional order

Write f for the completely multiplicative indicator of odd integers with all prime factors outside P. Write f_k for the analogous indicator that excludes P only through k. In the one-edit family the relevant odd integer is d−2 (the single negative choice contributes a bounded correction). In the two-edit family put v=2u−1 and w=z+4u−2; the two relative offsets are 4v and 2w. The exact wheel says f_k(v)=f_k(w)=1 apart from the possible extra veto at q=k+1. That veto can remove only O(k²) two-edit choices: q divides at least one of v,w, and v has size O(k) while w has size O(k²). The one-edit cutoff adjustment removes O(1). The case v=−1 contributes O(k) choices. The two-edit w window, in odd coordinates, is
```
 4u−1 <= w <= 2u²+6u+2k−3.
```

For any completely multiplicative zero-one function g, Chebyshev's bound and the identity with log n give
```
sum_(n<=x) g(n) log n <= Cx sum_(m<=x) g(m)/m.
```
Discard n≤sqrt x trivially and bound the harmonic sum by its Euler product. It follows, uniformly, that the counting sums of f_k are O(x P_A(k)) at scales x comparable to k or k², by Mertens and comparison of the prime products at fixed power-related cutoffs. This gives both upper bounds.

For a matching lower bound, f itself has ≫ x P_A(x) elements in every fixed interval [ax,bx], 0<a<b. To see this write n=mp, with m made from permanently allowed primes and m≤x^(1/4), and p≡1 or 7 mod 8 between ax/m and bx/m. Such p are always allowed by the quadratic character of 2; the prime number theorem in those two fixed classes gives ≫x/(m log x) choices. The large prime factor p is unique. To lower-bound the sum of f(m)/m, take the Euler product on allowed primes p≤x^delta. Under its associated geometric exponents, the mean log m is bounded by sum log p/(p−1)≪delta log x. Choose a sufficiently small fixed delta and apply Markov to retain a fixed fraction of its mass on m≤x^(1/4). Mertens compares its product to the full allowed product through x at bounded loss, giving the claimed lower bound. For the two-edit family restrict to k/2≤u≤3k/4 and take w in a fixed subinterval of [k²/8,k²/4]; use f in each range. They fit the geometric window and avoid even the extra q=k+1 veto, proving the result.

## The upper-wheel correction under Hooley

By [Wirsing's nonnegative mean-value theorem](https://doi.org/10.1007/BF01351892), F(x)=sum_(n<=x) f(n) ~ c x/(log x)^A. The factor 1/2 in c removes the prime 2, and the complementary prime density is 1−A. In the one-edit family the allowed but uncounted-by-f shapes can only have a single P-prime larger than k, with no other odd factor. Their O(k/log k) count is lower order.

For x=t k² with t in a compact subinterval of (0,infinity), decompose the count S_k(x)=sum_(n<=x)f_k(n) by the number of P-prime factors larger than k:
```
 S_k(x)=F(x)+sum_(q in P,k<q<=x) F(x/q)+O(k²/log² k).
```
Any term with two such primes has both in (k,O(k)] and a bounded cofactor; three are impossible for large k. On q<=x/k^epsilon, insert Wirsing uniformly and use Hooley plus partial summation: in theta=log q/log k, the reciprocal prime measure tends to A dtheta/theta away from the endpoint. This yields the integral in B(A) up to 2−epsilon. For the omitted tail, write n=qm with m<=k^epsilon and bound primes by Chebyshev; its contribution is
```
 O( x/log k * sum_(m<=k^epsilon) f(m)/m )
   = O( epsilon^(1−A) x/(log k)^A ).
```
Let epsilon decrease to zero. Together with the F(x) term this proves S_k(tk²) ~ c B(A) t k²/(log k)^A, uniformly away from t=0.

Finally discard w=O(k), and take u>=eta k for a fixed eta>0. Each accepted v=2u−1 contributes S_k(2u²+O(k)) main-order choices. The accepted v have the same leading distribution as f in [1,2k], since extra P primes above k cost only O(k/log k). Partial summation gives sum accepted u² ~ (2/3)c k³/(log k)^A over the whole range, with the truncated lower part vanishing as eta→0 by the unconditional bounds. Multiplying by the factor 2c B(A)/(log k)^A gives the stated constant. The extra cutoff veto O(k²) and the low-end geometric truncations are lower order.
