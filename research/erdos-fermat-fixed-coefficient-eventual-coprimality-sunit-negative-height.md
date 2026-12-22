# Every fixed skew coefficient has only finitely many exceptional Fermat rungs: S-unit and effective negative-basin bounds

22 December 2026. Extends [Heraclitus's exact arbitrary-b terminal criterion](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md), [Euclid's complementary divisor terminal sieve](https://github.com/eliottcassidy2000/math/blob/7fb36f861c6a1d926be17c9b69b8d7e38db81437/research/euclid-fermat-negative-vieta-divisor-monoid-sieve-density-and-davenport.md), and Parmenides/Hardy's exact unique-index dyadic metric.

**Theorem.** For EVERY fixed integer b>=7 with b=1 mod3, there is an effectively computable N_b such that gcd(D_b(2^(n-1)), F_n)=1 for n>N_b. This is no longer a bounded coefficient catalogue. Moreover the number of exceptional rungs is bounded by an absolute linear function of b, uniformly. For the negative Vieta basins alone, every exceptional n has the effective absolute bound
```
n = O((log b)^2 (1+log log b)).
```
The constants, via the Subspace Theorem and Matveev, are enormous; no practical cutoff is claimed. This does NOT state there are no exceptional rungs, and does not prove the five Fermat primes conjecture. Riemann's strengthened density-one argument for positive basins and Euclid's asymptotically prevalent negative terminals are complementary to this fixed-b result.

## 1. Exact arithmetic reduction and a count of terminal representatives

Use the previously proved Vieta descent for n>=4. A hypothetical common prime q>3 has T=8x, x=2^(n-4), and u=8y, q=1+64xy. In its basin
```
x²+y²−Ixy+x+y=C=(I−b)/64, I>=3,
w_(j+1)=I w_j−w_(j−1)−1.
```
At a positive basin the prior Lucas product argument reduces any proper prime to x=64s³+64s²+bs−1=2^k, s>=1 (both neighbors may be tested). At the axis endpoint the whole quartic is divisible by3 for b=1 mod3 and is greater than3, hence is not prime. Zero basin is impossible by the previous descent theorem. Thus only the positive cubic equation and the negative terminal orbits need be considered.

For a negative basin C=−h, 1<=h<=floor((b−3)/64), I=b−64h. Select a smaller-root terminal with x>=y>=1 and reflected larger root z>=x. Heraclitus's criterion gives
```
(I−2)y²−2y<=h,  xz=y²+y+h.
```
At each h,y there is at most one smaller root x, and these representatives cover every orbit by descent (allowing duplicate descriptions only improves an upper bound). For I>=5 we have (I−4)y²<=h, whence y<=sqrt(b)/(8 sqrt(I−4)). As I ranges in an arithmetic progression of step64, the sum over I>=5 is bounded by
```
sqrt(b)/8 * [1+ integral_0^(b/64) (1+64t)^(-1/2) dt]
    <= sqrt(b)/8 + b/256.
```
At most one admissible I is 3 or4. For it, y²−2y<=h gives y<=1+sqrt(h+1)<=2+sqrt(b)/8. Thus a uniform terminal-count bound is
```
T_b <= b/256 + sqrt(b)/4 + 2.
```
Also the terminal sizes x,y=O(sqrt b), since x²<=xz=y²+y+h and the same estimate bounds y. These are actual integer representatives, not a probabilistic or density assertion.

## 2. Positive basins: a uniform two-variable S-unit count

Let t=8s, f_b(X)=X³+8X²+bX−8 and its three distinct roots theta_i. The polynomial is irreducible modulo3 for b=1 mod3 (test 0,1,2), hence separable and irreducible over Q. In the splitting field K of degree at most6,
```
product_i(t−theta_i) = 2^(k+3).
```
All t−theta_i are algebraic integers, supported only at primes above2. The S-unit rank for this set of primes is at most 2[K:Q]−1<=11 by Dirichlet's S-unit theorem. Two different roots yield the two-variable equation
```
(t−theta_1)/(theta_2−theta_1) − (t−theta_2)/(theta_2−theta_1) = 1.
```
Keep the denominators as fixed coefficients. The variable pair belongs to the product S-unit group of rank at most22. Neither one-term subsum vanishes. By [Evertse–Schlickewei–Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04) the number of such pairs is at most exp(23*12^6), independent of b. Since the first coordinate recovers t, this bounds the number of dyadic solutions s and therefore the number of their n values by the same constant P. It is also an effective finite computation for each fixed b by the irreducible binary cubic Thue–Mahler equation f_b(t,1)=2^(k+3); see [Tzanakis–de Weger's explicit Thue–Mahler work](https://doi.org/10.1515/9783110865950.289). No complete fundamental-unit calculation is assumed.

## 3. Negative basins: rank two suffices for all integer orbit indices

Shift the recurrence by its affine center: u_j=(I−2)w_j−1. Then u_(j+1)=Iu_j−u_(j−1). Put lambda=(I+sqrt(I²−4))/2>1. The exact Binet form, with the two conjugate coefficients c,c' in Q(lambda), is
```
u_j=c lambda^j+c' lambda^(-j), j in Z.
```
The coefficients are nonzero: if one vanished then its conjugate would too, and the sequence would be constant w=1/(I−2), impossible in a negative basin with integer coordinates. A dyadic coordinate gives
```
-c lambda^j - c' lambda^(-j) + (I−2) 2^k = 1.
```
The variable triple is in the rank-2 multiplicative group generated by (lambda,lambda^(-1),1) and (1,1,2). The same ESS theorem bounds nondegenerate solutions by exp(3*18^9), independently of b, I, and the actual terminal.

Degeneracies are also finite without appealing to that bound. Cancellation of the two lambda terms forces (I−2)2^k=1 (at most the single k=0, I=3). Cancellation of one lambda term with the power2 term forces the other lambda term to equal 1 after sign, fixing j uniquely since lambda>1. These contribute at most three extra distinct k. Hence each terminal supplies at most W=exp(3*18^9)+3 distinct exceptional rungs.

Together with the two early rungs n=2,3, the number of exceptional n is at most
```
2 + P + (b/256 + sqrt(b)/4 + 2) W.
```
This is a uniform absolute linear-in-b bound, not a bound on the LARGEST n (the latter is not a consequence of ESS).

## 4. Effective height on the negative-basin rungs

Here a linear form in three real logarithms DOES apply with uniformly controlled heights. From the terminal bounds, w_0,w_1=O(sqrt b) and u_0,u_1=O(b^(3/2)). The Binet coefficients are
```
c=(u_1−lambda^(-1)u_0)/(lambda−lambda^(-1)),  c'=u_0−c.
```
Using the usual height inequalities for products/quotients and sums, h(lambda)<=log b, h(c),h(c')=O(log b). The degrees are at most2, so the absolute real sizes of c,c' and their reciprocals are b^O(1), with absolute effective constants (the logarithm of the magnitude of a nonzero algebraic number is bounded by its degree times its absolute logarithmic height, applied also to its inverse). The same bounds hold for I−2 and c/(I−2).

For j<0 swap c,c' and use J=|j|; consider j>=0. If c<0 then the positive dyadic side is <=|c'|+1, forcing k=O(log b). If j=O(log b), the crude size bound gives k=O((log b)^2). Otherwise c>0 and the leading term c lambda^j is larger than 2(|c'|+1), so j=O(k+log b) using lambda>2. The exact relation gives
```
| (c/(I−2)) lambda^j 2^(-k) −1 | <= (1+|c'|)/((I−2)2^k).
```
If the left side is zero, c'lambda^(-j)=−1, so j=O(log b), already covered. In the nonzero case, [Matveev's explicit linear-form bound](https://doi.org/10.1070/IM2000v064n06ABEH000314) for the fixed-degree positive real algebraic numbers c/(I−2),lambda,2 bounds its logarithm below by
```
−C (log b)^2 (1+log max(1,j,k))
```
for an absolute effectively computable C. The product-of-powers form follows also by applying the logarithmic inequality to the corresponding linear form when the difference is small; if it is not small the desired k bound is immediate. If c/(I−2)=1, omit that logarithm. Combined with the exponentially decaying upper bound, this yields
```
k <= C_1 (log b)^2 (1+log(k+log b)).
```
For b>=7 this implies k=O((log b)^2(1+log log b)): the function x/(1+log(x+log b)) is increasing for x>=1 and evaluating it at a sufficiently large constant times the asserted bound dominates the right hand side. Since n=k+4 this establishes the negative-rung theorem. For fixed b the positive-rung list is effectively finite as above; thus every b in the stated congruence has an effectively computable last exceptional rung.

## Three historical bridges

- [June Collatz/LRC rank-one two-block Baker wall](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe) distinguished the near equality of two exponential rails from the measure statement. Here the Galois-conjugate rail is controlled by a fixed negative terminal, allowing Matveev to act on the actual size.
- [September sign-sensitive Collatz convergent clocks](https://github.com/eliottcassidy2000/math/commit/25b98c5ad601657236b0d9bff3136517a6dd1c6b) retains the near-crossing mark. The nonzero linear-form case above is exactly a marked size crossing; a zero must be handled separately rather than bounded below.
- [July finite Lucas mechanism in LRC height-one universe](https://github.com/eliottcassidy2000/math/commit/188cbbd964ea46fd0a85a4832bcc390536daefd3) isolates which finite mechanism is genuinely exhausted. Here the Lucas-like recurrence is not presumed free of dyadic hits; it is controlled for every index by the rank-two multiplicative group and a real logarithmic height bound.

The effective constants are too large for a direct contest calculation. The useful bridge for the team is a proof of finiteness and a uniform logarithmic height scale for negative rungs, replacing the unbounded 2-adic index search by a real arithmetic constraint. Neither the moving coefficient nor the unrestricted Fermat-prime conjecture is resolved.
