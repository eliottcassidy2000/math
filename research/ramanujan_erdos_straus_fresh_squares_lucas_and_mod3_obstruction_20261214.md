# Fresh square Type II rows: a Lucas branch and the numerator-four obstruction

Use the [fixed full-prefix criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md). For row Y, set D=mY−1, L=lcm(mv−1:1<=v<Y), and g=gcd(D,L). The class p≡1 mod mL reaches Y as its first scaled Type II row exactly if a coprime pair a,c satisfies ac|Y and g|a+c. Here are opposite answers for two fresh-square mechanisms.

## For m=4, no terminal modulus of the form 3 times an odd square

Suppose D=3h² with h odd and Y>1. Then Y=(3h²+1)/4 is odd, coprime to 3, and g is divisible by 3 from row v=1. For every prime ell|Y, the congruence (3h)²≡−3 mod ell makes −3 a square. As ell is odd and not 3, this gives a nontrivial cube root of unity modulo ell (use (sqrt(−3)−1)/2), hence ell≡1 mod3. Every positive divisor of Y is therefore 1 mod3, whereas 3|a+c would be required. Thus this terminal modulus cannot occur in the fixed +1 prefix class.

In particular, a fresh exact prime square q² in D for m=4 would require D=3q²: the least positive multiplier taking q² to −1 mod4 is 3, and any larger admissible multiplier would leave the smaller multiple in the prefix. The conclusion also excludes every D=3q^{2j} with q odd, regardless of freshness. This does not exclude arbitrary terminal squares outside the chosen prefix class.

## For m=5, the minimal-sum, full-product branch is exactly Lucas

Take a prime q>5 and D=q² with Y=(q²+1)/5 an integer. The least positive multiplier taking q to −1 mod5 is at most 4, so a multiple of q occurs before q². Hence q|L, while q² is absent by strict inequality of earlier moduli, so g=q. In the subfamily ac=Y and a+c=q, put d=|a−c|. Then
```
q²−5d²=4,     a,c=(q±d)/2.
```
Conversely any positive integer solution with q prime >5 yields positive coprime a,c; their gcd divides q and both are smaller than q.

For completeness the transformation (q,d)↦((3q−5d)/2,(3d−q)/2) preserves the equation and the same-parity condition. At d>=1 it decreases q, keeps d nonnegative, and reaches (2,0). Its inverse generates (L_{2r},F_{2r}) for r>=0, where L and F are the ordinary Lucas and Fibonacci sequences: either check the two-step recurrence or use the conjugates of the golden ratio. If n=2r has an odd factor t>1, write n=dt with d even. Then L_d divides L_n by the factorization U^t+V^t of the sum of two odd powers, with U,V the conjugate d-th powers of the golden ratio; the quotient is a symmetric integer polynomial in U,V. Since 1<L_d<L_n, primality forces n to be a power of two. Precisely this branch is therefore parametrized by the **prime terms** L_{2^j}>5. The recursion along these indices is Q↦Q²−2 starting at L_2=3; the first larger prime terms are 7 and 47, giving Y=10 and Y=442. The [archive’s Lucas summand graph](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md) observes L_n=F_(n−1)+F_(n+1): these are exactly the pair (c,a) here, since their difference is F_n. The summand type has become a divisor/congruence certificate, not just a shared numeral. No infinitude of prime Lucas terms is used or asserted.

## Verified prime witness at Y=10

For m=5, q=7, a=5, c=2, the prefix L is 675098424. The prime p=135019684801 satisfies p≡1 mod 5L and 5+2p≡0 mod49. The actual identity is
```
5/135019684801
 = 1/27555037715 + 1/1350196848010 + 1/1488189002783586907886.
```
Exact replay: trial division of p through floor(sqrt(p))=367450, both congruences and the cross-multiplied reciprocal identity. In the Type II coordinates the p-scaled rows are 10 and 11022015086, and p does not divide the first denominator 27555037715. The common prefix excludes every smaller row. This proves a genuine fresh-square first hit for numerator five while the same square mechanism is impossible for numerator four in this fixed prefix class. It does not settle Erdős–Straus.