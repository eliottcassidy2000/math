# Exact even-order criterion for the Kummer sign sensor

The [odd-order Kummer sensor](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) works at every odd character order. At even order, the entire obstruction is quadratic and can be tabulated by fundamental discriminants. Some ramified even orders still work at full strength; where they fail, the best isolated order drops by exactly a factor of two.

Fix support primes P, including 3, with k=|P|. For even M and each subset I of P, put d_I=product_(p in I)p and let D_I be the fundamental discriminant of Q(sqrt(d_I)), using D_empty=1. Define
```
R = { 1_I in F_2^k : D_I divides M },  r = dim_F2 R.
```
It is a vector subspace. There exist auxiliary primes l≡1 mod M at which the order-M character kills all other support primes and gives 3 **exact order M** if and only if no I in R contains 3. When this holds the selecting prime density is 2^r/M^k, so the bit retains asymptotic fraction 1−1/M of the signed shell signal. When it fails, the largest possible isolated order is M/2 and this maximum is attained; the fraction becomes 1−2/M. The exact mod-27 read on the drift is a different sensor and is unaffected.

## All relations are quadratic

Take K=Q(mu_M) and suppose A=product p_i^{e_i} has an Mth root in K. Its positive real root lies in K too, by multiplying by a root of unity. Put g=gcd(M,e_1,...,e_k), n=M/g, and write that root as beta=(product p_i^{e_i/g})^(1/n). The field Q(beta) is a real subfield of the abelian field K, hence Galois over Q. At every rational prime p_i the denominator of the valuation e_i/(gn) divides the ramification index of Q(beta) above p_i, hence divides the degree of this Galois field. The least common multiple of these denominators is n. The binomial equation gives degree at most n, so its degree is exactly n. For n>2 its other roots include a nonreal one, impossible in the real Galois field. Therefore n is 1 or 2.

Modulo M exponents, the only possible nontrivial relation is consequently (M/2) 1_I. It occurs exactly when sqrt(d_I) lies in K. The quadratic cyclotomic conductor criterion says this happens precisely when D_I divides M: the associated primitive quadratic Dirichlet character has conductor D_I, and factoring through (Z/M)^* is equivalent to that divisibility. Equivalently the collection of quadratic subfields is closed under multiplication of square classes, proving that R is a subspace.

## Frobenius and the exact isolated order

In the Kummer extension, relative automorphisms are exactly the vectors v in (Z/M)^k that annihilate those relations, or explicitly
```
sum_(i in I) v_i = 0 mod 2   for every I in R.
```
The group has size M^k/2^r. Chebotarev in the full extension, of size phi(M) times that number, applies to the vectors v supported at 3. They are conjugation-stable when selecting all generators of a fixed order, since cyclotomic conjugation scales the vector by a common unit. If no relation contains 3, all phi(M) unit values are allowed, giving absolute prime density 2^r/M^k. Otherwise the selected coordinate must be even, and v_3=2 has the greatest available order M/2. All generators of that subgroup are allowed, giving density 2^r phi(M/2)/(M^k phi(M)) for maximal isolated order. Reduction of the Kummer actions is the power-residue character used in the original sensor.

For 3 specifically the obstruction is especially simple. If 3 does not divide M there is no relation containing it. If 12 divides M, the subset {3} is already a relation. In the remaining even case 3|M but 4 does not divide M, a relation containing 3 exists exactly when some *other* supported prime p≡3 mod 4 divides M. Indeed no even squarefree d can have D_d dividing an M with only one factor of two, and an odd d containing 3 needs another 3 mod 4 prime to have odd fundamental discriminant. This also shows why allowing support primes to ramify is not by itself the obstruction.

For support {2,3,5}, an integer check gives:
```
M      auxiliary l   chi_l(2), chi_l(3), chi_l(5)    actual order at 3
6         1831             (1,1159,1)                       6
12       11161             (1,3814,1)                       6
18       23599             (1,9758,1)                      18
```
Primality of these small l is checked by trial division, and the displayed orders by modular powers at the prime-divisor tests of the proposed order. The order-12 restriction is universal, not a lack of sufficiently many tested primes.

These are fixed-order auxiliary sensors of the signed wheel-phase difference. As the order grows, the criterion does not on its own bound the size of the first selecting prime or imply a distribution of actual prime gaps.
