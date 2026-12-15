# Why 60 and −1/12 can both be exact without meaning the same thing

This note separates three finite cutoffs in the older [divisor braid](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/arithmetic_braids_20260917_divisors.md), the [seven-sheet deck packing model](https://github.com/eliottcassidy2000/math/blob/11bc52055d5465ca8d0241d34d396eff346d1352/research/deck-seven-sheet-sharp-universal-sixty.md), and symplectic Euler characteristics. The identity between the two arithmetic views below is exact. No map is asserted from deck orientations to symplectic groups, and none of the cutoffs proves that there are only five Fermat primes.

## 60 is singled out by the braid and a totient mark

The archive counts nontrivial proper divisors D, nontrivial proper squarefree divisors S and proper prime divisors P. Its equality D=S+P holds exactly for a prime, a prime cube, or p²qr with three distinct primes. The smallest member of that last family is 60=2²·3·5, with (D,S,P)=(10,7,3). In fact **60 is the unique composite braid solution with totient 16** (17 is the prime solution). A prime cube cannot have totient 16, since its squared prime factor would require p=2 and then the totient is 4. For p²qr the equation is p(p−1)(q−1)(r−1)=16. It forces p=2 and {q−1,r−1}={2,4}. Within the composite braid, the two Fermat primes 3 and 5 and the repeated prime 2 are therefore forced, not chosen after seeing 60.

More generally an integer has a power-of-two totient iff its odd part is a squarefree product of Fermat primes. For v_2(N)=2, write N=4a with a odd. Then

    phi(N) = 2^s  iff  s−1 = sum of distinct 2^j with F_j=2^(2^j)+1 prime.

For the forward implication an odd prime r dividing N cannot occur more than once, and r−1 is a power of two. If its exponent had an odd divisor >1, the corresponding sum of odd powers would factor r, so the exponent is itself dyadic. The converse is direct multiplication of the totients. Binary uniqueness gives a bijection, not just a bound. The five known Fermat primes account for every exponent s=1,...,32. There are exactly five Fermat primes **iff** this v_2(N)=2 image contains precisely those 32 powers. That is a rephrasing of the open problem, not a new way to exclude a larger index.

## The same Fermat prime filter in zeta denominators

Write m=2^k with k>=1. By [von Staudt–Clausen](https://dlmf.nist.gov/24.10) and zeta(1−m)=−B_m/m, an odd prime r occurs in the reduced denominator exactly when r−1 divides m. Division by m introduces no odd prime. Thus the odd denominator support of zeta(1−2^k) is **exactly the set of Fermat primes F_j with 2^j<=k**. In particular the first appearance indices k of the five known primes are 1,2,4,8,16. If a next Fermat prime exists its first possible appearance is k>=32. The totient exponent bits and the Bernoulli denominator filter select the same primes for different exact reasons.

By [Harder's Euler-characteristic formula](https://api.algebraicgeometry.nl/Article/21292/2025-6-023.pdf), zeta(1−2g) is the ratio of consecutive orbifold Euler characteristics for Sp_(2g)(Z) and Sp_(2g−2)(Z), taking the rank-zero value as one. Therefore the odd denominator filter is also a statement about *ratios* of group Euler characteristics. At g=1 it gives −1/12. This uses the orbifold/group Euler characteristic; it is not the ordinary Euler characteristic of the coarse moduli space.

## A finite symplectic index absorbs that zeta denominator in every rank

A symplectic basis in dimension 2g over F2 begins with a nonzero vector (2^(2g)−1 choices) and a partner pairing to one (2^(2g−1) choices); the orthogonal complement carries the next basis. Therefore the index of the standard embedded subgroup Sp_(2g−2)(F2) in Sp_(2g)(F2) is

    I_g = 2^(2g−1)(2^(2g)−1).

The [tangent-number identity](https://dlmf.nist.gov/24.15#ii) now gives

    2 I_g zeta(1−2g) = (−1)^g T_(2g−1),

where T_(2g−1) counts alternating permutations of length 2g−1. In ranks one and two the data are I_1=6, T_1=1, zeta(−1)=−1/12 and I_2=120, T_3=2, zeta(−3)=1/120. In particular 60 is I_2/2 and 60 zeta(−3)=1/2. This normalization is explained by the tangent-number identity, not by any similarity of diagrams. The deck model's 60 has its own explanation, namely the least common multiple of the required local scaling divisors in that capacity model. A fun coincidence can be sharpened to two theorems without identifying their mechanisms.
