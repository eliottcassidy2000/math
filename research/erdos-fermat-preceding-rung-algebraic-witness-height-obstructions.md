# Height fences for algebraic Fermat witnesses from preceding rungs

The [archive’s Fermat barrier ledger](../01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md) separates pairwise coprimality and cyclotomic irreducibility from an all-index proof. The [offset-square sieve](fermat-offset-full-square-table-large-sieve.md) treats a second real orientation. Here are two quantitative obstructions to expressing such witnesses from an earlier rung, not assertions that later Fermat numbers have or lack the witnesses.

Write n>=2, 1<=d<=n, X=2^(2^(n−d)), D=2^d. Then F_n=X^D+1. A preceding rung is X+1, so polynomial formulas in it are polynomial formulas in X by translation.

## 1. A second Gaussian orientation must have a large coefficient budget

If integer polynomials A,B satisfy A(X)^2+B(X)^2=F_n and the representation differs from (X^(D/2),1) up to signs and interchange, then
```
sum_j (A_j²+B_j²) >= X−1 .
```
Put E=sum_j(A_j²+B_j²) and G(T)=A(T)^2+B(T)^2−T^D−1. For each j, Cauchy–Schwarz on the coefficient convolution bounds the coefficient at T^j in A²+B² in absolute value by E, so every coefficient of G has magnitude at most E+1. If G is nonzero and G(X)=0, its lowest nonzero coefficient is a nonzero multiple of X, by reducing G(X) divided by the corresponding power of X modulo X. Thus E>=X−1.

If G is identically zero, factor over Q(i):
```
(A+iB)(A−iB)=(T^(D/2)−i)(T^(D/2)+i).
```
The two factors on the right are irreducible over Q(i): a root is a primitive (2D)-th root of unity and its degree over Q(i) is D/2. Neither left factor is constant (its conjugate would be constant too). The leading scalar of each Gaussian polynomial has norm one, so it is a Gaussian unit. This gives only the known orientation. In particular any nontrivial orientation written with s nonzero scalar coefficients must have some coefficient of magnitude at least sqrt((X−1)/s), regardless of its degree. This is an obstruction to a bounded-digit orientation formula; it does not replace the real height fence for the coordinate offset.

## 2. A bounded-height divisor formula also meets a threshold

For a nonzero integer polynomial f of degree r<D and any X as above,
```
gcd(F_n,f(X)) <= ||f||_2^D ,
||f||_2 = sqrt(sum_j f_j²).
```
The integer resultant of T^D+1 and f is nonzero by cyclotomic irreducibility, and its Bézout identity puts that gcd into the resultant. On the D roots z of T^D+1, the average of |f(z)|² is exactly ||f||_2²: the nonzero differences of the exponent indices have absolute value less than D, so their root sums vanish. Apply the arithmetic–geometric mean bound to the resultant's product of values.

Two consequences:

* All prime divisors of F_n exceed 2^(n+2): the order of 2 is 2^(n+1); the prime is 1 mod 8, hence 2 is a square, so the order divides half the prime minus one. Consequently D log₂||f||₂<n+2 guarantees no common divisor at all. This excludes fixed low-height formulas uniformly even if one asks only for a common factor, not a formula for a whole divisor.
* If r>=1, H=max_j |f_j|, and X>=2H+1, then |f(X)|>=X^r/2 by leading-term dominance. Thus whenever f(X) itself is a divisor one needs
```
r·2^(n−d) − 1 <= 2^d log₂||f||₂.
```
For bounded-degree formulas with coefficients bounded by a fixed power of n, it rules out the half-history regime 2^(n−2d)/log n→infinity (assuming r<D). In particular looking back a fixed positive number of rungs within the degree budget cannot give one formula of this type that works at arbitrarily large n. The statement concerns exact polynomial expressions, not arbitrary residues, recurrence-with-branching outputs, or a bound on all factors of F_n.

The five primes 3,5,17,257,65537 remain the only known cases; [PrimePages' Fermat divisor record](https://t5k.org/top20/page.php?id=8) still identifies F_33 as the first undecided index. The missing positive step is an all-index theorem forcing some second orientation or other compositeness witness; neither bound here supplies one.
