# Fixed nonprogression triples eventually fail the cyclotomic unit test

The [prime-clock census through 97](https://github.com/eliottcassidy2000/math/blob/e25f56cffe203a689c85b196d75277b516651614/research/cyclotomic-positive-triple-unit-screen-through-97.md) suggests a uniform statement with exponents allowed to move with q. A fixed-shape version follows just from the roots of a trinomial, with no conjecture on primes.

Fix integers 0<a<b. For primitive q-th roots with q prime tending to infinity, let N_q be the absolute norm of 1+z^a+z^b. If b=2a then N_q=1 for every prime q>max(b,3), by the geometric-series ratio (1−z^(3a))/(1−z^a). If b≠2a, there are positive constants c,C, an explicit computable starting bound depending on a,b, and a number M>1 such that
```
c M^q <= N_q <= C M^q.
```
Consequently each fixed nonprogression triple is a unit at only finitely many prime clocks. This is not a uniform bound on the moving pairs (a,b).

**Proof.** Put P(X)=1+X^a+X^b and list its complex roots alpha with multiplicity. Since P(1)=3, the cyclotomic resultants give
```
N_q = product_alpha |1-alpha^q| / 3.
```
If every root has modulus at most one, the product of the moduli is one, so all have modulus exactly one. Real coefficients then make their multiset invariant under inversion: inversion on the unit circle is conjugation. Hence the monic reciprocal polynomial equals P, requiring b=2a. In the nonprogression case set M=product_(|alpha|>1)|alpha|, so M>1. Each root strictly inside or outside the unit circle contributes a factor tending respectively to 1, or to 1 after dividing by |alpha|^q. For example these normalized factors lie between 1/2 and 3/2 once the corresponding geometric error is <=1/2.

The remaining roots need no Diophantine approximation: if |alpha|=1, the unit complex numbers 1,alpha^a,alpha^b sum to zero, so the latter two are the two distinct nontrivial cube roots of unity. In particular alpha^(3a)=1. For prime q>3a, the order of alpha^q is the same as that of alpha, and |1-alpha^q| is between 2 sin(pi/(3a)) and 2. Taking the product yields the stated bounds. The same observation makes the leading factor periodic in q mod 3a up to an exponentially vanishing relative error.

This concerns norms of explicitly given small algebraic sums: the gap is uniformity when the exponents scale with the clock. It does not prove the complete-graph obstruction for every larger prime.
