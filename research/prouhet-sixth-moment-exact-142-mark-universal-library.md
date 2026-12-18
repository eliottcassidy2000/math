# The sixth-moment universal Prouhet library needs exactly 142 marks

This closes the 142-or-144 bracket in the [degree-three through seven checkpoint](prouhet-sharp-cubic-moment-24-mark-library.md). An integer radix sees a shared **linear** root modulo a prime, not merely a prime dividing a resultant.

Put A={−50,−38,−13,−7,24,33,51}, the size-seven ideal symmetric solution in [Borwein, Lisoněk and Percival, §1.2](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf). Use the signed switches
```
P(x)=sum_{a in A} (x^(51+a)−x^(51−a)),
V(x)=product_{s in {1,23,31,41,47,103,107}} (x^s−1).
```
The first has 14 marks and vanishes to order at least 7 at 1: odd moments 1,3,5 of A vanish and even ones agree with its reflection. The seven steps of V have 128 different subset sums, so V has 128 marks. Its span is 353; we do not claim span optimality. Translating V past P creates disjoint writable supports: the extra factor is a power of the radix and the trimmed divided response of P has constant coefficient 1.

Write F=P/(x−1)^7, monic of degree 95. The divided large response is a product of [s]_x=1+x+...+x^(s−1). The exact resultants (via the determinant of multiplication by [s]_x on Z[x]/(F)) are
```
s       23    31     41      47       103            107
sqrt R   1    61    409     563   7454933      166295119
```
Each nontrivial square root is prime, differs from s, and is not 1 mod s. A common prime divisor p of F(b) and [s]_b divides the resultant. But for all these p, [s]_b=0 forces b to have order s in F_p*, impossible. Thus gcd(P(b),V(b))=(b−1)^7 for every integer b≥2. The accompanying JavaScript checks both supports, the integer quotients, all six determinants and primality.

**Lower bound.** Some switch Q must have Q(−1)≠0, otherwise all divided jumps retain the factor b+1. Since (x−1)^7 divides Q, its nonzero Q(−1) is divisible by 128; this forces at least 128 unit marks. A single stencil cannot suffice: its divided response would take absolute value 1 at every b≥2 and hence equal ±1 as a polynomial, but ±(x−1)^7 has inadmissible coefficients. Each other nonzero stencil needs at least seven marks on each sign by Newton identities, for a total lower bound of 142.

**Transfer rule.** For any small divided stencil F and candidate prime step s, only resultant primes p=s or p≡1 mod s need testing; all other primes cannot realize the root as an integer radix. This precise local comparison clears a digit-response obstruction, not the cancellation on actual primes required by the Hardy–Littlewood triangle deficit.
