# A fixed-prime bank cannot repair every center in the corner family

Use the [24a−48 excluded shell](gauss-pollock-center-jump-three-gates.md). Three times the tetrahedral target is H(a)=4aF(a), where F(a)=28a²−18a+35. A replacement center b must divide H(a) and have represented norm Q'=(H(a)−28b³+4b)/(3b).

Fix any finite set S of primes not including 137. There are infinitely many powers of two a for which **no larger S-smooth center b works**. Thus any bank of replacement centers restricted to a finite set of primes avoiding 137 misses infinitely many targets of this form. The prime 137 is used in the proof as an excluded prime of the bank, not asserted to be intrinsically necessary for all approaches.

Take a=2^j with j≡2 modulo lcm(6,{ord_p(2): p∈S and p>3}). Then a≡4 mod 9 and mod every p∈S\{2,3}. Now F(4)=411=3·137. The only odd prime in S that may divide F(a) is therefore 3, and its valuation is exactly one since F(a)≡6 mod 9. Also F(a) is odd. Every S-smooth divisor of H(a) is consequently 2^v or 3·2^v. The only such center strictly between a and 2a is 3a/2. At and above 2a the geometric range fails: 28b³−4b alone exceeds H(a).

At b=3a/2 the whole expression gives
```
Q' = (35a²−144a+292)/9.
```
The numerator is 6 mod 9 because a≡4 mod 9. So the only remaining candidate passes b|H(a) if both small primes are allowed, but fails the full norm-integrality test. The original center was already excluded by the corner fence. This result distinguishes a whole family of center banks from the first-center counterexamples; it does not exclude arbitrary larger b or prove any global Pollock claim.
