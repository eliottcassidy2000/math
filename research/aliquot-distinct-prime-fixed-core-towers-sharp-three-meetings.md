# Distinct prime drivers raise the fixed-core aliquot meeting cap from two to three

Let s(n)=σ(n)−n. Fix arbitrary cores c,d≥1 and distinct primes p,q with p∤c and q∤d, and allow exponents e,f≥0. Then the two towers c p^e and d q^f have at most **three** common one-step targets, and all three can be genuine meetings of distinct sources. This answers the distinct-driver question from the [same-prime two-meeting result](https://github.com/eliottcassidy2000/abstract-structures/blob/882aef47481bb01c90f2dc45a6411b8c7f7d96ab/concepts/guarded-computation/collatz-nine-eight-spill-stable-reverse-tree-and-aliquot.md). It transfers an exact finite receipt, not the density of a Collatz compiler.

Indeed let A=pσ(c)−(p−1)c>0 and B=qσ(d)−(q−1)d>0. Multiplicativity gives
```
s(c p^e)=(A p^e−σ(c))/(p−1),
s(d q^f)=(B q^f−σ(d))/(q−1).
```
Meeting is equivalent to
```
(q−1)A p^e − (p−1)B q^f = (q−1)σ(c)−(p−1)σ(d).
```
If the right side is zero, valuations at the two distinct primes fix both exponents, giving at most one meeting. Otherwise swap sides if needed to make it positive, and apply [Scott–Styer, Theorem 3](https://arxiv.org/pdf/1102.4834#page=8), which allows arbitrary coefficient gcd and nonnegative exponents for this fixed-sign difference. Each tower's output increases strictly with the exponent, so the three solutions really bound distinct targets.

**Sharp aliquot example.** Take c=3, p=2, d=1, q=5. The equation becomes 20·2^e−5^f=15. Its three meetings, with distinct sources in every row, are
```
(e,f)  sources    common s
(0,1)  3,5        1
(1,2)  6,25       6
(5,4)  96,625     156
```
The last is s(96)=252−96=156 and s(625)=781−625=156. The theorem rules out any fourth, even in the full infinite towers. This witness allows exponent zero, exactly as the same-prime question does; no claim is made about sharpness if both exponents must be positive or both cores must exceed one.

## A two-solution guard worth compiling before the global bound

Define normalized leading coefficients U=(q−1)A,V=(p−1)B, and write D=U p^e−V q^f. For two matches with e'>e and f'>f, their difference gives
```
U p^e(p^(e'−e)−1) = V q^f(q^(f'−f)−1).
```
Therefore q^(f'−f)≡1 mod p^(max(0,e+v_p(U)−v_p(V))) and p^(e'−e)≡1 mod q^(max(0,f+v_q(V)−v_q(U))). These are separate exact congruence guards on the two clocks; even a shared return of both guards does not certify a target. In the example the first pair uses the small (e,f)=(0,1) corner; the third survives the deeper multiplicative orders and the actual integer difference.
