# Density of the all-prime elliptic joint-ramp shifts

Use the [three-nonsquare shift classification](https://github.com/eliottcassidy2000/math/blob/12fc97a65d93fa07ea0de95e8b771cb94b711729/research/riemann-gilbreath-elliptic-joint-ramp-shift-classification.md) for the arguments X, 10−X, X+4s, with s an even signed shift. Put m=2s+5. There are no negative passing shifts: at s≤−4, |m|≡3 mod 4 and thus has a prime divisor 3 mod 4; at s=−2 the prime 3 test fails.

For positive shifts at most S their number is asymptotic to
```
 (504/(5525 sqrt(2))) · Product_{p ≡ 3 mod 4} sqrt(1−p^(−2))
                     · S/sqrt(log S).
```
Equivalently, exactly a limiting fraction 504/5525 of positive m made solely of split primes p≡1 mod 4 pass the fixed local bank.

## Arithmetic of the relative fraction

At each local test substitute X+2m−10 for the third expression. For split p the eventual distribution of m mod p is uniform over all p residues; for inert p it is uniform over the p−1 units. The eight accepted residue counts and denominators are:
```
 p               3   5   7   11   13   17   19   23
 passing         1   3   3    8   12   14   18   22
 denominator     2   5   6   10   13   17   18   22
```
These counts multiply to the stated fraction. The test includes zero as a square, so all requested nonsquares are nonzero. For example at split prime 5 the accepted m residues are 0,2,3, while at inert prime 3 only m=2 passes. Uniform on p units instead of all residues at 5 would change the result.

## Why the fixed-prime limits are independent

Let f(m) indicate that all prime factors of m are 1 mod 4. Its Dirichlet series F satisfies
```
 F(z)^2 = ζ(z) L(z,χ4) (1−2^(−z)) Product_{p ≡ 3 mod 4}(1−p^(−2z)).
```
The [Selberg–Delange method](https://arxiv.org/abs/2010.12929), with exponent 1/2 and L(1,χ4)=π/4, gives
```
 sum_{m≤x} f(m) ~ 1/sqrt(8) · Product_{p ≡ 3 mod 4} sqrt(1−p^(−2)) · x/sqrt(log x).
```
For the fixed odd modulus Q given by the eight primes, the f-supported integers coprime to Q are equidistributed on its unit classes. Indeed for a nonprincipal character χ modulo Q, the squared twisted Euler product has factors L(z,χ)L(z,χχ4) times a holomorphic factor in Re(z)>1/2 from the inert primes and the Euler factor at 2. Neither character is principal, since Q is odd. The classical zero-free regions for these fixed Dirichlet L-functions give the Selberg–Delange region for the root fixed by its Euler product. Its zeta exponent is zero and its character sum is o(x/sqrt(log x)). For the principal character the leading constant is the unrestricted constant times the factors (1−1/p) for the split primes dividing Q.

To restore nonunits, write m=D u, where D is supported on the split primes in Q and u is coprime to Q. A fixed D contributes a fraction (1/D)·Product_{split p|Q}(1−1/p) of the principal asymptotic. The fractions sum to one; their tails can be controlled by restricting D≤sqrt(x) and using the x/(D sqrt(log x)) bound there, and by Rankin's inequality on sum_{D>sqrt(x)}1/D for the rest. Hence the valuations at the finitely many split primes are independent geometric variables with mass (1−1/p)/p^j. Given these valuations, the remaining nonzero residues are independently uniform via the unit-class count. In particular a split prime has mass 1/p at zero and 1/p at each nonzero residue; an inert prime never has zero residue. This proves the product law and its constant. Finally m≤2S+5, with m≡1 mod 4 automatic, yields the displayed shift asymptotic.

A sieve through m=5,000,000 gives 416,096 integers with the split-prime restriction and 38,418 passing the bank, a fraction about 0.09233 versus the limit 0.09122. This counts shifts whose Paley phase tests have a common solution at every prime through CRT. It does not count simultaneous actual consecutive-prime ramp occurrences.
