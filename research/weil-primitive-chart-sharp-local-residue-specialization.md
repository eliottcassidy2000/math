# A finite unit chart attains its exact local residue degree in an integral number field

Let A(t) be a nonconstant monic integer polynomial. A finite collection of monic unit tests can be multiplied into A; asking that A(θ) be a unit is equivalent to asking that each factor be a unit. Fix a prime p and a monic irreducible g∈F_p[t] of degree f with gcd(g,A mod p)=1. There is an algebraic integer θ with a positive real embedding such that:
- A(θ) is a unit, hence every factor test survives at every finite place;
- Q(θ) has a unique prime over p, its residue degree is **exactly f**, and θ has residue minimal polynomial g there.

Consequently the least possible residue degree at p for the finite chart is exactly the least extension degree over which the reduced polynomials have a simultaneous nonvanishing point. This extends [Euler's exact local dyadic Petersen horizon](https://github.com/eliottcassidy2000/math/blob/321b27ae01db8546b70d2511d4cc1dd5b6352612/research/petersen-truncated-frobenius-orbit-exact-dyadic-degree.md) to an attaining number field, with no claim that the resulting **global field degree** is minimal. The construction also handles any finite list of specified primes simultaneously, as explained below. It does not handle the whole infinite Frobenius orbit.

## Construct one irreducible polynomial

Choose a monic integral lift G of g. The class of g in the finite ring F_p[t]/(A mod p) is a unit. Choose D a sufficiently large multiple of its order, so g^D≡1 mod A mod p and Df−deg A>f. Put H_0 equal to any monic integral lift of the quotient (g^D−1)/(A mod p). Thus P_0=1+A H_0 is monic of degree Df and reduces to g^D.

The remainder of P_0 modulo the monic G has all coefficients divisible by p. Modify H_0 by pK, with deg K<f. In the residual field F_p[t]/(g), the class of A is invertible, so choose K to make
```
P(t)=1+A(t)H(t) ≡ p   mod (G(t),p²).
```
Here H=H_0+pK initially. Adding an integer multiple of p² to H preserves both reduction conditions and its monic degree. Fix a positive integer x with A(x)>0 and choose that multiple negative enough that P(x)<0. Then P has a positive real root because it is monic and tends to +∞ on the right. For any root θ, A(θ)H(θ)=−1, so the unit property is immediate.

To show irreducibility over Q_p, a hypothetical nontrivial monic factorization has coefficients integral over Z_p (indeed in Z_p), and both factors reduce to positive powers of g. Therefore their remainders mod G are both divisible by p, so the product remainder is divisible by p². This contradicts the specified remainder. Consequently P is irreducible both over Q_p and over Q, and there is exactly one prime above p in Q(θ).

## The exact ramification and degree

Normalize the extension valuation so v(p)=1. The residue of θ satisfies g, so v(G(θ))>0 and the residue degree is at least f. In the G-adic expansion of the monic degree-Df polynomial P the leading term is G^D. All lower coefficient polynomials are divisible by p, since P mod p is g^D. The constant coefficient polynomial is p mod p², so its value has valuation exactly one; terms of positive G-degree below D all have valuation strictly above one. The valuation of the leading term must therefore equal one, which gives v(G(θ))=1/D. The ramification index is at least D (indeed divisible by D). The local degree is Df, so both bounds are equalities. In particular the residue contains exactly the prescribed f-degree point.

## Simultaneous finite prescriptions

For each prime p on a finite nonempty list choose its own g_p and f_p as above, and let o_p be the order of g_p mod A in characteristic p. Choose one large polynomial degree T divisible by every f_p o_p. Now use D_p=T/f_p in the local prescription at p, so all monic H polynomials have the same degree T−deg A. Combine the resulting coefficients modulo the distinct p² by the integer CRT and make the constant term sufficiently negative as before, using a multiple of the product of those p². The same irreducible P has the prescribed residue degree f_p and exactly one prime over each named p. Thus any finite number of local minima is attained at once, keeping all unit tests valid globally.

## A quartic check

For A=t(1+t²), p=2 and g=t²+t+1, one can take H=t−2. Then P=1+t⁴−2t³+t²−2t has P(1)=−1, reduces to g², and has remainder −2(1+t) modulo G=t²+t+1, equal to 2 times a unit in the residual field. That unit remainder suffices for the same irreducibility and valuation argument. Its positive real root attains f=2 at its unique prime above 2, in contrast to [the smaller cyclotomic binomial construction](https://github.com/eliottcassidy2000/math/blob/e63b9232a1e58cf33d2aba134b5a584ac2420b4a/research/weil-frobenius-binomial-truncation-exact-residue-degree.md), which need not have a real embedding. Every even-power binomial still rules out a **totally real** specialization by the norm test. There is no conflict: one real embedding is not total positivity.

The [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) supplies the second digit modulo p²; the [period versus cokernel distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates the residue order from global degree; and the [common lift discipline](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) puts all unit conditions in one product rather than specializing them independently. This is finite base change, not arithmetic Frobenius descent.
