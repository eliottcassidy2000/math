# Zsigmondy's missing new prime and the marked S6 exchange

For a prime q dividing 2^m-1, being primitive at exponent m is
equivalent to ord_q(2)=m. The [classical Zsigmondy application](https://arxiv.org/pdf/1405.4374#page=4)
for base 2 has its only exception for m>1 at m=6. There
```
63 = 3²·7,    ord_3(2)=2,   ord_7(2)=3,   ord_9(2)=6.
```
The cyclotomic contribution Phi_6(2)=3 is not a new prime: it is a
new power of the prime first seen at exponent two. The old primes also
retain the *joint* period: CRT gives ord_21(2)=lcm(2,3)=6.
So neither the total period nor the appearance of new multiplicity
should be confused with the appearance of a new prime label.

## An exact six-point dictionary

Take the order-two orbit of 1 under doubling mod 3 and the order-three
orbit of 1 under doubling mod 7. Their disjoint union, padded by one
fixed point, has six points with cycle type (2)(3)(1). Their Cartesian
product has six points too; simultaneous doubling is one 6-cycle by
CRT. The orbit of 1 mod 9 gives a second concrete realization of that
same six-cycle. In either product or prime-power realization the period
belongs to an individual six-point orbit; in the disjoint read it is
only the lcm of two shorter periods.

The [outer automorphism of S6](https://webspace.maths.qmul.ac.uk/r.a.wilson/MAS428-2007/notes2.pdf)
exchanges exactly these two order-six classes. Indeed the cube of a
6-cycle is a product of three transpositions, but the cube of a
(2)(3)(1) permutation is a single transposition. An automorphism
commutes with cubing and the exceptional automorphism interchanges
those two involution classes. Since the two displayed classes exhaust
the order-six possibilities, the exchange follows. For the chosen
abstract cyclic subgroup this preserves order of every power, but not
its decomposition into point orbits.

## How far this transfers to the actual prime wheel

In the [18,540,463 wheel replay](https://github.com/eliottcassidy2000/math/blob/6f02b727159e5dd9bd94004cca99d72583919997/research/hardy-gilbreath-wheel-seven-fold-fiber-and-S6.md),
the original two holes had least prime divisors 5 and 7. The four
added holes have least prime divisors 11,101,7,5, respectively. Thus
two new holes reuse old prime names, as exponent six reuses a prime
at a higher multiplicity. But two new prime names appear as well, and
the winning fold still pays zero. Novelty in the wheel register does
not enforce payment in the fold register.

This is a dictionary between three marked views, not an identification
of the tower step with a wheel map. In particular, the S6 exchange
reverses; the unmarked absolute-difference read need not. And Zsigmondy
at dyadic exponent 2^j only asserts that the corresponding Fermat
factor brings a new prime, not that it brings two: every prime divisor
of that Fermat factor already has the primitive order 2^j.
