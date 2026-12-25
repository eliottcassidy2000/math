# Prime-index Fibonacci: all four offset banks compressed at every prime power

[Cauchy's two-Pell-gcd compression](https://github.com/eliottcassidy2000/each-problem/commit/6f2fd2bbb94edbb0af26d13c9a04c90863a99a45) handles offset 2. The exact generalization needs no exclusions for primes dividing a new offset discriminant: first construct the polynomial of *distinct trace values*, not a quadratic resultant with doubled roots.

Let m>=7 be an odd prime, N>1 divide F_m, and c be any integer. Define monic trace polynomials
```
C_0(t)=Q_0(t)=2, C_1(t)=Q_1(t)=t,
C_(j+2)=t C_(j+1)-C_j,
Q_(j+2)=t Q_(j+1)+Q_j.
U_0=1,U_1=t,U_(j+2)=t U_(j+1)-U_j,
P_0=0,P_1=1,P_(j+2)=t P_(j+1)+P_j.
```

**Theorem.** In the four banks of indices modulo 4m, the lcm of gcd(N,L_d-c) or gcd(N,F_d-c), over the indicated parity, is respectively the gcd of N with the corresponding integer below:
```
L even: (c²-4) U_(m-1)(c)
L odd:  (c²+4) P_m(c)
F even: Q_m(c sqrt(5))/sqrt(5)
F odd:  C_m(c sqrt(5))/sqrt(5).
```
The last two expressions are integer polynomials in c because m is odd. This includes c=0 and any discriminant-divisibility exception. No factorizations of N or of the offset discriminants are required. The aggregate gcd does not preserve the particular index d witnessing a hit.

## Distinct trace-root proof

For every p^a||N, in an unramified quadratic extension R of Z/p^a, phi and psi=-phi^(-1) are distinct roots of X²-X-1, and phi has exact order 4m already modulo p. These facts, including p not dividing 2*5*m, follow from the prime-index Fibonacci order argument in the linked transfer. In particular the roots x of X^(2m)=1 are exactly the even powers phi^d, while the roots of X^(2m)=-1 are exactly odd powers. They are all distinct modulo p.

For even powers, L_d=x+x^(-1) and sqrt(5)F_d=x-x^(-1); for odd powers, reverse the two traces. For the trace t=x+x^(-1), two x have equal trace exactly when x=y or xy=1; for t=x-x^(-1), exactly when x=y or xy=-1. These identities hold in the residue field, and such pairs yield literally equal trace in R. No other pair collides modulo p, so the polynomial over the distinct traces has unit differences of all roots.

For even x and sum trace, inversion has two fixed points x=±1. The remaining m-1 trace roots are those of U_(m-1), because
```
U_(m-1)(x+x^(-1))=(x^m-x^(-m))/(x-x^(-1)).
```
At the fixed points the omitted traces ±2 are supplied by t²-4. For odd x and difference trace, the fixed points of x -> -x^(-1) are x=±i, with t²+4=0. The remaining m-1 trace roots are those of P_m because
```
P_m(x-x^(-1))=(x^m+x^(-m))/(x+x^(-1))  (m odd).
```
At the fixed points the derivative limit is m times a unit, so no duplication occurs modulo p. For even x and difference trace there are m paired traces and Q_m=x^m-x^(-m) vanishes at each; for odd x and sum trace there are m paired traces and C_m=x^m+x^(-m) vanishes. Monicity and these exact counts identify all four polynomials.

For any given target t, at most one distinct trace factor can be nonunit modulo p. The valuation of the polynomial truncated at a is therefore exactly the maximum truncated valuation of a trace difference; no multiplication of different trace hits artificially adds precision. Substitute t=c or c sqrt(5); the factor sqrt(5) divided out from the odd polynomials is a unit. Taking the maxima prime by prime gives the claimed lcm identities, including ramified *offset* targets without requiring any ramified extension of R.

## Exact obstruction and replay

For a fixed offset, the test is a second unit-clock condition, not simply rank. Away from zero discriminants, the necessary residue tests are
```
L even: ( (c²-4)/p ) = (5/p)
L odd:  ( (c²+4)/p ) = (5/p)
F even: ( (5c²+4)/p ) = +1
F odd:  ( (5c²-4)/p ) = +1.
```
The first two hold because the complementary trace is sqrt(5) times the rational Fibonacci coordinate, hence has the same splitting sign as 5 when nonzero. The last two discriminants are squares of the rational Lucas coordinate by L_d²-5F_d²=4(-1)^d. Thus the field sign in the two Fibonacci banks is cancelled by the sqrt(5) scale; treating all four signs alike would be incorrect. The degenerate trace roots are covered by the distinct-trace polynomials rather than a sign test.

An exact full-bank BigInt replay through prime m=101, all c=-8..8, gave 1,564 agreements of the four compressed gcds with the direct lcm. To evaluate the two sqrt(5)-scaled expressions without extensions, let Q_(2j+1)(c sqrt(5))/sqrt(5)=q_j and similarly C→s_j. Then
```
q_0=s_0=c;
q_1=5c³+3c, s_1=5c³-3c;
q_(j+2)=(5c²+2)q_(j+1)-q_j;
s_(j+2)=(5c²-2)s_(j+1)-s_j.
```

The blind prime ranks m=31,41 begin hitting at genuinely different offsets. Direct full-bank search over all nonnegative offsets until the first proper gcd gives:
- m=31, N=1346269: no proper gcd for c=0..20. First is c=21, gcd(N,L_46-21)=gcd(N,L_78-21)=557.
- m=41, N=165580141: no proper gcd for c=0..67. First is c=68, gcd(N,L_105-68)=gcd(N,L_141-68)=2789.

Sign symmetry covers negative offsets too (index shifts by 2m negate both registers). Neither these thresholds nor the new character filters establish a universal finite offset bank. The correct discriminant sign is only a necessary filter, not membership of the exact trace set. The best next step is a bound on the least nontrivial offset, not conflation of the two independent unit clocks.

## Archive translations

- [Golden paired ideal tower](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/05-knowledge/results/cyclotomic_depth_towers_20261004.md) and [conductor-five zero-inert lane](https://github.com/eliottcassidy2000/math/commit/56fcfe2b97e835e3191830498b74c4c31c7ba185): distinguish the field sign, full order, and two physically named ideal branches.
- [Fixed-offset Pell routing](https://github.com/eliottcassidy2000/math/commit/233700a10d485e10a007c3f15e15c5c336401a5e): a recurrence can compress a family of phase probes while preserving only the aggregate hit set.
- [Mixed-line near-address collision barrier](https://github.com/eliottcassidy2000/math/commit/1c6c6fc37a034dd18383234a3e1d31688f7cce5d): separate literal duplicate roots before charging multiplicity; otherwise aggregate counts are false.
