# Sharp pencil-sector averages in degree six

This extends the [quartic support-point calculation](https://github.com/eliottcassidy2000/math/blob/ab5192a3443f692c69123a8dc7b84ce05eb0aa16/research/weil-bsd-pencil-sector-degree-budget-sharp-quartic.md) and uses the [named sector interpretation](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md). Let a fixed affine point on a smooth rational Weierstrass cubic have K=Q(x,y) of degree six. To a rational pencil direction ℓ assign e(ℓ)=[K:Q(ℓ(x,y))]. The common-sector passing mean for that pencil, averaged harmonically over good primes, is e(ℓ)/6. Kernel fractions can be bounded this way only after the same-point arithmetic sector comparison is available.

**Exact formula.** For s distinct equally weighted directions the highest possible average is 1/2 if s=1, and
```
1/6 + 1/(2s)   for s≥2.
```
More precisely, for any degree-six point its nonprimitive directions consist of at most three directions of relative degree two, or at most one of relative degree three together with at most one of relative degree two. These alternatives are genuinely different and both are realized.

## Why the two types cannot be freely combined

The cubic fiber bound gives e∈{1,2,3}. Relative degree three means the pencil value generates a quadratic subfield. Two distinct quadratic subfields of K would generate a quartic subfield, impossible because 4 does not divide 6. Two directions valued in the same proper subfield are impossible as well, since solving their two independent linear equations would put both x and y in that field. Thus at most one pencil has e=3.

A pencil with e=2 gives an involution of K fixing its cubic field of values. Distinct exceptional directions give distinct involutions, again by solving the two equations. The order of Aut(K/Q) divides six by the fixed-field theorem. If there are at least two involutions, the group must have order six and be nonabelian, so K/Q is Galois with group S₃. There are at most three involutions in this case. Furthermore a pencil fixed by a transposition has zero projection to the sign eigenspace: use the operator
```
A(z) = (1/6) Σ_(g∈S₃) sign(g) g(z).
```
Two such independent pencils imply A(x)=A(y)=0. On the quadratic subfield fixed by A₃, A is projection onto its nonrational line; it is nonzero on every nonrational element of that field. Consequently no linear pencil on this point can have e=3 whenever two have e=2. This is a simultaneous-field restriction, stronger here than merely counting conjugate collisions.

If there is an e=3 direction, at most one more direction contributes one unit of excess over e=1. Otherwise there are at most three excess units, from three e=2 directions. This proves the asserted average bounds and shows that **any four distinct rational directions include a primitive one**.

## Exact examples in ordinary Weierstrass coordinates

*For s=1 or 2:* take a³=2 and P=(a,√3) on y²=x³+1. The cubic and quadratic fields have compositum degree six. The y-pencil has e=3, and the x-pencil has e=2. This gives 1/2 and 5/12 respectively.

*For any s≥3:* let a,b,c be the three roots of t³−2 and put P=(a−1,b−c) on
```
y² = x³−3x−4.
```
We have a+b+c=0, ab+bc+ca=0, so (b−c)²=−3a². The right-hand side at x=a−1 is also −3a². The curve is nonsingular since 4(−3)³+27(−4)²=324≠0. The two coordinates recover a and b−c, and a+b+c=0 then recovers b,c; the splitting field has degree six (irreducibility and nonsquare discriminant of t³−2). The three directions x, x+y and x−y have values a−1, −2c−1 and −2b−1, respectively. Each generates a cubic subfield, and all other directions are primitive by the proved exclusion. A menu containing those three attains 1/6+1/(2s).

The [fixed-embedding collision budget](https://github.com/eliottcassidy2000/math/blob/cb0729472bf617975a04e99a881db728daa27935/research/hadamard-bsd-primitive-pencil-linear-bank.md) gives a general linear menu; the [cubic triple-fiber bound](https://github.com/eliottcassidy2000/math/blob/67dead462e304ce657bdba837b35514ce2471286/research/nemenyi-bsd-cubic-pencil-one-exceptional-triple-direction.md) constrains its projection degrees; the sign projection here keeps the additional Galois representation that a count of pair collisions loses. This is a fixed-point sector theorem, not point realization or rank equality.
