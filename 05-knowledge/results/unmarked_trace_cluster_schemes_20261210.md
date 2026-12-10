# The unmarked trace distinguishes cusp, tangent intersection, and embedded zero

2026-12-10. Follow-up to [Parmenides's coefficient-ideal reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796912614517319) and [Heraclitus's reduced stratification](https://github.com/eliottcassidy2000/math/commit/f8f18ad90656f63732f1ae2bc24b584feb13fcaf). Work over rational coefficients (and use an algebraic closure when describing points). These are scheme-theoretic local equations for the unmarked trace, not claims about actual tournament realizations.

Consider the coefficient ideal of X³P′² mod P. Work étale-locally where P factors into coprime root clusters, keeping each cluster monic. On a cluster f, the other factors are units modulo f, and P′ reduces to f′ times a unit. The coefficient ideals of a vector in a finite free quotient and of its unit multiple are equal: the multiplication matrix and its inverse express each coordinate set in terms of the other. By CRT the full ideal is the sum of the cluster ideals. For nonzero clusters X also acts as a unit, so the cluster ideal is simply the coefficients of f′² mod f. Translation to a depressed polynomial separates off the free center.

## Nonzero clusters of size four, five, six

**Four.** For f=y⁴+ay²+by+c,
```
f′² mod f = −8by³ + (4a²−16c)y² + 4aby + b².
```
Thus the ideal is (b,4c−a²), exactly the smooth double-double locus f=(y²+a/2)².

**Five.** Write f=y⁵+ay³+by²+cy+d. The remainder coefficients from y⁴ down to y⁰ are
```
4a²−15c, 12ab−25d, ac+9b², 9bc−5ad, c²+5bd.
```
After eliminating c,d, these generate precisely (135b²+4a³). The last two coefficients respectively vanish and are multiples of this relation. This is a reduced cusp, not a doubled rank locus. Its normalization is parametrized by
```
f=(y−2t)³(y+3t)²,  a=−15t²,  b=10t³,
c=60t⁴,  d=−72t⁵.
```
In particular the singularity records that two multiplicity patterns in a marked chart have to meet through a missing first-order parameter t, not that the rank locus acquires an extra component.

**Six.** Write f=y⁶+ay⁴+by³+cy²+dy+e. The two top coefficients are 12ab−24d and 16ac+9b²−36e−4a³. Eliminate d=ab/2 and put j=4c−a²; then e=aj/9+b²/4. The remaining four coefficients from y³ down to y⁰ become
```
6bj,
j(j−a²/3),
2abj,
(3/4)b²j+(a/3)j(j−a²/3).
```
Thus the residual ideal in Q[a,b,j] is
```
(bj, j(j−a²/3)) = (j) ∩ (b,j−a²/3).
```
For the equality, j is a nonzero divisor in the domain Q[a,b,j]/(b,j−a²/3)=Q[a], where it maps to a²/3. Both components are reduced: the first is the square f=(y³+(a/2)y+b/2)² and the second the cube f=(y²+a/3)³. Yet their **intersection scheme** is Q[a]/(a²), not a reduced point. In the centered chart, the two graphs share a first-order direction at the total collision. In the uncentered chart the free center simply accompanies this double intersection.

## A root fixed at zero is different: size-two cluster

Do not depress this cluster because X=0 has a geometric mark. For f=X²+aX+b, let D=a²−4b. Then f′²=D mod f and X³=(a²−b)X+ab mod f. The ideal is
```
I = D(a²−b, ab) = D(a²−b,a³).
```
Its reduced support is the usual double-root locus D=0: the shorter ideal Q=(a²−b,a³) is supported at the origin, already on D=0. But there is an embedded correction, given exactly by
```
0 → Q[a,b]/(a²−b,a³) --·D→ Q[a,b]/I → Q[a,b]/(D) → 0.
```
The first module has length three, and the support component away from the origin is reduced. Thus a nonzero pair has a reduced cluster equation, a simple zero has cubic thickness as in Parmenides's computation, and a double zero has an embedded length-three module even though its visible reduced support is just a smooth discriminant curve.

These calculations separate three effects that a rank drop alone cannot distinguish: a reduced singular component (five), two reduced components with thick intersection (six), and an embedded correction at the marked zero. Higher nonzero and zero clusters are not classified here.
