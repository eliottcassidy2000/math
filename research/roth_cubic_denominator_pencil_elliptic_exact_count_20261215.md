# An elliptic curve counts the unit denominators for one fixed Roth root gate

For the [fixed split cubic](https://github.com/eliottcassidy2000/math/commit/1c5142dc2d80f5c28537934833719c3172b9aec0) f=(t−1)(t−2)(t−3), the numerator floor has a one-dimensional quadratic denominator space. Increasing the denominator cap by one gives the pencil
`Q_c(t)=4t²−12t−1+c f(t)`.
Although no finite rational menu works at that floor on all good primes, the number of admissible members over each residue field can be counted **exactly by an elliptic curve**.

## A closed point-count formula

Homogenize Q_c as a projective cubic. Its discriminant is
`D(c)=4c⁴−48c³−1331c²−2976c+2560`.
It is squarefree over Q: the Euclidean remainders of D and D' modulo 5, disregarding units, can be taken as (ascending coefficient order) (3,4,4), (4,1), and (1). Let E be the smooth projective model of y²=D(c). It has genus one and two rational points over c=∞ because the leading coefficient is 4. Exclude finitely many primes, including primes of bad reduction and those for which c=0 or c=−1/6 is a repeated-root parameter.

Then the exact number G_p of c∈F_p for which Q_c has **no root on the unit torus** is
```
G_p = #E(F_p)/3 + 1_{(10/p)=−1} + 1_{(142/p)=−1}.
```
In particular it is p/3+O(√p) by [Hasse's bound](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1). The count includes c=0 if it works.

## Why the elliptic curve appears

Use the degree-three rational map t ↦ c=−Q₀(t)/f(t) on the projective line, where Q₀=4t²−12t−1. All three poles t=1,2,3 are simple and rational. Each non-pole t in P¹(F_p) contributes once to a finite parameter c, so the sum of the projective fiber cardinalities over finite parameters is p−2.

Put Z=# {c∈F_p : D(c)=0} and S=Σ_c χ(D(c)). At any of these Z simple branch parameters the projective cubic has a unique double root and one other simple root, both rational. Among the remaining parameter values, let A_0,A_1,A_3 count fibers with the indicated numbers of rational roots. The discriminant distinguishes a transposition from the two even cycle types. Thus
`A_1=(p−Z−S)/2` and `A_1+3A_3+2Z=p−2`, with `A_0+A_1+A_3=p−Z`. Solving gives A_0=(p+S+2)/3=#E(F_p)/3; the 2 counts the two points at infinity of the quartic model.

Projective fibers differ from the unit torus only at c=0 (where t=∞) and c=−1/6 (where t=0). In the first case the remaining quadratic has discriminant 160, square class 10. In the second, multiplying Q_c by −6 gives t(t²−30t+83); the remaining discriminant is 568, square class 142. Each makes one extra denominator admissible exactly in the nonsplit case. This finishes the formula.

## The order-three geometry behind the division

The geometrically connected Galois closure of the rational map has group S₃: its degree-three cover is connected and the simple branch points supply transpositions. The discriminant curve is the quotient by A₃. All inertia groups at branch points have order two, intersecting A₃ trivially, so the map from the Galois closure to E is an unramified cyclic cover of degree three. The rational split fiber over c=∞ gives rational points on the Galois closure (the ordered lists of the three simple rational poles). With compatible origins the cover is a degree-three isogeny of elliptic curves, with rational deck group. This explains the divisibility by three geometrically, not just via the cubic count. This is a literal elliptic connection for the fixed reporting pencil; it does not put all its members inside the original outer multiplier caps or transfer the count to primes chosen by the selector.

Replay over 94 good primes: p=11 has 5 admissible denominators (3 root-free projective fibers plus both endpoint exceptions); at p=31 there are 13, all projective root-free; at p=101 there are 35, with #E(F₁₀₁)=99.

Archive: the [cubic discriminant norm slice](https://github.com/eliottcassidy2000/abstract-structures/commit/29e795190fee1abe0e4b71fa21e92d3e8f8dafb3) and [cyclic Frobenius seam](https://github.com/eliottcassidy2000/abstract-structures/commit/4d3a96f0b690bc8d5cea060c77ae85ac95f52c70) keep the discriminant separate from the original coefficients; the [shared-carrier translation](https://github.com/eliottcassidy2000/translations/commit/ba08489c1258989be6a93a3d846d343c4c8eead0) and [fresh-prime cycle docket](https://github.com/eliottcassidy2000/each-problem/commit/f3260cd1d8d96d38b960c6a38edd2d2f9c52ba7c) compare named permutations. The [Paley and elliptic 39 entry](https://github.com/eliottcassidy2000/numerology/commit/d1e32943f8615a0e087e41b70f07c7754da3b89a) is only an independent numeral sighting.

[Companion replay](../04-computation/roth_cubic_denominator_pencil_elliptic_exact_count_20261215.js).
