# The 24-tile Mondrian pattern: exact aspect exclusions and a 24-unit seam

## Source and scope

[Slaughter's rectangle](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) gives 24 integer rectangles of identical area, with no square tile and no rotated-congruent pair. Its [minimality note](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md) attributes the lower bound to the upstream computer-assisted exclusion through 23. The Lean construction theorem is not a Lean minimality proof. The same combinatorial pattern comes from the upstream square of side 4,435,200; the 39- and 42-piece squares in the seminar images are different witnesses, not lower bounds. The census below concerns this one pattern. Any transfer to all 24-piece layouts must use an independently established uniqueness hypothesis, with the appropriate scope.

## One valuation-sum bank controls every aspect

Divide the published vertical coordinates by two, obtaining the primitive integer layout of width 16128, height 6600, and tile area A=4435200. The gcd of x-axis coordinates/widths is 1; the gcd of *published* y-axis coordinates/heights is 2, so after division each axis is primitive. Any rational positive stretch giving integral coordinates therefore scales the primitive layout by positive integers a horizontally and b vertically (Bézout on each axis). Let w_i denote its 24 distinct tile widths; its heights are A/w_i.

A square tile i appears iff a/b=A/w_i². A rotated-congruent pair i,j appears iff a/b=A/(w_i w_j), because equality of the first swapped dimensions and equal area also force the second equality. No pair becomes congruent without rotation since widths are distinct. Thus:

```
F = { A/(w_i w_j) : 1 <= i <= j <= 24 }.
```

For this pattern there are 262 forbidden rational stretch ratios: 228 from one unordered index pair, 30 from two, four from three. Of the 262, 22 cause only squares, 238 only a rotated collision, and two cause both: 11/112 and 11/7. The primitive stretch 1/1 has precisely the two reported pair collisions (1,11) and (2,18); 1/2 has none. These are **stretch ratios**, not the outside aspect ratios, which are 672/275 times as large. A square canvas uses stretch 275/672 and is strict.

Only primes 2,3,5,7,11 occur in A and the widths, so every excluded stretch has valuation zero outside these five primes. This yields a convenient automatic sufficient condition: select one new prime p>=13 and require v_p(a) != v_p(b). It also gives an infinite near-square family: a=275pm and b=672pm+1 for m>=1. Its outside aspect tends to one and no term uses a forbidden stretch.

The outside difference is 24(672a−275b). Its smallest positive possible magnitude inside the integral chart is **24**, not just an upper bound: exactly the two Bézout families reach it,
```
(a,b) = (133,325) + t(275,672)  (sign +)
(a,b) = (142,347) + t(275,672)  (sign −),  t >= 0.
```
Every one is strict: none of the 262 reduced exclusions has |672a−275b|=1. The gcd is a property of the primitive dimensions, separate from the number of tiles. Reduction is legitimate in the test since a pair with determinant ±1 is already coprime.

Three carried-over ideas, with an actual translation:
1. [Frieze determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-rectangle-wedge-certificate-versus-alternation.md): the signed outside difference divided by 24 is the determinant against the square ray (275,672). The near-square families are neighboring determinant-one rows, not merely similar pictures.
2. [Aliquot 24 fan](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/aliquot-24-fan-no-third-landing-valuation-closure.md): retain full prime-power labels, not just a sign. Here the 300 pair reports are exactly the vectors v(A)-v(w_i)-v(w_j); equal product reports are equal vectors. The four triple collisions occur at 4/7, 12/35, 3/7 and 11/28.
3. [Paley Frobenius quartets](https://github.com/eliottcassidy2000/numerology/blob/main/24/paley-twenty-four-frobenius-quartets-77ed66428f8c.md) are 24 marked configurations (12 source, 12 sink), unlike the 24 inequivalent shapes of one dissection. The tournament orbit comparison below shows what a genuine group-orbit connection would look like.

## Atlas: which 24s are really connected?

- **Permutations and cube:** S4 has order 4!=24. Cube rotations act faithfully on four long diagonals and give this same group. A fixed transitive tournament on four vertices gives 24 labelings, and the strong tournament does too: its equal-score pairs are internally ordered by their arcs, so the stabilizer is trivial. A cyclic triple with an apex instead has stabilizer C3, yielding 8 labelings for each apex orientation. This explains the labeled 4-vertex partition 64=24+24+8+8, not merely a numerical analogy.
- **Spin and the 24-cell:** the 24 Hurwitz units (8 coordinate units and 16 half-coordinate units) are the actual vertices of the 24-cell [Baez](https://math.ucr.edu/home/baez/platonic.html). They form the binary tetrahedral group, isomorphic to SL(2,F3). Under the spin map it covers the rotation group A4 with kernel {±1}; it is *not* S4. The cubic rotation group lifts to the binary octahedral group of order 48. D4 has 24 roots in a rotated/rescaled description of that same polytope.
- **Arithmetic wheel and primitive triples:** 24 is the largest modulus for which every integer coprime to 6 squares to 1: odd squares are 1 modulo 8 and squares of units modulo 3 are 1, while the single test 5²−1=24 bounds the modulus. Equivalently gcd(p²−1 : p prime ≥5)=24. A primitive Pythagorean hypotenuse is odd and cannot be divisible by 3 (otherwise both legs are 0 modulo 3). Thus its square is 1 modulo 24, sharply since 5 occurs. In the separate area problem, 4 divides the even leg and 3 divides a leg, making the area a multiple of 6, not necessarily 24. For example 7²+24²=25² illustrates 24 as a leg, not a universal leg divisor.
- **Analysis/modular forms/algebraic geometry:** the 24th power in Δ=η²⁴ clears the eta multiplier; the T transformation already has exact order 24. And Göttsche's formula gives sum e(K3^[n])q^n=product (1−q^m)^−24=q/Δ(q), because e(K3)=24 by Noether's formula. This is an actual identity between the surface and modular appearances, not a claim of an S4 action on the surface. [Göttsche](https://arxiv.org/abs/math/0304302)
- **Topology and Bernoulli arithmetic:** the third stable stem is cyclic of order 24, with the degree-three stable J image measured by the denominator of B2/4=1/24. In zeta notation 1/24=−ζ(−1)/2. This is an exact denominator relation, not 24 geometric regions. [Adams](https://people.math.rochester.edu/faculty/doug/otherpapers/Adams-JX4.pdf)
- **Coding/lattices/finite groups:** the extended binary Golay code has 24 coordinates and its coordinate automorphism group is M24 (the subscript is not the order). The code constructs the Leech lattice, the rootless one among the 24 even unimodular positive-definite rank-24 lattices. Thus *coordinate length → lattice dimension* has a construction; *dimension → number of isometry classes* is a separate classification theorem. [Conway–Sloane](https://neilsloane.com/doc/Me102.pdf), [Johnson-Freyd–Treumann](https://academic.oup.com/imrn/article/2020/21/7873/5113498).
- **Discrete calculus and factorials:** the 24 in the fourth finite difference of x⁴ is 4!, and the 1/24 in the leading volume coefficient of a 4-simplex or in binomial(x,4) is the inverse of that same normalization. In the cube, 4! ordering chambers also partition [0,1]^4 off the equal-coordinate walls. This is a chamber action, distinct from the 24-cell and the rectangle.
- **Petersen vs Paley:** the earlier Paley(7) geometry has 42 edge–face flags with a regular group action. Its finite count provides a design pattern for proving a 24 correspondence: identify the set, its action, and the stabilizer. There is no analogous labeling action in the Mondrian shape count; here the relevant proof is the product rule and the graph search.

## Exact replay

The list below is the width column of the [published coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv). Python standard library only.

```python
from fractions import Fraction
from collections import Counter, defaultdict

w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
   4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
F=defaultdict(list)
for i,u in enumerate(w,1):
    for j in range(i,len(w)+1):
        F[Fraction(4435200,u*w[j-1])].append((i,j))
assert len(F)==262
assert Counter(map(len,F.values()))=={1:228,2:30,3:4}
assert {r for r,E in F.items() if any(i==j for i,j in E)
        and any(i!=j for i,j in E)}=={Fraction(11,112),Fraction(11,7)}
assert F[Fraction(1)]==[(1,11),(2,18)]
assert Fraction(1,2) not in F and Fraction(275,672) not in F
assert all(abs(672*r.numerator-275*r.denominator)!=1 for r in F)
```
