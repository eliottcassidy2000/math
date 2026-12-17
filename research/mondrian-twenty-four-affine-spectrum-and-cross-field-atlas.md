# Twenty-four: exact Mondrian rescalings and a mechanism atlas

## What the tiling establishes

[Slaughter's coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) give a 16128 × 13200 rectangle, 24 tiles of area 8870400. From these same coordinates, multiply x and width by 275 and y and height by 336: this gives the [upstream 4435200-square witness](https://github.com/platers/mondrian-problem/tree/9d2c7c69972b861fa1f1e8fc67d01ccae348d052), with tile area 819624960000. I checked both independently with integers: all 276 pairs have disjoint interiors, each tile is inside the canvas, all 24 unordered dimensions are distinct, no tile is square, and total area equals canvas area. Those checks establish coverage: a missing point in a finite closed union would leave a relatively open subset of the canvas of positive area. The 39- and 42-tile squares in the images are not necessary for existence. The [exclusion through 23](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/minimality/README.md) is the upstream computer-assisted result, not part of the Lean witness and not re-enumerated here. Normalizing a perfect rectangle to the unit square preserves equal areas and distinct **widths**; the larger upstream search class permits width–height coincidences. Thus its reported lower bound applies to both canvas types.

## An exact rescaling obstruction, not a group order

First halve all displayed vertical coordinates, even though this temporarily creates congruent pairs. This gives the primitive integer axis chart 16128 × 6600 of common tile area A = 4435200; both axis coordinate gcds are one. Write w_i for the 24 distinct primitive widths and scale the two axes by a,b>0. A square (i=j) or rotated congruence (i≠j) occurs precisely at

    a/b = A/(w_i w_j).

Indeed matching the scaled width of i to the scaled height of j gives the equation; equality of area supplies the other dimension. Same-orientation collisions are impossible because the widths are distinct. Every bad ratio supplies a matching on tile labels, possibly with singleton loops: w_i has only one possible partner. In multiplicative notation the partial partner map is inversion followed by multiplication, w ↦ A/(rw).

The 300 unordered pairs with replacement hit **262** bad ratios: **228** with one bad pair, **30** with two, **4** with three. The triple ratios are 4/7, 12/35, 3/7 and 11/28. At ratio 1 the pairs are (1,11),(2,18); at ratio 2 the pair is (4,14). Thus the only allowed integer axis-scale product 2 is (a,b)=(1,2), i.e. Slaughter's rectangle. The primitive dimensions have gcd 24, so a square has (a,b) proportional to (275,672); integrality and the axis gcds force the proportionality to be a positive integer. This square ratio is not forbidden. Within this chart, 24 therefore occurs twice with genuinely different meanings: a tile count and a side gcd. No transfer from one role to the other is needed; rescaling the canvas generally changes its gcd without changing the count.

Minimal replay in Python, from the pinned CSV saved as rectangular24_coordinates.csv:

```python
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
with open("rectangular24_coordinates.csv") as f:
    t = [[int(r[k]) for k in ("x","y","width","height")] for r in csv.DictReader(f)]
for a,b,W,H,A in [(1,1,16128,13200,8870400),(275,336,4435200,4435200,819624960000)]:
    q = [(a*x,b*y,a*w,b*h) for x,y,w,h in t]
    assert len(q)==24 and W*H==len(q)*A
    assert all(w*h==A and min(w,h)>0 and w!=h and 0<=x<=W-w and 0<=y<=H-h
               for x,y,w,h in q)
    assert len({tuple(sorted((w,h))) for x,y,w,h in q})==24
    assert all(x+w<=X or X+u<=x or y+h<=Y or Y+v<=y
               for (x,y,w,h),(X,Y,u,v) in combinations(q,2))
w = [r[2] for r in t]
c = Counter(Fraction(4435200,x*y) for x,y in combinations_with_replacement(w,2))
assert Counter(c.values()) == {1:228,2:30,3:4}
assert c[1]==2 and c[2]==1 and c[Fraction(1,2)]==0 and c[Fraction(275,672)]==0
```

## Where the other 24s come from

| Branch | What 24 counts or controls | Mechanism and scope |
|---|---|---|
| Group theory and combinatorics | S4 order; full tetrahedral isometry group; proper rotational symmetry of cube/octahedron | Tetrahedron acts faithfully on its four vertices and realizes all 4! permutations. Cube rotations act faithfully on its four body diagonals and realize all S4. The **proper** tetrahedral group instead has order 12. The three pairings of four labels give the quotient S4/V4 ≅ S3. |
| Graphs, tournaments, polyhedra | 24 vertices of the 3D permutohedron | Orient K4 transitively; its score tuple is a permutation of (0,1,2,3). Thus the 24 labeled orientations are one unmarked tournament, and their score vectors are exactly the permutohedron vertices. A fixed order's adjacent swaps give its 1-skeleton. [Archived model](https://github.com/eliottcassidy2000/math/blob/30f37c9adbc9d67d0f708cfddd52099362b97908/04-computation/cell24_permutohedron_s179.py). |
| Quaternions and root geometry | 24 Hurwitz units, giving the vertices of the regular 24-cell | Exactly 8 axis units and 16 sign choices (±1±i±j±k)/2 have norm 1 in the Hurwitz order. Multiplication gives the binary tetrahedral group, whose central ±1 quotient is A4, **not** S4. The map (x₁,x₂,x₃,x₄) ↦ (x₁+x₂,x₁−x₂,x₃+x₄,x₃−x₄) is a similarity sending these points to the D4 roots; this is a geometric identification, not a group isomorphism with the cube rotations. |
| Elementary number theory | Largest modulus whose units all square to 1; gcd of p²−1 over primes p>3 | Every unit modulo 24 is odd and ±1 modulo 3, hence its square is 1 modulo 8 and 3; the primes 5 and 7 alone give gcd 24. Conversely, if all units of n square to 1, reduction to each prime-power factor is onto by CRT. An odd prime factor must be 3 (a quadratic has at most two roots in a field), 3² is ruled out by 2, and 2⁴ by 3. Thus the complete set of moduli is the set of divisors of 24. The automorphism group of C24 is therefore C2³, not S4. |
| Coding, designs, lattices | Golay [24,12,8]; 24 points of the Steiner system S(5,8,24); rank 24 of the Leech lattice | Minimum distance 8 means two weight-eight supports cannot share five coordinates. There are 759 octads, and 759 binom(8,5)=binom(24,5), so every five-set lies in precisely one octad. A concrete lattice bridge: Construction A on the doubly even self-dual code gives an even unimodular lattice with root system A1^24 (the roots are ±√2 e_i); the Leech lattice is obtained via a neighbor that removes roots. The **24 distinct** even unimodular rank-24 lattice classes are a separate enumeration, not a consequence of their rank. [Niemeier](https://doi.org/10.1016/0022-314X(73)90068-1) · [Leech packing proof](https://annals.math.princeton.edu/2017/185-3/p08). |
| Modular forms and partitions | Exponent in Δ=η²⁴; 1/24 in the partition shift | η=q^(1/24)∏(1−q^m); the partition generating function is q^(1/24)/η. The translation η(τ+1)=exp(2πi/24)η(τ) has exact order 24, while Δ has weight 12 and trivial multiplier. The same product gives these occurrences, not just equal numerals; its first nonconstant product coefficient is also τ(2)=−24. [DLMF](https://dlmf.nist.gov/27.14). |
| Algebraic geometry and topology | Euler number of a complex K3; 24 discriminant zeros counted with multiplicity in an elliptic K3 with section | The fundamental line bundle on the base P¹ is O(2); the Weierstrass discriminant is a section of its twelfth power. This supplies a literal bridge from weight 12 to degree 24; it does not say every elliptic K3 has 24 *distinct* singular fibers. Separately the K3 Euler number is 1+22+1. [Huybrechts, §11](https://ncatlab.org/nlab/files/HuybrechtsLecturesOnK3.pdf#page=217). |
| Stable homotopy and zeta values | π₃ˢ ≅ Z/24, generated by the stable J-image | The image order in this stem is the denominator of B₂/4=1/24. The same Bernoulli number gives ζ(−1)=−B₂/2=−1/12. This is a precise Bernoulli link; it is not an equivalence of a homotopy group and a modular product. [Adams, On the groups J(X) IV](https://doi.org/10.1016/0040-9383(66)90004-8). |
| Integer-valued polynomials and calculus | binom(n,4)=n(n−1)(n−2)(n−3)/24 and the fourth Taylor denominator | The former counts subsets by quotienting ordered choices by S4; the latter comes from the fourth derivative of x⁴, namely 4!. The gcd of all products of four consecutive positive integers is exactly 24 by the first product. |
| Divisor wedge and arithmetic graph | n=24 contrasts with n=42 | [First-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/46a265188ecf8854df3a4cc3ed9f97152933acd6/papers/hardy-first-42-naturals-proof-atlas.md): both have eight divisors and folded zero-board rank six, but proper-divisor posets and folded zero-cell counts differ. This is a certified non-equivalence despite equal ranks. |

A small common dictionary: the Mondrian bad-ratio involution and the unit-row multiplication mask on any modulus both read w ↦ c/w. For the integer chart one restricts rational inversion to a finite width set; for a modular unit board inversion is everywhere defined. The restriction explains partial matchings and holes in one setting, while the CRT explains involutive unit multipliers in the other. Neither mechanism forces the tiling's *number* of tiles.
