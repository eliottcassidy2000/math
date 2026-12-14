# The physical depth-three fan: integral hats, 25 local linear marks, and an all-degree product defect

Use the [64 physical Gilbreath chambers and the rank-25 integral linear defect](https://github.com/eliottcassidy2000/math/blob/56b1457156cce7de873a39a857b4143e68b21bec/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md) and [Heraclitus's rational localized-hat repair](https://github.com/eliottcassidy2000/math/blob/122f2e778597976d44e850dc121687fb329b00a0/research/heraclitus_depth_three_gilbreath_tournament_hats_quadratic_gap_20261214.md). Work transversely to common translation, with integral variables x,y,z (three consecutive increments).

**Results.** The ordinary continuous integral polynomial fan algebra has a basis of products of integral ray hats. The exact repaired *linear* lattice can be filled by **25 doubled hats**, each local to one ray, with the existing inputs and folds. After that linear repair, the ordinary product algebra inside the full continuous integral polynomial algebra has an exact graded cokernel: **31 shifted copies of R/2, 31 of R/4, and one of R/8**, where R=Z[x,y,z], shifted by 1,2,3 respectively. Thus the degree-two product-only quotient is (Z/2)^93 ⊕ (Z/4)^31.

These are integral **continuous** calculations with ordinary products after repairing the linear lattice, not the full edge-compatible algebra or its closure under divided reads. The latter can create discontinuous tuple coordinates; see the separate [rational quadratic facet calculation](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md).

## 1. All 64 integral cones are unimodular

Each magnitude orthant is fanned from the interior ray (1,1,1). On the outer faces x=0, y=0, z=0 the consecutive primitive directions are, in their two free coordinates, respectively
```
(1,0),(1,1),(1,2),(0,1);
(1,0),(1,1),(0,1);
(1,0),(2,1),(1,1),(0,1).
```
Every adjacent two-by-two determinant is 1; adding the center gives a third coordinate equal to 1 off that face. Reflecting signs preserves absolute determinant. Thus each cone is unimodular (absolute determinant one). Its local coordinates dual to the primitive rays are integral. A global ray hat h_ρ is consequently integral, not just rational. Gluing identifies exactly the coefficients of monomials supported on common faces; hence the continuous piecewise polynomial algebra A is the Stanley–Reisner face ring over Z on the 34 hats (nonface products zero).

## 2. Local integral repair in degree one

The genuine linear compatibility rule permits precisely even multiples of the primitive normal as jumps. Consequently the repaired linear lattice is R_1+2 A_1: any compatible tuple has the same linear polynomial mod 2 on all cones by connectedness, and after subtracting that common polynomial the quotient by 2 is integral and continuous. Let a,b,c,d,e,f be the six genuine fold functions. For each subtract the linear interpolant on the positive coordinate rays and divide by 2, obtaining a continuous integral normalized fold whose values vanish on those three rays. (Each fold has globally the same linear reduction mod 2, given by its unsigned Pascal form.)

At the following six additional rays the normalized fold values, in order a,b,c,d,e,f, are
```
 ( 1, 1, 1) : 0 0 0 −1 −1 −1
 (−1, 1, 1) : 1 0 0  0 −1  0
 ( 1,−1, 1) : 0 1 0  0  0 −1
 ( 1, 1,−1) : 0 0 1 −1  0  0
 ( 0, 1, 1) : 0 0 0  0 −1  0
 ( 0, 1, 2) : 0 0 0  0 −1 −1
```
This matrix has determinant 1. The hats at the other 25 rays, together with the normalized folds, therefore fill every integral ray assignment vanishing on the three positive coordinate rays. Returning to the undivided genuine marks, **double** those 25 hats, and keep the common x,y,z. The resulting lattice is exactly R_1+2A_1. This is a constructive integral strengthening of selecting an arbitrary nonzero rational minor. No division by 2 on the repaired lattice is being proposed as an allowed operation.

## 3. Exact product-only cokernel in every degree

Since the fan triangulates a sphere, its face ring over every field is Cohen–Macaulay by Reisner's criterion (each link is a sphere). The three global coordinates form a linear system of parameters over every field: on each maximal facet their restriction determinant is a unit by unimodularity. Thus the Hilbert series of the quotient by these three coordinates is the h-polynomial
```
1 + 31 t + 31 t² + t³
```
from the counts (34,96,64). The integer quotient A/(x,y,z) has no torsion in any degree: a p-torsion invariant in a finitely generated graded group would raise its dimension after reduction mod p above the rational dimension, whereas all fields give the same h-vector. Choose homogeneous integral lifts of a quotient basis. They generate A over R by induction on degree after subtracting their images in the quotient; comparison of Hilbert series shows there is no relation. We obtain a homogeneous free R-basis f_j with degree multiplicities (1,31,31,1).

Let B be the ordinary R-algebra generated by the repaired linear lattice. Since the hats generate A in degree one,
```
B_n = Σ_(k=0)^n 2^k R_(n−k) A_k.
```
In the free R-basis, any basis element of degree m has its coefficient divisible by 2^m throughout this sum, since it occurs in A_k only if k≥m. Conversely 2^m times that basis element belongs to B_m. Hence B is freely spanned over R by the elements 2^deg(f_j) f_j, proving the stated quotient. It describes the compounded integral price of ordinary products alone, before applying any divided reads. The h-vector is about the actual fan of the absolute-difference map, not the tournament edit cube despite the shared 64 addresses.
