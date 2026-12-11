# Wild honeycomb and triangle have equal p-rank, but distinct joint translations

Fermat 325 · 2026-12-11

This sharpens the Sylow localization of Fermat 324. Let the three
honeycomb subdivision lengths a,b,c be p-units and let p divide
Q=ab+bc+ca. On a rectangular period quotient of sizes m,n, suppose p
divides mn. The full honeycomb and corresponding weighted triangle
have the **same p-rank**, i.e. the same number of nontrivial
p-primary Smith factors, even though the tree-count ratio is Q.
When both periods are divisible by p, their *individual* coordinate
translation Jordan forms agree on the Sylow block modulo p, yet the
*joint* translation modules differ. The loss is then in how the
directions fit together, not just in the number of generators.

## Mod-p operators on the Sylow block

Let A=p^r, B=p^s be the p-parts of m,n, swap coordinates so A≤B.
Reduce the full Laplacian cokernels modulo p and work first on the
p-Sylow group. (Each full cokernel has one free integral generator,
so subtract one from its mod-p dimension to get critical-group
p-rank.) Set k=F_p, X=U−1, Y=V−1 for the two period translations.
The group ring is

    R=k[X,Y]/(X^A,Y^B).

After eliminating unit-length subdivisions, write β=1/b, γ=1/c
in k. The honeycomb sheet diagonal is zero because W=Q/(abc)=0.
The two off-diagonal entries are, up to units,

    f=βX+γY,       g=βX+γY+(β+γ)XY.

Indeed the first is W+βX+γY, and the reciprocal one can be multiplied
by −(1+X)(1+Y). The triangular Laplacian is proportional to fg
by the determinant calculation of Fermat 324. Thus on the Sylow
block the two translation modules are exactly

    M_H = R/(f) ⊕ R/(g),        M_T = R/(fg).

Since β,γ,β+γ are units (β+γ=−1/a), the two roots in the Y variable
as functions of X are

    r1=−βX/γ,   r2=−βX/(γ+(β+γ)X).

They are both linear times a unit, and their difference has X-order
exactly two. Over k[X]/(X^A) each of R/(f), R/(g) therefore gives
one free summand: Y acts by r1 or r2, and Y^B automatically
vanishes.

## The double branch and the Frobenius remainder

Before imposing Y^B=0, the quotient by fg is free of rank two
over k[X]/(X^A) because fg is a unit times a monic quadratic in
Y. For a power exponent L which is a power of p, division by
that monic quadratic gives the exact linear remainder

    Y^L ≡ r1^L + (r1−r2)^(L−1) (Y−r1).

This follows by evaluating at the two roots in k[[X]], using
Frobenius r1^L−r2^L=(r1−r2)^L before dividing, then reducing
mod X^A. Set L=B≥p. The first term vanishes mod X^A since B≥A;
the second vanishes since 2(B−1)≥A. Hence Y^B imposes no
additional relation. We conclude dim_k M_H=dim_k M_T=2A.
Both p-Sylow critical ranks are 2min(A,B)−1, and the complementary
prime-to-p-translation blocks of the full period quotient already
agree by Fermat 324. This proves equality for the full rectangle
as claimed. If A=B=1 instead, the honeycomb has the one extra
factor from Q and the triangle has none in that block.

## Separate directions versus joint action

If A≥p, the same remainder with L=A gives Y^A=0 on M_T. Both
modules can therefore be computed with truncation X^A=Y^A=0.
By exchanging coordinates, each is free of rank two over either
one-variable ring k[X]/(X^A) or k[Y]/(Y^A). Consequently each
coordinate separately is two nilpotent Jordan blocks of size A
after subtracting the identity, on both graphs.

Yet the modules for both directions together are distinct:
quotient by X. For the honeycomb this is k⊕k with Y acting as
zero. For the triangle it is k[Y]/(Y²), with Y nonzero. This
distinction uses the mod-p full Laplacian cokernel on the Sylow
block, including the augmentation direction, not an identification
of a preferred complement to the free integral generator.
It pinpoints tangency: the separate branches split on the
honeycomb, but their product retains a second-order joint relation
on the triangle.

Exact replay checked 714 rectangular finite-field Laplacian
and off-diagonal rank triples for p=3,5,7,11,13 with unit
β,γ,β+γ and mod-p dimensions up to 175 cells. This is a generator
count and a joint-action theorem; it neither determines the deeper
Smith exponents nor covers general nonrectangular Sylow lattices.
