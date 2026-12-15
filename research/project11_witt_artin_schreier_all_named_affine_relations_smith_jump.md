# A named Artin–Schreier orbit loses every primitive affine relation at Witt depth two

This makes the named-line obstruction independent of the choice of Witt lifts inside the private unramified fields. In the [characteristic-five mixed affine line](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2d08a8162693c55682c7b7c22a4746fa202cccba/sources/fermat-project11-dependent-strides-with-a-mixed-affine-line.md), the residue y-axis is a degree-p Artin–Schreier orbit. The [multiplier-bank compression theorem](https://github.com/eliottcassidy2000/math/blob/c1417f66b79d9f22367f3690c30a1c41a9c1fbb6/research/project11_witt_multiplier_bank_sharp_projective_threshold.md) preserves a valuation vector; it cannot preserve the following marked affine dependence even before any compression.

Let R=W(F_(p^p)), F its Witt Frobenius, and let y∈R satisfy F(ȳ)−ȳ=a∈F_p^× in the residue field. The p−1 differences F^j y−y (1≤j≤p−1), as columns in the free Z_p-module R, have **exact Smith factors (1,p,…,p)**, with p−2 copies of p. In particular, modulo p² there is no affine relation among the p marked orbit points with at least one unit coefficient. More precisely, a coefficient vector (c_j)_(j=0)^(p−1) is an affine relation mod p² iff
```
Σ c_j = 0 mod p²,
every c_j = 0 mod p,
Σ j·(c_j/p) = 0 mod p.
```
Thus every residue affine relation lifts only after multiplying its coefficients by p. For p=5 the four differences have factors (1,5,5,5). This is a statement about a supplied pure Artin–Schreier axis, not the existence of a released marked pivot.

## Trace forces full Smith rank after one division

Put D=F−1 and d=Dy. Then d=[a]+p e for some e∈R, where [a] is the scalar Teichmüller lift. The trace of d along the order-p clock vanishes, so the residue field trace satisfies Tr(ē)=−a≠0. In characteristic p, (F−1)^(p−1)=1+F+⋯+F^(p−1). Hence D^(p−1) ē=−a and D^p ē=0. The usual least-index argument applying powers of D proves that ē,Dē,…,D^(p−1)ē are independent over F_p.

The original columns F^j y−y are an integral triangular change of basis from d,Dd,…,D^(p−2)d, with unit diagonal, by expanding (1+D)^j. The latter columns reduce after their indicated scaling to a,Dē,…,D^(p−2)ē: the first column is a unit, the other columns are divided by p, and the resulting residues are independent since a=−D^(p−1)ē. Consequently the scaled columns extend to a Z_p-basis, which proves exactly the claimed Smith factors. If the affine relation has no primitive coefficient, write c_j=p b_j modulo p². Testing the remaining residue condition uses F^j ȳ=ȳ+j a, giving the stated first-moment equation. The same argument shows that any nonzero mod-p affine relation has failure at one precise internal valuation: every primitive coefficient lift of that relation has affine difference divisible by p but *not* p².

## Consequence for the marked mixed line

In the degree-60 packet, phases 0,21,27 fix the private degree-three coordinate z, and restrict to phases 0,1,2 on the degree-five coordinate y. For any lifts keeping y in its named degree-five unramified subfield and z in its named degree-three unramified subfield, the y+z column already rules out a primitive scalar affine relation modulo 25. Perturbing the other x-axis lift cannot affect this restriction. In particular the line cannot be kept by choosing a better scalar compression of those same marks: any such procedure would have to abandon a mark, change the private field assignment, or accept only the mod-5 line.

Even if a ratio is initially allowed in the full Witt chart for that particular line, the two axis quotients already lie in their private subfields (their denominators are units). Their intersection is the base Witt ring because the degrees 4 and 5 are coprime, including after reduction modulo 25 by the intersection of their Teichmüller digit fields. Thus enlargement of that scalar ring alone is not a repair. This conclusion does not cover arbitrary lifts mixing the private axes, or a different marked affine configuration.
