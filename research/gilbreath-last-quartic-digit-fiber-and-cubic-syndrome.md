# Exact last-precision fiber and the forced cubic syndrome

This extends [Euler’s necessary and sufficient terminal seam](https://github.com/eliottcassidy2000/math/blob/fa1b8b9aff56ccb180b6ea089763b2437cb8a884/research/gilbreath-quartic-last-3-adic-digit-terminal-seam.md) and the [sharp uniform precision](https://github.com/eliottcassidy2000/math/blob/ee85684d0afc6ffca41148ba40d2708932076545/research/gilbreath-opposite-quartic-stencils-sharp-3-adic-precision.md). Work with k≥2, M=3^(3k), N=M/3, and fixed terminal residues c,w passing the seam: v₃(c)=v₃(w)=k, v₃(c+w)=k+1. The raw residuals are F_j=3(a^j+u^j−b^j−v^j)+c^j+w^j.

## Every lift, not only one construction

Permute within each of the two pairs so a,b are the matching units and u,v the nonunits. Euler's necessity argument gives v₃(a−b)≥min(3k−1,4k−3)=3k−1. Thus on Z/N, write D=u−v and S=u+v. The entire solution is
```
a=b arbitrary unit;
D≡D₀:=−(c+w)/3                   mod N;
S≡S₀:=−(c²+w²)/(3D₀)             mod 3^(2k−1).
```
The first two congruences are the linear and quadratic equations. Conversely v₃(D)=k and v₃(S)=k−1, so the standard cubic/quartic factorizations make those equations automatic at modulus M. There are 2·3^(3k−2) unit choices for a=b modulo N and 3^k choices for S, with D fixed. Independently mark which component of each original pair is the unit (four choices), then lift the four labeled sites from N to M by one free ternary digit each. The exact number for each admissible terminal pair is **8·3^(4k+2)**, before imposing actual prime occurrence. Every such residue tuple can be placed in strict opposite chambers by adding sufficiently separated multiples of M to its integer site representatives and keeping the marked terminal residues.

## The unrepairable digit is literally the cubic one

At the first higher precision, for every lift one has the same nonzero signed syndrome
```
F₃ / 3^(3k) ≡ D₀/3^k ≡ −(c+w)/3^(k+1)  (mod 3).
```
Indeed the unit contribution to F₃ has valuation at least 3k+1 since a²+ab+b² has valuation one. The nonunit part is 3D(3S²+D²)/4. The D² part is too deep and the S² part, after scaling, has coefficient one modulo 3 (a unit square divided by four). The terminal cubic sum has valuation above 3k. This shows the same signed cubic obstruction persists even if all free digits, including the next digit of the terminal offsets, are chosen adversarially.

The other three next digits are freely and independently writable. Perturb the unit difference, D, and S by
```
a−b ↦ (a−b)+N U,     D ↦ D+N V,     S ↦ S+3^(2k−1) W
```
(keep b fixed and get u,v from (S±D)/2). With α=a mod 3 and δ=D₀/3^k mod 3, the changes of the (linear, quadratic, quartic) next residual digits are
```
(U+V,  2αU+δW,  αU).
```
The matrix is invertible because α,δ are units. In the S variation the quartic is too deep (first-order coefficient has valuation at least 3k−1 before multiplying by the variation), while the quadratic supplies exactly δW. All these perturbations leave the cubic syndrome unchanged. The same matrix works at every subsequent level if the three step sizes are each multiplied by the appropriate power of 3. Thus for fixed terminal marks **one can solve the first, second and fourth equations exactly over Z₃ while the cubic still fails in its labeled digit**. No redistribution of those three residuals can repair that excluded cubic.

The normalized next-digit formula was checked directly in the 27 perturbations at k=2: all 27 noncubic triples occur once with cubic digit 2 for (c,w)=(9,18). This is local geometry of the observer, not an additional prime-realization claim.

Three archive routes: [the marked lattice overlap](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keeps the actual denominators; the [finite-log antiderivative chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f122e1d045a6adaf640e588a48fef64a2a191096/sources/project11-hole-flow-antiderivative-and-root-budget.md) preserves distinct independent marks rather than a determinant alone; and the [four-arc sharp perturbation budget](https://github.com/eliottcassidy2000/math/blob/99bf424dd5b0107273824beba774caa3f24cccf2/research/square-peg-transverse-four-arc-sharp-noise-threshold.md) illustrates testing the entire marked residual map rather than each coordinate in isolation.
