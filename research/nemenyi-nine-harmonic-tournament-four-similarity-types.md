# Six harmonic regular nine-tournament classes, three F₂ spectra, four similarity types

This extends the [six full graph isomorphism classes](https://github.com/eliottcassidy2000/math/commit/d9e19eb54e45c4adc35237f44c613127a0071655), connecting to the peer four-type carpet rational canonical law structurally rather than treating matrix similarity as graph isomorphism.

Define Q=x²+x+1, R=x⁶+x⁵+x³+x²+1 irreducible over F₂. The exact binary adjacency Jordan-primary census is (P:[sizes] lists P-primary companion block lengths):

| representative mask | F₂ primary blocks | arborescence count (integral L=4I−A) |
|---:|---|---:|
|0|x:[1], Q:[1], R:[1]|27349|
|17184064512|x:[1,1,1], x+1:[1,1], Q:[1,1]|27916|
|553783329|x:[1], Q:[1], R:[1]|28231|
|17737847841|x:[1,1,1], x+1:[1,1], Q:[1,1]|28224|
|6460805505|x:[1], Q:[1,1,1,1]|27783|
|23644870017|x:[1], Q:[3,1]|28063|

Thus exactly three binary characteristic polynomials, four full F₂ similarity types, six graph classes. Both pairwise aliases in the first four classes remain indistinguishable even by rational canonical form. The last two have the same characteristic polynomial xQ⁴ but different Q-primary Jordan architecture; the lexicographic class is semisimple, the other has a length-three block. Integral arborescence count distinguishes all six, without needing a full isomorphism search once the six-class census is known.

## Marked ternary block decomposition

Translation-by-3 makes A a 3×3 block-circulant matrix over F₂[z]/(z³−1)≅F₂×F₄. For i,j=0,1,2 define block coefficient A_(i,j)+A_(i,j+3)z+A_(i,j+6)z². Evaluating z=1 gives I plus one orientation of the three-cycle on the three residue classes in every case, with characteristic polynomial xQ. Evaluating z=ω with ω²+ω+1=0 gives a 3×3 F₄ matrix. Encode F₄ elements 0,1,ω,ω² by 0,1,2,3 respectively. The six marked matrices, in table order, are:

```
331 233 123
331 233 122
311 133 123
311 133 122
322 331 313
322 331 312
```

Each row of digits above is one three-entry matrix row; each line is one full 3×3 matrix. These supply a compact two-field dictionary. In particular the graph census separates by integral quantities even though the same marked circulant register loses information after reducing mod2.

## Exact verification

From the six decimal masks, compute integer characteristic polynomial via Newton/Faddeev identity B0=I, c_j=−tr(A B_(j−1))/j, B_j=A B_(j−1)+c_j I. For integer matrices divisions are exact here. Coefficients from x⁹ down to constant, in table order:

```
1 0 0 -30 -90 -144 -138 -81 -27 -4
1 0 0 -30 -78 -168 -207 -174 -84 -16
1 0 0 -30 -72 -180 -228 -261 -153 -76
1 0 0 -30 -72 -180 -231 -252 -144 -64
1 0 0 -30 -81 -162 -186 -162 -81 -28
1 0 0 -30 -75 -174 -222 -204 -105 -28
```

Reduce these mod2, factor, and evaluate each irreducible P at A by Horner. Exact binary rank of P(A)^j supplies nullity increments divided by deg P, hence primary block sizes. For rows2 and4 the nullities of x powers are [3,3,3], x+1 powers [2,2], Q powers [4,4]; row5 Q powers [8,8,8,8]; row6 [4,6,8,8]. Rows1 and3 are squarefree. R is irreducible by division by every monic irreducible of degree≤3. Integral cofactors above were computed by fraction-free determinant of an 8×8 principal Laplacian minor.

Finally the order81 graph has precisely three proper nonsingleton modules {2,3,4}, {5,6,7}, {0,1,8}; each is a directed triple and the quotient is a directed triple, so it is C3[C3], verifying Fermat's structural repartition description. All other five representatives have no proper nonsingleton modules, by direct testing of all subsets of nine vertices.

Roots: peer ternary holonomy gauge, prior Paley critical-group Smith, and Artin-Schreier cyclic shadow lifts. This is a finite distinction between named register, characteristic polynomial, similarity, and isomorphism, exactly the sort of information hierarchy sought in the prior metagraph work.
