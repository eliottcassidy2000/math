# Split versus identified source blocks: exact Smith alignment spectrum

In [original M50779](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L156-L180), the scalar-shift clause w374005 is followed by w370578 on block diagonals. The matching [reading-edition clauses](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L162-L186) are extendedLocalDefect_smul and extendedLocalDefect_blockDiagonal. The scalar proof first identifies the rational image, then uses shiftOverlap and the image-rank slope. The block proof instead uses the explicit source blockSum2, its compatibility with the local lift, and relative block additivity. The two theorems do not imply additivity for a diagonally identified source.

## Ordinary marked graph source

Work over O=Z_p, M=O^r. Two integral maps T_1,T_2 injective over Q_p on the same source give two overlattices U_i of M: pull back the saturation of each image by the corresponding T_i. The defect of the paired map x↦(T_1x,T_2x) is length((U_1∩U_2)/M), since both coordinate saturation tests must hold on the *same* x. Equivalently it is the defect of the sum U_1^*+U_2^* inside M^* by lattice duality. In contrast, on a direct sum of two independent source copies, the defects add.

Write the Smith exponents of U_1/M and U_2/M in ascending order as a_1≤…≤a_r and b_1≤…≤b_r. Across all relative integral basis alignments the paired defect runs through **every integer** in
```
[ Σ_i min(a_i,b_(r+1−i)),  Σ_i min(a_i,b_i) ].
```
Example: both individual spectra (0,3) give individual defect 3, but the paired defect can be 0,1,2,3. Thus independent clipped defect readings do not recover the identified block.

## Sharp endpoints

Let A and B be the two submodules U_i/M inside the p-primary torsion module (Q_p/O)^r. For a finite p-group G, the number of its elementary divisors of exponent ≥j equals the dimension of the p-torsion in p^(j−1)G. This bounds the layer dimensions of A∩B by the minimum of the corresponding layer dimensions of A and B. The matching order a_i with b_i attains all such upper bounds together. For the lower bound, A+B is an r-generated quotient of A⊕B, so each layer has dimension at most min(r, number of a- or b-exponents ≥j counted with multiplicity). Subtract its upper total length from length(A)+length(B). Pairing the two orders oppositely attains equality: the two coordinate sets with exponent ≥j occupy opposite ends, so their union has exactly that capped layer size.

## Why no intermediate value is missing

Use dual sublattices and their sum. While sorting the reverse order of b into the aligned order, an adjacent inversion swap only touches a rank-two block with sorted exponents a≤a' and b≤b'. Keep the first lattice diagonal and replace the second lattice's basis by columns
```
(p^b, p^(b+t))^T and (0,p^b')^T     (t≥0).
```
The index valuation of their sum is the minimum valuation of the two-column minors. The mixed minors give
```
min(a+a', b+b', a+b', a'+b, a+b+t).
```
The first four terms have minimum equal to the aligned defect. At t=0 this expression gives the opposed defect; then it increases by exactly one until it hits the aligned value. The two-dimensional change leaves all other coordinate contributions untouched. Concatenating the adjacent swaps fills the interval. Every ordinary overlattice can be obtained from an integral injective square map by taking the inclusion of M into that overlattice in bases, so these alignments correspond to actual paired maps.

Exhaustive ordinary rank-two checks covered 293,568 invertible residue matrices and exponent choices with p=2 (cap 3) and p=3 (cap 2); each attainable set is exactly the predicted interval. No identification with an abstract local lift, local Frobenius transport, height constraint, or global absolute shtuka is asserted.
