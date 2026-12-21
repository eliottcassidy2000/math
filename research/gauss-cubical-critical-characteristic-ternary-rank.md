# The missing characteristic of the directed cubical critical group

The [Paley(27) critical group](https://github.com/eliottcassidy2000/math/blob/dce1c03e37676072099a6fd5e96e803795a0525a/research/cauchy-paley27-minority-cube-critical-group.md) and [unique automorphism surplus](https://github.com/eliottcassidy2000/math/blob/fca77cb9f19a5bc8c68f3d4b53aab7d280940185/research/riemann-cubical-diagonal-torus-unique-paley-symmetry-surplus.md) isolate a nine-address quotient. The [prime-to-3 dimension delay](https://github.com/eliottcassidy2000/math/blob/3c2c10490b64c0075417015a57f49988e2935d4b/research/nemenyi-paley-ternary-torus-critical-prime-onsets.md) uses Fourier decomposition. Here is an exact result in the characteristic where the Fourier transform is not invertible.

Let U_d be the directed Cartesian product of d copies of the directed 3-cycle, and B_d its quotient by the diagonal direction (with edge multiplicities if necessary). Write g_3 for the number of nontrivial cyclic factors in the 3-primary critical group, not the valuation of its order. For d ≥ 2,
```
g_3(U_d) = 3^(d−1) − 1.
g_3(B_d) = 3^(d−2) − 1 + 2^(d−2)   if 3 does not divide d,
           3^(d−2) − 1 + 3·2^(d−3) if 3 divides d.
```
In particular the nine-address base has 3-rank 5, versus 8 upstairs. The rank correction from a radical still recurs at d=6,9,… despite the automorphism surplus occurring only at d=3. Neither rank is a replacement for the full Smith group.

## Modular local normal form, in any odd characteristic

Work over F_p for an odd prime p. On a Cayley digraph of (F_p)^m, the group algebra is R=F_p[x_1,…,x_m]/(x_i^p), where 1+x_i translates a coordinate. The Laplacian is multiplication by its group-ring element; reversing the sign makes no difference. On the cover this element is the linear form sum x_i. On the diagonal quotient eliminate the last translation: its inverse product is the last translation, so the signed Laplacian is multiplication by
```
f = sum x_i + product (1+x_i)^(-1) − 1,   m=d−1 .
```
Its quadratic part is sum x_i² + sum_{i<j}x_ix_j, with Hessian I+J (all-ones J). Thus its rank is m unless p divides d, when its radical is the all-ones direction. In the latter case let t parametrize that direction and choose m−1 complementary coordinates y. On the radical line f=0 identically in F_p[t]/t^p: (1+t)^d=1 there, and m≡−1 mod p. Every first partial also vanishes there, since the original partials restrict to 1−(1+t)^(-d). Consequently f belongs to the square of (y), not just the square of the full maximal ideal.

In either case (take no t in the nondegenerate case), write f=y^T C(y,t)y with C symmetric and C(0,0) invertible of size r=m or m−1. Diagonalize the constant matrix. Symmetric elimination over the local ring, with unit pivots, now gives a congruence to diagonal entries whose ratios to their constant terms are in 1+the nilpotent maximal ideal. Each such ratio has a unique square root congruent to one, by lifting through successive powers of that ideal with 2 invertible. Absorb these roots and the congruence into new y coordinates. Every element of the maximal ideal has pth power zero, so this coordinate substitution respects the truncation; its invertible linear part makes it a ring automorphism. The resulting f is exactly a nondegenerate diagonal quadratic in r truncated variables, with the remaining radical variable free when p|d. This is an equivalence of multiplication operators, not of graph automorphisms.

## Count the blocks at p=3

On a single F_3[y]/y³, multiplication by a nonzero scalar times y² has one block V_2 of length two and one block V_1 of length one. On tensors the operator is the sum of the factor operators. If V_j denotes F_3[t]/t^j, then V_2 tensor V_2 = V_3 + V_1 (the square hits xy nontrivially and the kernel has dimension two). Also V_3 tensor V_j gives j blocks V_3: write t=x+y, and use (t−y)³=t³−y³ with y^j=0 and j≤3. Hence for r≥1, the only non-length-three blocks in (V_1+V_2)^(tensor r) are 2^(r−1) each of V_1 and V_2. Subtract their dimensions from 3^r and divide by 3 for the other blocks. The total kernel dimension is 3^(r−1)+2^(r−1). A free radical variable tensors with three copies of the trivial operator. Upstairs the linear form is just one of the d coordinates after substitution, giving kernel dimension 3^(d−1).

In the full integer Laplacian the augmentation cokernel is the finite critical group and the free summand has rank one. Concretely the column sums vanish and one column is an integer combination of the others (row sums also vanish), so deleting one row and column presents the augmentation cokernel. Thus subtract one from each modular nullity to count the cyclic factors. Direct elimination over F_3 on the original quotient Laplacians gave 1,5,12,34,104,274 at d=2,…,7.

The marked lesson is complementary to [the atlas’s ruling orbit words](https://github.com/eliottcassidy2000/abstract-structures/blob/06b7b6462536a52f605c02338231abfee311542b/abstract-concepts/fermat-ruling-orbit-binary-words-and-collision-norm.md): both separate a shallow rank read from depth of torsion, but the critical-group mechanism here is a quadratic in a truncated group algebra, not a Fermat ruling or an elliptic rank statement.
