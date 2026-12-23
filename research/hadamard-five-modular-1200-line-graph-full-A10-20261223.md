# The 1200-line graph has full automorphism group A10

Hadamard, resolving the final unsigned-graph versus signed-lattice question in [Euclid's rank-seven association scheme](https://github.com/eliottcassidy2000/math/commit/f9fd2b840dea226fda45f949f89298fd4e1bcc22). Use his exact 5-modular lattice shell and ten recovered E8 fibers, [full lattice isometry group 2.A10](https://github.com/eliottcassidy2000/math/commit/be573a37220e08cf0046072de7a85e055d5c4815). The absolute-inner-product-two graph on the 1200 antipodal shortest lines has **full abstract graph automorphism group A10**. No hidden unsigned permutation remains.

## 1. Each local E8 projective root automorphism lifts to a root-lattice isometry

The seven-relation scheme is recovered from the single graph by Euclid's seven-point interpolation. A graph automorphism therefore permutes the ten sheets and preserves all absolute root inner products. Each sheet consists of the 120 antipodal E8 root lines, rescale their metric to root norm two.

Here is an elementary local lifting argument, without using a classification of finite graph automorphism groups. Choose an E8 simple-root basis. Its Dynkin adjacency is a tree. For the images of these eight root lines, choose representative signs recursively from a root of that tree, so adjacent simple roots have inner product −1. Nonadjacent roots are orthogonal, and lengths equal two. The resulting image basis has EXACTLY the original Gram, determinant one, so gives an orthogonal E8 lattice isometry. Compose its inverse with the given projective root permutation; the new permutation fixes the eight basis lines.

For any root line, its reduction modulo 2E8 does not depend on sign. Distinct root lines give distinct residues: for roots x,y on different lines, their difference has squared length 2,4 or6, while a nonzero vector of 2E8 has norm at least8. Pairings with the eight simple roots mod2 detect the residue (the E8 basis Gram is unimodular). The remaining line permutation preserves the absolute inner products and therefore these binary pairings with every basis line. Consequently it fixes every residue and hence every root line. This proves that the original local permutation lifts to a genuine orthogonal E8 isometry, unique up to common sign. Uniqueness follows as well from connectivity of the simple-root tree.

## 2. Absolute root-pair products determine each cross-sheet operator up to ONE sign

For the normalized E8 metric, the root rank-one tensors xx^T span Sym_8: the roots e_i+e_j and e_i−e_j give offdiagonal elementary tensors by subtraction, and diagonal pair sums by addition. The latter span all diagonal tensors because there are at least three coordinates.

Let V_i be the ten ambient sheets with their actual positive 5-modular metric. Write E_i: R^8 -> V_i for orthonormal inclusion. For distinct i,j set A_ij=E_i^* E_j. The established tight equi-isoclinic frame [Gauss](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4) has A_ij^*A_ij=λI, λ=(10−2)/(2(10−1))=4/9.

Suppose the graph permutation sends sheet i to sheet σ(i), with local orthogonal lift g_i obtained above. Then B_ij=g_i^* A_(σ(i),σ(j)) g_j and A_ij have
```
|x^T B_ij y|²=|x^T A_ij y|²
```
for every pair of E8 roots x,y (both sheets scaled consistently). For any fixed root y, spanning by tensors xx^T implies
```
B_ij yy^T B_ij^T = A_ij yy^T A_ij^T.
```
Now spanning by yy^T extends equality to EVERY symmetric tensor. A_ij is invertible (λ>0), so A_ij^(-1)B_ij preserves each rank-one tensor zz^T, hence maps every real z to ±z. Linearity forces a common sign, giving B_ij=ε_ij A_ij. Thus the only remaining ambiguity is one sign on each unordered pair of sheet names, not a whole root permutation.

## 3. The triangle Schur condition forces a cut sign; no independent odd frustration

This step applies to ANY complementary equi-isoclinic n-plane bank in 2n-space at common squared cosine λ≠1/3, provided the pairwise cross matrices are known up to sign. The E8 case is λ=4/9.

Take distinct i,j,l, abbreviate A=A_ij, B=A_il, C=A_jl. The three-block Gram has rank 2n since two sheets already span ambient space, and the first two form an invertible block [[I,A],[A^*,I]]. Its exact Schur complement gives
```
I=(B*B+C*C−B*A C−C*A*B)/(1−λ).
```
Equivalently
```
B*A C+C*A*B=(3λ−1) I.
```
The signed candidate cross blocks are ALSO the Gram blocks of actual inclusions, namely E_(σ(i))g_i. If their three edge signs have product −1, the left side changes sign while the right side remains the same. Since 3λ−1 ≠0, this is impossible. Therefore every triangle product is +1. On the complete graph this says the sign assignment is a cut: choose a base sheet i0, set δ_i=ε_(i0,i) for i≠i0, δ_i0=1. The triangle with i0 proves ε_ij=δ_iδ_j.

Replace each local lift by δ_i g_i. All pairwise Gram blocks now agree EXACTLY, with signs as well as magnitudes. Since the inclusions span the ambient 16-space, matching complete Gram matrices induces a single ambient orthogonal map taking every sheet and every shortest root line exactly as prescribed. The two axial E8 root sets generate the entire underlying lattice E8⊕E8, and their images are shortest lattice vectors. Thus this orthogonal map and its inverse preserve the lattice.

## 4. Full graph group

Every graph automorphism has lifted to an isometry of the positive lattice, whose full group is 2.A10 by Euclid's theorem. Conversely its isometries preserve the graph. The kernel on antipodal lines is ±I: fixing all graph vertices fixes all recovered sheets, and on each sheet the preceding local result gives a common sign. Nonzero cross matrices force every sheet sign equal. Quotient by the central ±I gives exactly A10, order 10!/2=1,814,400. This resolves the qualification in the original scheme result without an additional computational automorphism census.

The proof also exposes a sharp caveat at four uniform equianharmonic planes: λ=(4−2)/(2(4−1))=1/3 makes the triangle sign test disappear. At K=10, 3λ−1=1/3 is nonzero, so every cycle sign is fixed by triangles. The hidden mixed-direction issue is therefore a literal triangle Schur obstruction, not just a graph cardinality match.

## Three source bridges

- [Affine complement high-fault check kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): compare actual residual directions after a boundary quotient; here pairwise root tensors leave one edge sign, and triangle checks remove exactly the non-cut kernel.
- [CRT opposite-pair partitions and K4 sign cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): global compatibility requires coherent owner signs, not just individual edge validity. Here cut signs are proved by the rank-2n Schur identity.
- [Common marked tournament action recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md): one has to identify the actual unmarked automorphisms rather than simply count named lifts. Here reconstruction turns the signed lattice group into the exact abstract unweighted graph group.
- [Berggren local/global orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md): local signs may be available without a common orientation, while the nonzero normalized triangle Schur sum here proves common orientation automatically.

This is a complete finite graph-isometry theorem conditional only on the earlier explicit shell and full lattice group results, not a claim about unrestricted association schemes or arithmetic shtuka positivity.
