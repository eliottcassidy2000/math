# Elliptic torsion addition: exact field prices and intrinsic tournament towers

The [Feng survey](https://arxiv.org/abs/2612.21913) asks what a change of representation hides in a tensor cost. Here is a finite exact bridge with both rank over different fields and ordinary automorphism towers. No assertion about Tate, BSD or global elliptic rank is needed.

## 1. The addition tensor has an exact arithmetic rank gap

Let A=E[p](algebraic closure)=C_p^2 for an elliptic curve in characteristic different from p. In a named torsion basis the array T(x,y,z)=1[x+y=z] is the multiplication tensor of k[A]. Over Q its algebra splits as Q times p+1 copies of Q(zeta_p), one for each projective character line. Thus its ordinary tensor rank is
```
R_Q = 2p^2-p-2.
R_R = (3p^2-1)/2.
R_C = p^2.
```
Proof: the [Alder--Strassen lower bound](https://epubs.siam.org/doi/10.1137/S0097539703438277) for a finite-dimensional unital algebra of dimension n and t maximal two-sided ideals is 2n-t. Each field factor of degree d has an upper algorithm with 2d-1 products by polynomial interpolation over an infinite base field. Sum these algorithms. Over R nontrivial characters pair by complex conjugation. Over C the Fourier transform diagonalizes the group algebra to p^2 scalar factors. In particular p=3,7,11 gives rational ranks 13,89,229; complex ranks 9,49,121.

This extends to tensor powers: T^tensor m is multiplication in k[C_p^(2m)]. Over Q its rank is 2p^(2m)-1-(p^(2m)-1)/(p-1), since nontrivial characters have Galois orbits of size p-1. Its asymptotic rank is p^2 in all three fields, even though the exact finite price differs. The splitting-field issue is therefore a finite arithmetic defect, not an exponential lower bound.

For a cyclic order-p^2 point group C_(p^2), the rational rank is 2p^2-3, from factors Q, Q(zeta_p), Q(zeta_(p^2)). Difference from the elementary group is p-1. Over R or C the two ranks agree. Over a finite field F_l with l != p and enough elements for interpolation (l>=2 ord_(p^2)(l)-2 suffices), use d=ord_p(l), D=ord_(p^2)(l). Elementary group factor count =1+(p^2-1)/d; cyclic count =1+(p-1)/d+(p^2-p)/D. The exact rank gap is (p^2-p)(1/d-1/D). It vanishes iff the order does not grow at the second prime-power level. This is precisely a marked lifting test, not a claim about prime-density or GRH.

The rational algebra automorphism group for the elementary group is C_(p-1) wreath S_(p+1): the cyclotomic factors are freely permutable. The intrinsic group-basis relation x+y=z instead has permutation automorphisms GL_2(p). The origin-free four-variable parallelogram x-y+z=w has the affine group as permutations (subtract the image of 0, then apply x+z). The distinctions matter when one forgets the basis or changes fields.

## 2. Tournament line marks

For p=3 mod4 use p+1 lines with representatives (1,j), j=0,...,p-1, and (0,1) for j=p. For every line choose one sign bit. Direct a Cayley edge u->v iff v-u=s times its line representative, with Legendre sign of s equal to the chosen sign. Translation symmetry and nonzero square scalars always survive. In the origin-free addition-marked model the full group is V semidirect H, V=F_p^2, H the linear signed-line stabilizer. The GL_2 action on binary line words has effective order 2p(p^2-1), because the kernel consists exactly of nonzero square scalars (fix every projective line, then scalar).

Exact orbit counts by EFFECTIVE stabilizer order:
```
p=3:  {3:1}
p=7:  {3:1,21:1}
p=11: {1:1,3:1,5:1,55:1}
p=19: {1:73,3:10,5:1,9:1,171:1}
```
The zero word is the lexicographic tournament Paley(p)[Paley(p)], with enlarged unmarked wreath-product group. For p=7 and 11 every nonzero orbit representative has no extra unmarked automorphism: exact vertex-fixed directed equitable-refinement search confirms every automorphism fixing 0 is linear. There are four cases:
```
p  mask  linear H  full graph Aut order  refinement nodes
7    1      9             441                13
11   1     25            3025                31
11   3      5             605                 6
11  13     15            1815                16
```
No unmarked claim at p=19.

## 3. Ordinary towers, not marked-only groups

For a subgroup H of GL(V) containing a nonidentity scalar with no nontrivial normal p-subgroup and acting faithfully on V, the abstract finite group G=V semidirect H satisfies Aut(G)=V semidirect N_GL(V)(H). Proof: V=O_p(G) is characteristic. Every automorphism induces L on V and h->LhL^-1 modulo V. After this change the complement image is a cocycle c on H. A central scalar z satisfies (z-I)c(h)=(h-I)c(z), so the cocycle is a coboundary. Hence the automorphism is a translation conjugation followed by the linear normalizer. Center is trivial by the same nontrivial scalar and faithfulness; the formula applies again if the normalizer has no normal p-subgroup.

In the four actual unmarked nonlexicographic groups above the next groups have orders
```
441  -> 3528    -> 3528
3025 -> 24200   -> 24200
605  -> 1597200 -> 1597200
1815 -> 29040   -> 29040
```
The H in the first two cases is the split torus of square diagonal scalars. Its normalizer is the full monomial group (orders 72 and 200). H at mask3 is scalar C5, so its normalizer is GL2(11), order13200. H at mask13 is cyclic15 in the nonsplit torus, generated by matrix [[2,2],[7,6]], with full normalizer order240. The normalizers are self-normalizing by exact finite enumeration. Their normal p-subgroups are trivial by orders, except GL2(11) where distinct Sylow 11 groups and their order 11 show O_11=1. Thus the actual next groups are complete, and every listed tower has one strict step.

Ordinary rank is identical for all masks at fixed p: the addition tensor did not change. The tournament orientation and ordinary automorphism tower carry information absent from that rank. In contrast the rank change at field extension distinguishes cyclic from elementary group structure. This is a proof-level dictionary between arithmetic tensor geometry and symmetry towers, not a reduction of Collatz.

## 4. Replay pseudocode

Enumerate GL2(p), and for each matrix compute the signed permutation of the p+1 lines. For each element apply it to every previously unvisited binary word. The resulting orbit size divides 2p(p^2-1); count the corresponding stabilizer size. In the unmarked search individualize origin, start partitions P=Q=([0],remaining). Repeat refinement: in each matched cell split both sides by the vector of outgoing arc counts to every currently named cell. Reject unequal cardinalities. Select a nonsingleton cell of minimum size and individualize its first element against each target element of the matched cell. At a discrete partition verify every arc, then compare every permutation value at x e1+y e2 to x f(e1)+y f(e2). This exhausts origin-fixing permutations; no assumption that an automorphism is affine. Normalizer computation tests g H g^-1=H on generating sets by enumeration of GL2(p). For p=7, mask1, H generators diag(1,2),diag(2,1). For p=11 mask1, diag(1,3),diag(3,1); mask3, diag(3,3); mask13, as above. A second exact normalizer census returns each normalizer itself.
