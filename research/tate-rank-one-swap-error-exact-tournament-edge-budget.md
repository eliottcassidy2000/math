# A sharp low-rank-error swap obstruction is exactly a tournament edge count

The [Tate preprint, §§1 and 2](https://raw.githubusercontent.com/openai/math/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L449-L549) uses rank fractions to amplify an arithmetic comparison and then approximate a register exchange. It is important not to confuse the rank of a linear operator with its rank after repartitioning its four indices. Here is a sharp finite theorem about these two notions, complementary to the [single-seam bit-budget theorem](chan-pak-single-seam-exact-communication-residue-register.md).

## Theorem (any field)

Let V have dimension d≥2 and S:V⊗V→V⊗V be the swap. For an operator T, let R(T) be the realignment grouping its first output and first input indices against its second output and second input indices. Its rank is the minimum number of simple operators A⊗B summing to T. Then
$$\min_{\operatorname{rank} E\le1}\operatorname{rank}R(S-E)=\binom d2.$$
In other words, a rank-one error in the original operator can suppress more than half of its apparent tensor communication dimension, but cannot suppress any more than that. The surviving dimension is exactly the number of independently orientable arcs of a labelled tournament.

### Proof of lower bound

A rank-one E=uvᵀ gives R(E)=A⊗B by reshaping u,v into d×d matrices. R(S) is again the swap matrix. Multiplying on the right by S shows that the kernel dimension of R(S-E) is the dimension of solutions
```
X=A Xᵀ Bᵀ.
```
Iterating twice gives X=(AB)X(BA)ᵀ. Thus X lies in the tensor product U⊗W of the stable images U=im(AB)^d and W=im(BA)^d. A maps W into U and B maps U into W, and their composites are invertible on the respective stable images. In particular both maps are bijective and the two stable dimensions coincide, say r≤d. In chosen bases we are reduced to invertible r×r matrices.

Write X=A Y, so Y=Yᵀ C with C=Aᵀ Bᵀ. Extend the field to an algebraic closure (rank is unchanged), then triangularize C by similarity P⁻¹CP and transform Y by the congruence PᵀYP. For upper triangular C, whenever i>j,
```
Y_ij = sum_{k≤j} Y_ki C_kj.
```
Every term on the right is strictly above the diagonal. Thus the lower triangle is determined by the closed upper triangle, and the solution space has dimension at most r(r+1)/2≤d(d+1)/2. This proves rank at least d²−d(d+1)/2=binom(d,2), over every field, even characteristic two.

### Sharp construction and integral gluing

Take E=vec(I)vec(I)ᵀ, ordinary rank1. Then R(E)=I_d⊗I_d. The realigned S−E is S−I: on diagonal cells it vanishes, and on every pair (i,j),(j,i) it has one rank-one block. The image has integral basis e_i⊗e_j−e_j⊗e_i for i<j; every nonzero Smith invariant is1. This works in characteristic two as well, where subtraction becomes XOR.

The table is literal:
```
d  cells  surviving independent edge directions
3    9    3
4   16    6
5   25   10
8   64   28
```
The last two columns are precisely the square-matrix and tournament coordinates. In this model the diagonal and paired directions vanish by one low-rank correction on the *other* grouping of the indices.

## Tensor amplification becomes a warning, and an exact resource construction

Write T=S−E. Since rank E=1, for r factors
$$\rho(S^{\otimes r}-T^{\otimes r})\le r/d^2.$$
This follows by telescoping and submultiplicativity, as each summand contains a rank-one E. After regrouping the r left and r right registers, however, the simple-operator rank of T^⊗r is exactly binom(d,2)^r. Relative to the exact swap's d^(2r), that is ((d−1)/(2d))^r. Taking d→∞ and r=d gives vanishing ordinary rank error alongside exponentially small *relative* realigned rank.

This is not a counterexample to the Tate preprint's distinct small-block communication lower bound. It explains why a rank proof cannot merely use a flattening's rank and assume that ordinary rank error remains small under another flattening. A geometric comparison must establish a stronger preserved structure.

Connections with prior work: K4's six arc directions are the exact exterior seam, the square tiling's reflected diagonal is removed by realignment rather than erased from the original matrix, and the integral comparison-algebra mixed direction illustrates why both lattice reductions can underreport the overlap. The two-index transpose becomes an adaptive perspective on one four-index object. No analogy to a proof of the Tate conjecture or Chan–Pak is asserted beyond this finite resource theorem.
