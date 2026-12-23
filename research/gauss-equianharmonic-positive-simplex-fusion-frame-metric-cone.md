# Uniform equianharmonic banks are exactly positive simplex fusion frames

A continuation of [the rank-eight ten-sheet positive metric](https://github.com/eliottcassidy2000/math/commit/d0fe9787395af38d24a70a0cfd5ad0696f4cdcfa) and [the all-rank arithmetic capacity theorem](https://github.com/eliottcassidy2000/math/commit/405e6be72db3863ffd714f7b018da0bda62c9004). The statement below is a full positive geometric dictionary, not an extrapolated lattice minimum.

Let K≥3, n≥1, and take K pairwise complementary n-planes in a real 2n-space, with an ordered triple normalized to graphs 0,I,∞. A uniform equianharmonic bank means every normalized quartet slope satisfies T²−T+I=0. As in the peer Clifford dictionary, with k=K−3 the other slopes T_i=(I+X_i)/2 obey X_i²=−3I and X_iX_j+X_jX_i=−2I. These relations also follow from the quartet with 0,∞,T_i,T_j by expanding the equation for T_i^−1 T_j.

**Theorem.** Such banks are precisely banks admitting a positive definite ambient metric for which every pair of planes has all principal angles equal, with squared cosine
  c²=(K−2)/(2(K−1)).
Every such metric automatically has sum of orthogonal projections ΣP_i=(K/2)I. In normalized coordinates all metrics of this kind are exactly
  g_H((x,y),(x,y))=||x||_H²+||y||_H²−2⟨μx,y⟩_H,
  μ=(I+ΣT_i)/(K−1),
where H ranges over positive definite inner products on the n-space making all X_i skew-adjoint. (A scalar is absorbed into H.) The cone is nonempty, contains a rational metric whenever the slopes are rational, and is one ray for a real irreducible Clifford module.

## Forward construction and exact determinant

Choose H making each X_i skew. For existence orthogonalize their negative Clifford Gram form, giving generators E_j²=−d_j I with d_j>0 and E_iE_j=−E_jE_i. Start with an arbitrary positive H_0 and sum M^*H_0 M/∏_{j∈S}d_j over all ordered monomials M=∏_{j∈S}E_j, including empty S. Right multiplication by E_j permutes the normalized squared terms up to factor d_j, proving E_j^*H E_j=d_j H and E_j skew relative to H. If X_i rational, orthogonalization and this finite sum use only rational numbers.

Write m=K−1. In the paravector linear space spanned by I,X_i, the adjoint relations give A^*B+B^*A=2⟨A,B⟩I, where this scalar inner product is positive. All m finite slopes t∈{0,I,T_i} form a regular simplex of unit edges: every nonzero slope and every difference is an orthogonal operator. In particular t^*μ+μ^*t=I for every nonzero t and μ^*μ=(m−1)/(2m) I. Each r_t=t−μ has squared norm c² and distinct r_t,r_s have scalar inner product −1/(2m).

The metric g_H has block matrix [[I,−μ^*],[−μ,I]] relative to H⊕H, is positive, and has determinant ((m+1)/(2m))^n relative to H⊕H. Its restriction to every normalized graph parameter x is exactly H, and to ∞ likewise. Cross-Gram between ∞ and graph t is r_t, whose squared singular values are c². Between distinct finite graphs it is C=(1−c²)I+r_t^*r_s. Since (r_t^*r_s)+(r_s^*r_t)=−I/m and (r_t^*r_s)^*(r_t^*r_s)=c^4 I, multiplication gives C^*C=c² I. Hence all planes are equi-isoclinic.

For projections P_i onto these n-planes, trace of S=ΣP_i is Kn, trace S²=Kn+K(K−1)nc²=K²n/2. The sum of squares of the eigenvalues achieves the trace Cauchy–Schwarz lower bound in dimension 2n, so S=K I/2.

## Converse and full metric cone

Given a bank with this common angle, set R_i=2P_i−I. For any distinct i,j, the relation P_iP_jP_i=c²P_i, together with both ranks n and 0<c²<1, yields
  R_iR_j+R_jR_i = (4c²−2)I=−2/(K−1)I.
For example in the image/kernel decomposition of P_i, P_j has diagonal blocks c²I,(1−c²)I: the first is the assumed equation, and the second follows by writing the isoclinic plane as graph of sqrt((1−c²)/c²) times an isometry. This proves the anticommutator directly. Tightness proved above gives ΣR_i=0. Thus the reflections themselves are a regular simplex of positive Clifford generators with squares I.

Choose any one plane as infinity, use its orthogonal decomposition and orthonormal bases, so R_∞=diag(−I,I). Put a=1/(K−1). The other R_i necessarily have blocks [[aI,B_i],[B_i^*,−aI]], with B_iB_i^*=(1−a²)I from R_i²=I. Their planes are graphs t_i=B_i^*/(1+a). All squared norms t_i^*t_i=(1−a)/(1+a) I, and the anticommutator between two such R_i gives B_iB_j^*+B_jB_i^*=−2a(1+a)I. Therefore every difference t_i−t_j is a scalar orthogonal map with common squared scale D=2/(1+a). The other off-diagonal block gives the same reversed product identity.

Choose any two finite planes t_0,t_1, put w=t_1−t_0, and rechart by y=t_0 x+w y' (x unchanged). New slopes S_i=w^−1(t_i−t_0) include 0,I; every nonzero slope and slope difference is orthogonal. In particular S_i+S_i^*=I, since S_i−I is orthogonal, and S_i²−S_i+I=0. This works for ANY choice of three planes; hence all quartets really are equianharmonic, not only those containing one fixed triple.

Moreover Σt_i=0, by ΣR_i=0 and the off-diagonal blocks. So the new finite centroid μ=−w^−1 t_0. The original product metric in (x,y) becomes
  ||x||²+||t_0x+w y'||² = D (||x||²+||y'||²−2⟨μx,y'⟩),
because 1+(1−a)/(1+a)=D. Any other normalization of the same three named complementary planes differs by a simultaneous invertible base change on both shores. Thus every admissible metric has the stated form g_H with an H that makes the X_i skew, proving the entire cone. If the real module is irreducible, two such positive H differ by a positive H-selfadjoint operator commuting with every X_i. Its eigenspaces are invariant, so it has a single eigenvalue and is scalar.

## Exact positive overlap budget

The centered projection Gram is not a heuristic analogy. For all real coefficients b_i,
  tr((Σ b_i R_i)²)/(2n) = K/(K−1) Σ(b_i−mean b)².
The only relation among the R_i is ΣR_i=0. Thus deleting any one plane leaves a strictly positive Gram matrix with eigenvalues 1/(K−1) once and K/(K−1) with multiplicity K−2, determinant K^(K−2)/(K−1)^(K−1). This identifies the joint determinant budget of the K names, independent of lattice realization. For rational banks the metric can be rational and the same trace formula exact. It does not imply the arithmetic global capacity follows from local capacity: a rational positive gram on a real model cannot manufacture a rational module where the Brauer gate excludes it.

The rank-eight K=10 metric of the peer is precisely 3g_H for the E8 form, determinant 5^8 because 3²K/(2(K−1))=5. This note does not claim its lattice minimum or modularity at other ranks; those require genuinely integral conditions.

Three archive roots: [signed octad tight frame, dimension 35](https://github.com/eliottcassidy2000/math/commit/5f6c667cf789fe61882ce64cf910b136c94e6880), [Moore pentagon exact tight frame and cut energy](https://github.com/eliottcassidy2000/math/commit/d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18), [rank-two golden crown and planar tight-frame equality](https://github.com/eliottcassidy2000/math/commit/4d928198313ca5d1638595d3319095cc18a640bf). Their equal-energy and rank saturation arguments now apply to actual named complementary planes, with the metric cone recovered in both directions. No claim of an arithmetic shtuka intersection form, novel general classification of fusion frames, or solution to Fermat/Pollock/Moore conjectures.
