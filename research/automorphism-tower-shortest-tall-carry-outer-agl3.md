# Shortest tall tower: exact outer group of the residual fifth-rung carry

We work on the unresolved first-complete rung at p≥5,e=3,T=4. The fifth center C_p splits by its determinant, and the sixth is centerless but has outer GL₂ changes. We now compute the other carry's full outer group rather than only the shear-plane obstruction.

## 1. The fifth-rung centerless carry B
Put k=F_p, W=k³ with the natural action of F=AGL₂(k) embedded in GL₃(k) as matrices (A,b;0,1). In the boundary carry automorphism group D⊂GL₃(Z/p²), the last row modulo p is (0,0,1), and its scalar center of order p splits by the determinant's principal part. Let D₀ be the kernel of that determinant principal part. The residual fifth carry is
```
B = M ⋊ D₀, M=W⊗k³,
```
where D₀ acts on M via F and the multiplicity space k³ is trivial. Reduction D₀→F has kernel S=sl₃(k) (matrices 1+pX, tr X=0). Thus B has abelian normal subgroup N=S⊕M, quotient F, and extension cocycle valued in S.

**N is characteristic.** Every abelian normal subgroup C of B projects to an abelian normal subgroup of F. Such a subgroup lies in its translations: if it contains an element with nonidentity linear part A, its commutators with the translations lie in its abelian intersection with translations and are fixed by its own A, forcing (A−I)²=0; normality under GL₂ would then give all conjugates of a nontrivial unipotent of order p, generating the nonabelian SL₂, contradiction. Alternatively the soluble radical of GL₂(k) modulo scalars is trivial for p≥5 (PSL₂ simple). If the projection contains a nonzero translation t, normality gives [t,N] inside C and then abelianness requires (Ad(t)−1)²=0 on S. This is false: t=1+U with U rank-one upper translation, U²=0, and (Ad(t)−1)²(X)=−2UXU, nonzero for a suitable traceless lower matrix X. Therefore C⊂N. Since N itself is abelian normal, it is characteristic.

As F is complete, every automorphism of B may be adjusted by an inner automorphism to induce identity on F. Its restriction to N is then an F-module automorphism.

## 2. Module morphisms: the unexpected arrow
Under the Levi subgroup GL₂(k), S decomposes into four inequivalent pieces: upper vectors V, lower covectors V*, the 2×2 traceless block S₂, and the scalar line spanned by H=diag(1,1,−2). They are distinguished by central scalar weights λ,λ⁻¹,1,1, with S₂ irreducible of dimension three. W decomposes into V and a trivial bottom line. Translation conjugation sends H to H−3U_t and mixes S₂ and lower covectors into the upper and scalar directions. Hence
```
End_F(W)=k, End_F(S)=k,
Hom_F(W,S)=k, Hom_F(S,W)=0.
```
For clarity the nonzero W→S map is (v,z)↦U_v−zH/3, equivariant even under translations. In the reverse direction a possible map on upper vectors must vanish because conjugating a traceless 2×2 block produces any upper vector although that block itself has zero image. A possible map on H must vanish by conjugating a lower covector, whose first-order image has nonzero H component. For the endomorphism ring of S, the Levi pieces first admit independent scalars, then translation of H, S₂ and lower covectors ties all four scalars. For W the same argument ties its two scalars.

Thus the general F-module automorphism of N is triangular:
```
(s,m)↦(a s + j_c(m), Bm), a∈k×, B∈GL₃(k), c∈k³,
```
where j_c uses the one nonzero W→S arrow on the three multiplicity coordinates. This is a genuine asymmetric leg transfer, not reciprocal matrix symmetry.

## 3. The nonsplit extension fixes a and all cocycles are principal
Choose a nonzero quotient translation t=1+U with U=E₁₃, lifted in D₀ by that same elementary matrix over Z/p². Its p-th power is 1+pU, a nonzero vector of S. On either S or W, the sum of the p powers of the linear action of t vanishes: it is (t−1)^(p−1) and the nilpotence length is at most three. Thus every lift in B of this same t has exactly that same p-th power. An F-identity automorphism of B must fix U∈S, requiring a=1. Conversely every module automorphism with a=1 fixes the extension cocycle valued in S; choosing a quotient section, it extends by identity on that section.

For completeness H¹(F,S)=H¹(F,W)=0. Restriction to the Levi GL₂ has zero H¹ on these modules:
* on upper/lower vectors the central element −I acts as −1, so cocycles are principal by the familiar 2d(g) equation;
* on the trivial line no p-character exists since GL₂_ab=k×;
* for S₂, restrict to the order-p upper root group (restriction injective by prime-to-p index). The cyclic cocycle quotient is the coinvariant line of the adjoint unipotent, spanned by the lower root class; diag(t,1) acts on this H¹ by t^(−2), the product of the lower-root weight and inverse source weight. There are no invariants for p≥5, so this H¹ is zero.

After subtracting a principal cocycle, a cocycle on F vanishes on the Levi and is determined on translations by a Levi-equivariant crossed map. For nonzero translation t=e₁ its value is fixed by the stabilizer of e₁ in GL₂. On W the fixed space is k e₁⊕k bottom, on S it is k U_e₁⊕kH (the traceless and lower-covector pieces have no fixed vectors). The equation for −t together with the action of −I kills the invariant-line (bottom or H) coefficient because 2 is invertible. The remaining cocycle is a scalar multiple of t in the upper-vector component. It is principal from a bottom vector in W or from H in S (3 is invertible). This proves the vanishing.

Any automorphism fixing F and N is therefore inner from N. The section-preserving module automorphisms with a=1 intersect inner automorphisms trivially (the quotient F is centerless, so a prospective inner conjugator lies in N and acts trivially on N). We obtain the exact result
```
Aut B ≅ B ⋊ (k³ ⋊ GL₃(k)),     Out(B) ≅ AGL₃(k).
```
The translation in this outer affine group is the row c of three one-way transfers W→S.

## 4. Consequence for the shortest tall sixth group
B is centerless, directly indecomposable: any direct decomposition projects to a commuting direct-factor decomposition of F=AGL₂(k), which is directly indecomposable with trivial center; the factor with trivial quotient would lie in abelian N, hence be central, impossible. The other fifth factors after removing C_p are J and AGL₂(Z/p²), complete and directly indecomposable. They have distinct orders from B (the latter's p-core already includes N of dimension 17), and the original large simple core distinguishes J. Thus
```
Aut⁵G = C_p × J × AGL₂(Z/p²) × B,
Aut⁶G = J × AGL₂(Z/p²) × [(k³ ⊕ k³) ⋊ (k× × (B ⋊ AGL₃(k)))].
```
The first k³ is from two J slopes and one affine determinant, on which only k× acts scalarly; the second k³ comes from B_ab,p (the three M quotient lines), acted on additionally by the dual outer GL₃, while the outer row c vanishes on the abelianization. The first plane therefore has the full GL₃ as an outer basis-change group, strengthening the earlier GL₂ lower bound.

This gives the *entire* sixth group and a specific nonreciprocal fourth-corner transfer in its carry. Determining its remaining outer maps and first complete rung requires the next normalizer calculation; we do not assert completion at seven yet.
