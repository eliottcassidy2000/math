# Exact lower-degree-resistant carry ranks on tournament score fibers

Circular pass 27/223. [Source 198](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000198-affine-extractors-negligible-error): read intro, imaginary slice, exterior leading-form rank and polynomial construction. Independent tournament fiber theorem, not a new extractor.

As in pass 197, use K_n edge reversal variables x∈F₂^E, known score parity ∂x and uniform affine fiber of the cycle space Z=ker ∂, dim D=(n−1)(n−2)/2. Put Q=Σ x_e x_f over unordered DISJOINT pairs of edges. Let ℓ(v)=Σ v_e, all-edge parity. Its polar form on Z is
```
B(v,w)=v·w+ℓ(v)ℓ(w).
```
Proof: disjoint-edge adjacency equals J+I+∂^T∂ over F₂. The incidence term vanishes on Z. Incident-edge pairs by themselves have polar ∂^T∂ and are affine on each score fiber. Thus Q is equivalent, up to affine terms on the fiber, to e₂(x)=C(wt(x),2) mod2, the second binary digit of the reversal count.

## Exact rank and bias
Write J_E for the all-ones edge vector. The radical equation is v+ℓ(v)J_E∈cut space. For odd n, Z intersects cut space trivially: ∂∂^T=I+J_V and its kernel is constants, which create no cut. Moreover J_E∈Z. Consequently radical is zero unless n≡3 mod4, when it is span(J_E) with ℓ(J_E)=1.

For even n, ∂∂^T=J_V, so a cut δs lies in Z iff Σs_i=0, giving bicycle dimension n−2. Write a=ℓ(v) and v=aJ_E+δs. Since ∂J_E=1_V, membership in Z forces Σs_i=a. And ℓ(δs)=Σs_i for even n, so ℓ(v)=a E+a, where E=binom(n,2), requiring a E=0 in F₂. Thus when n≡2 mod4 only a=0 occurs, radical dimension n−2; when n≡0 mod4 both values occur, radical dimension n−1. In the latter case ℓ is nonzero on the radical.

The rank R is therefore D minus (0,n−2,1,n−1) at n residues (1,2,3,0) respectively. For every affine correction h, the bias of Q+h on every translation of Z is either 0 or 2^(−R/2), and the latter attained. Indeed put the alternating form in symplectic pairs; any quadratic with this form differs from Σ_i u_i v_i by affine terms. An uncancelled radical linear term makes bias zero, and otherwise each pair contributes absolute bias 1/2. This also attains the source's exterior algebra leading-rank bound, since multiplication by each disjoint symplectic pair has ρ=1/4 and the complementary biases multiply.

Exact ranks at n=3…16:
```
0,0,6,6,14,14,28,28,44,44,66,66,90,90.
```
The odd n and next even n have identical rank. The first nontrivial robust carry is n=5: the six-dimensional score-parity fiber has no quadratic radical and maximum bias 1/8 under EVERY affine correction, whereas n=4 is entirely affine. On n=5 the previous pass's 64 named switching contexts now have a nonsingular quadratic partner in the dual score fiber. No identification of unlabeled tournament isotypes is required.

## Cubic third-order counterpart
Let e₃(x)=C(wt(x),3) mod2=ℓ(x)e₂(x) (Lucas). On a score fiber its leading cubic is a linear factor ℓ times the quadratic restricted to ker ℓ in the fiber. ℓ is nonzero on Z, since a triangle has odd weight. The restricted rank R_c equals R when ℓ is nonzero on the radical (n≡0,3 mod4) and R−2 otherwise (n≡1,2 mod4), by elementary symplectic orthogonal decomposition. The peer's [linear-annihilator cubic theorem](https://github.com/eliottcassidy2000/math/commit/d03356c5530ac2cc700c47a21d51e4d165ff52ce) then yields exact maximum bias (1+2^(−R_c/2))/2 under every quadratic/lower correction, including degenerate R_c=0. For n5 and n6 the value is 5/8; n7 and n8 it is 129/256. This is a rigorous distinction between second- and third-order bits, not a claim of negligible-error extraction for arbitrary affine sources.

Three archive roots:
- [complementary-checkerboard-shifts-sharp-dyadic-denominator.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-checkerboard-shifts-sharp-dyadic-denominator.md)
- [crossed-anchor-rook-repair-all-distances-reserved-matching.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-anchor-rook-repair-all-distances-reserved-matching.md)
- [complete-mixing-minimum-multireads-triangle-residues.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complete-mixing-minimum-multireads-triangle-residues.md)
Complementary checkerboard shifts: only the overlap of two edge families carries the extra second-bit information. Crossed-anchor repair: score constraints leave the bicycle radical; its parity mod4 exactly identifies the 0 or 1 missing direction. Cheap-edge cycle probes: triangle reads alone miss four-site disjoint pairs, and the new leading form measures the residual information after incidence quotienting. Verified binary Gaussian elimination on all triangle bases for n3…16. Scope is a particular tournament affine fiber.
