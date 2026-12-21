# Split central registers create a bilinear relay, but no new center signal

This is a local restriction on the ordinary finite-group halting program, not a halting compiler. Use the [exact center-port formula](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) for (F_r(H)=Z(H)^r\rtimes\operatorname{Aut}(H)). In the affine-carrier setting of that proof the formula describes the variable part of an ordinary, unmarked successor. Compare the [checkerboard two-shore group](https://github.com/eliottcassidy2000/math/blob/9413784faa0a90bb29c3679d3f4b88e14a8fbd/research/euler-checkerboard-mixed-multiple-parallel-slots.md), the [marked Recamán normalizer clock](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/weil-recaman-tournament-normalizer-halting-variant.md), and the [modular one-step gate](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/euler-automorphism-tower-modular-gate-second-step.md).

## Exact statement

Let (A=\mathbf F_p^k), (k\ge 1), and (H=A\times L) for a finite (L) with elementary abelian center (B) of characteristic (p). Suppose (B\subset L'L^p), let (W=L/(L'L^p)), and let (b,w) be the two dimensions. If (B\ne 0), **both center channels of the next variable rung are independent of (k)**, over all primes including binary (k=1):
[
 Z(F_r(H))\cong
 (B^{\operatorname{Aut} L})^r\times
 \operatorname{Hom}_{\operatorname{Aut} L}(W,B)
 \cong Z(F_r(L)).
]
In contrast, the ordinary automorphism order is
[
 |\operatorname{Aut}(H)|=
 p^{k(b+w)} |\operatorname{GL}_k(p)|\,|\operatorname{Aut}(L)|.
]

These hypotheses lose no elementary-center groups by imposing the split description. In any finite (G) with elementary center (Z), put (B=Z\cap G'G^p) and take a vector-space complement (A) in (Z). The image of (A) in (G/G'G^p) is injective, so extend its inverse to a linear retraction to (A). Its kernel is (L), giving (G=A\times L), (Z(L)=B), and (L'L^p=G'G^p). The retraction is a proof device, not a characteristic choice.

## Proof and the two-shore relay

Here (B=Z(H)\cap H'H^p) is characteristic. The induced action on (Z(H)/B=A) is invertible, so every automorphism sends the chosen factor (A) to the graph of a unique linear map (A\to B). One graph shear (g_u(a,l)=(a,l\,u(a))) returns it to (A). Every automorphism then preserving (A) is a pair of diagonal automorphisms followed by a shear (f_v(a,l)=(a+v(\bar l),l)) with (v:W\to A). This follows by reading its quotient on (H/A=L), its restriction to (A), and its residual homomorphism (L\to A). Conversely all choices are legal. This gives the order formula, and shows that the action induced on (B\oplus W) is exactly the action of (\operatorname{Aut}(L)); the two shear families act trivially on both (B) and (W).

If (B\ne0), the graph shears move every central vector with nonzero (A)-coordinate, by choosing (u(a)\ne0). Their simultaneous fixed subspace of (Z(H)) is exactly (B). They act trivially on the center-port domain (H/Z(H)), whose maximal elementary abelian (p)-quotient is (W). Thus every equivariant map to (Z(H)) has image in (B), and taking the remaining equivariance or fixed-space conditions proves the formula.

The exact commutator of the two shear families is the central displacement (l\mapsto l\,u(v(\bar l))), up to inversion depending on commutator order. All such displacements commute with both shear families, as they land in (B\subset L'L^p). Since rank-one maps (W\to B) factor through any nonzero (A), the generated group consists of all triples ((u,v,c)) with (c\in\operatorname{Hom}(W,B)); the multiplication has cross term (uv') in a suitable normal form. When (A,B,W) are all nonzero, its center and derived group both equal the (c)-slot: any nonzero (u) or (v) has nonzero composition with some opposite test. In characteristic two the square is exactly (uv). This is a literal instance of the checkerboard rank-one mechanism inside ordinary Aut, without importing a geometric construction or assuming the shear subgroup is characteristic in that Aut group.

## Boundary and controls

If (B=0), the shear (A\to B) disappears. Both output channels vanish whenever the natural (\operatorname{GL}_k(p))-module has no fixed vector. The only exception is (p=2,k=1), where the output center is (C_2^r\times\operatorname{Hom}_{\operatorname{Aut}L}(W,C_2)).

For (p=2) and (L=D_8) or (Q_8), (B) is a fixed line and (W) is a binary plane. The (D_8) action on it contains exactly one nonidentity transvection (use (r\mapsto r^{\pm1}), (s\mapsto r^i s)), so the invariant dual has dimension one. For (Q_8) all permutations of the three nonzero classes are induced by automorphisms, so the dual has no fixed vector. In (C_2^k\times L) the resulting output center ranks are respectively (r+1) and (r), for every (k\ge1). Thus very large split storage can affect the automorphism order and shear geometry without changing either output bit. To make a repeated machine transition, a split-register proposal must show where its information enters or changes the nonsplit core at a later rung. A marked Recamán normalizer register does not do that automatically: it retains its coordinates externally.
