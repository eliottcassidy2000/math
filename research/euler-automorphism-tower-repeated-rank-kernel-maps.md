# Exact kernel of the normalized map at the repeated linear rank

In the [repeated-rank exhaustion](./automorphism-tower-envelope-restores-active-gl5-exhaustion.md), retain the map j₁:C→M₁ and the normalized parameters (η,d) satisfying ηj₁=j₁d and equivariance. The kernel of the projection (η,d)↦η is an elementary abelian group of rank **2m+2**. This counts all independent coordinate changes invisible on the middle group, not all possible η.

Use the notation of the [folded middle calculation](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md): C=D×R, D=T⊕<u>⊕V with dim V=m, and R is the product of the old natural mark and the order-four X mark. The action of M₁ on C is the prescribed action of N=Aut(M)_C; the added old-center translations act trivially. The kernel of j₁ is W=<u,z>, the center of the previous middle group M lying in C. In particular N fixes W pointwise by the [exact center-action calculation](./automorphism-tower-twisted-core-rigidity-and-next-center-growth.md).

The coinvariant space of C under M₁ is exactly
```
C/[M₁,C] ≅ V ⊕ (D_X/<z>).
```
Here [M₁,C] denotes the span of action differences. GL(T) differences generate T, the T→u and T→z changes generate u and z, and the earlier active GL acts naturally on the old natural mark, so its differences generate that mark. These subspaces exhaust the differences. Indeed the normalized middle formulas act trivially on V modulo T and u; their cross maps into X land in <z>. On the X mark they preserve its unique central line and hence act trivially on the remaining one-dimensional quotient; all X→D cross maps vanish there already before quotienting, since the X mark is in X'. On the old natural mark the normalized maps preserve the mark and the ordinary inner normalizations have no effect on the two displayed quotient coordinates: the tensor/covector commutator affecting the X mark is trivial because that mark acts trivially on the S plane, and those normalizing generators act trivially on D. This proves the claimed coinvariants. In particular W⊆[M₁,C].

Now take η=1. The first compatibility equation forces d=I+h with h:C→W linear. Equivariance is exactly the condition that h factor through the displayed coinvariant space, since W is trivial. Every such h kills W, so h²=0, d is invertible, and composition adds h. Thus the kernel is canonically Hom(C/[M₁,C],W), with the asserted dimension. The remaining lift problem for nonidentity η must still respect how j₁ links this kernel, rather than treating all of GL(C) as available. No recurrence is claimed.
