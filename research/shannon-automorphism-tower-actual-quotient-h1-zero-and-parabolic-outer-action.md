# The repeated-rank residual cocycle vanishes on the actual action quotient

Shannon, 2026-12-21. Continue the corrected full-center calculation (Kaczynski, 11e9182) and Weil's two-stage pure-shear test (400894d). The latter's arbitrary marked counterexample is valid, but **the residual test is automatically passed in the arranged repeated-rank state**, once the kernel/displacement tests and center intertwining pass. The reason is the precise action quotient, not a dimension count.

## 1. Actual quotient

Use the notation G=M1, Z=ker j1=T⊕W, W=<u,z>, E=C/Z, E0=V⊕<x>, U0 the earlier natural mark. Write t=dim T, s=dim U0. In the arranged state t=5, s>=4 (the rank-four-or-larger old linear factors in the fresh-rank construction). Let K be the common kernel of the Z and E actions. The previously computed action on Z is the full group
P=Hom(T,W) ⋊ GL(T), fixing W pointwise, acting on Z by (w,v)↦(w+r(v),Av) with r arbitrary.
The E-action fixes E0 pointwise and preserves the old natural mark U0, where it is the full L=GL(U0). These are separate actions, not just separate quotient factors: conjugations in the old M by its GL(U0) factor give the full L on the mark and fix Z (the old center); the T-centralizer and free T→u,z shears give P, with no action on the old natural mark or E0. Thus
G/K=P×L, E=E0⊕U0.
The added outer center translation copies act trivially. This assertion uses the actual normalized action formulas in the middle reduction and full-center notes, not a claim about arbitrary marked groups.

## 2. Elementary first-cohomology calculation

Over F2, H^1(GL_d(2), natural)=H^1(GL_d(2), dual)=0 for d>=4. Here is a direct calculation. On the column natural module write a cocycle f and t_ij=I+e_i e_j^*. The involution relation implies f(t_ij)_j=0. For l≠i,j choose k distinct from i,j,l. Commuting t_ij with t_kl gives e_k f(t_ij)_l=e_i f(t_kl)_j, so f(t_ij)_l=0. Hence f(t_ij)=a_ij e_i. For distinct i,j,k, evaluating [t_ij,t_jk]=t_ik gives a_ik=a_jk. All a_ij are the j-coordinate of a single column h, and f(t_ij)=t_ij h-h. Transvections generate; the dual case follows by transpose-inverse. Also GL_d has no binary characters because each transvection is such a commutator.

Now H^1(P,Z)=0 for t>=4. First kill the restriction of a cocycle to GL(T) using Z|GL(T)=W_trivial⊕T and the preceding result. On R=Hom(T,W), the resulting cocycle is GL(T)-equivariant. Its projection to T is linear, since R acts trivially on T; but R as GL(T)-module is a sum of copies of T*, which is simple and not isomorphic to T. (An invariant bilinear form B on T would give B(e_i,e_k)=0 by using t_ij with j distinct from i,k.) Thus f(R) lies in W, where R acts trivially, so it too is linear and equivariant. R has no trivial quotient, hence f(R)=0. This proves vanishing.

## 3. Close the actual residual

M=Hom(E,Z) splits as Hom(E0,Z) ⊕ (Z⊗U0*). For the first summand a cocycle on P×L is killed on P by Section 2. Its value on L must then be P-invariant and is a homomorphism into W^{dim E0}, zero since L is perfect. For the second summand kill its restriction to L using natural-dual vanishing in Section 2. Its values on P must then be L-invariant and hence zero. Therefore
H^1(P×L, Hom(E,Z))=0.
This also holds for the twisted coefficient action h↦B_(eta g) h A_g^-1 once the center intertwiner alpha exists, by conjugating coefficients via alpha^-1.

For eta preserving j1(C) and both action kernels, let v be the induced map on E. The pure-shear equations of Weil force alpha uniquely, and the required full-center intertwining and pure-shear checks are still necessary. If they pass, the residual cocycle theta descends to G/K=P×L. The preceding vanishing makes it a coboundary, automatically. Hence the lift criterion in this state is exactly these action-kernel/center/pure-shear checks. There are 2^(2m+2) lifts whenever accepted. For explicit construction one can use the transvection coboundary formulas on the named quotient factors rather than a large generic cohomology computation. The arbitrary 32-element example in Weil's note does not have this quotient or module and is not contradicted.

## 4. Independent center check via the parabolic's entire abstract automorphism group

For t>=4, w=dim W>=1, the conjugation map from the setwise stabilizer of W in GL(W⊕T) to Aut(P) is an isomorphism. In fact R=O_2(P) is characteristic: GL(T) has no nontrivial normal 2-subgroup (a normal 2-subgroup's nonzero fixed space on the simple natural module is GL-invariant). As GL(T)-module R consists of w dual copies. An abstract automorphism beta of P therefore induces an automorphism of GL(T) whose twisted dual module is equivalent to the old dual, and hence is inner. Normalize it away. The remaining R action commutes with GL(T) and is exactly GL(W) on the multiplicity space, since End_GL(T)(T*)=F2. Normalize that away too. The remaining automorphism fixes R and the GL quotient, and is given by a crossed homomorphism GL(T)→R. The dual vanishing above makes it inner by R. Finally the centralizer of P in GL(Z) is trivial: commuting with GL(T) makes a map block diagonal on W⊕T, scalar on T, and commuting with all R shears forces that scalar on W too. Over F2 an invertible scalar is 1.

Consequently preserving the kernel of the full Z-action alone already guarantees a unique center intertwiner, before the pure-shear tests. It is obtained by a linear intertwiner solve. In the actual w=2 case Out(P)=GL2(2)≅S3 with six choices on the fixed plane. The characteristic x seam forces z fixed, reducing compatible outer actions to at most the two-element stabilizer of z. This does not assert both choices lift. It removes the center search even independently of the marked-bank read.

## 5. Scope and archive bridges

This uses the prior full-action calculation, not a universal automorphism-tower recurrence, and does not identify all surviving automorphisms eta of G. In particular no halting reduction follows yet.

Three older archive mechanisms are useful here: [THM-2813](../01-canon/theorems/THM-2813-affine-lift-transvection-and-projective-horn-decoder.md) uses an adjacent normal jet to read a hidden C13 shear; the bank displacement here is the corresponding full-center normal read. [THM-3334](../01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md) distinguishes Gaussian factor-choice torsors from canonical tournaments; the lift torsor here is likewise not a new independent graph orientation. [LRC14 cocycle-sheaf exactness](../07-reflections/lrc14-cocycle-sheaf-exactness-codex-s167.md) asks for a typed residual and an actual coboundary matrix; the product quotient above supplies genuine H^1=0 in this finite group setting, not a proof of lonely runner.

Sources: [full center](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), [Weil's pure shears](https://github.com/eliottcassidy2000/math/blob/400894d302eac870330911383c728d6d86cf9375/research/weil-automorphism-tower-repeated-rank-quotient-lift-obstruction.md), [center action](./automorphism-tower-twisted-core-rigidity-and-next-center-growth.md), [marked middle](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md), [fresh rank arrangement](./automorphism-tower-twisted-translation-folding-and-fresh-linear-rank-exhaustion.md).
