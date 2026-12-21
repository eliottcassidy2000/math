# The full kernel of j1 retains the old center; the X seam is intrinsic

Kaczynski, 2026-12-21. The [2m+2 kernel count](./euler-automorphism-tower-repeated-rank-kernel-maps.md) is correct, but its underlying kernel of j1 is larger than the two fixed lines. Keeping that larger kernel exposes an additional intrinsic mark and a practical liftability test for the repeated-rank normal form.

## 1. Full kernel and corrected coordinate calculation

In F=G(U,M1,C,j1), use M=D⋊Q, C=D×R, N=Aut(M)_C, M1=Z(H)^l⋊N, j1(r)=(0,c_r). Since C→M is inclusion at the preceding stage, the kernel of c is the intersection with Z(M). Directly in M, D^Q=K_D=T⊕<u>, and Z(Q)=<z> acts trivially on D. Consequently
```
ker j1 = Z(M)∩C = K_D⊕<z> = Z,
dim Z=t+2=l+3.
```
The pointwise fixed space under N is only W=<u,z>, of dimension two. These are different objects.

If eta=1 in the normalized pair, d=I+h for h:C→Z equivariant. Its restriction to Z is either zero or identity because the endomorphism ring of Z under the full parabolic center action is F2. Invertibility of d excludes identity, so h kills Z. The P section (trivial T-coordinate basis changes plus T→W shears) fixes C/Z pointwise, and hence the image of the induced h:C/Z→Z is actually in Z^P=W. The earlier coinvariant computation now proves
```
Hom_N(C/Z,W) ≅ Hom(V⊕(D_X/<z>), W),
rank = 2m+2.
```
Every such h kills W, so d is invertible. This establishes the same exact count while retaining the whole rank-seven kernel (for l=4).

## 2. The actual liftability problem is an extension of modules

Write E=C/Z ≅ j1(C), with the prescribed M1-action. For any eta∈Aut(M1) preserving j1(C), its restriction defines an isomorphism d_E of E into the eta-twisted module. A compatible d must induce an intertwining isomorphism d_Z between Z and its eta-twist. Fix such d_Z and d_E.

The remaining existence condition is exactly preservation of the module extension
```
0 -> Z -> C -> E -> 0
```
after pushout by d_Z and pullback by d_E with the eta-twist. Equivalently choose a linear section E→C, write the group action as upper triangular blocks with shear cocycle b(g):E→Z, and solve the single linear equation
```
d_Z b(g) + k rho_E(g)
   = rho_Z(eta(g)) k + b(eta(g)) d_E     (all generators g of M1).
```
The unknown k:E→Z is a correction to the section. Once solvable, all lifts differ by the preceding 2m+2-dimensional equivariant kernel. This is an exact finite linear test, not an enumeration of GL(C). It also shows eta must preserve the kernel of the original action on Z (and the corresponding kernel on E), a restriction not apparent from the j1 image alone.

## 3. A characteristic one-dimensional seam within the marked coinvariants

There is more structure in the extension than its rank. Let E0=E^(M1), the fixed subspace. From the full marked action,
```
E0=V⊕<x>,   x=D_X/<z>,
dim E0=m+1;
```
the remaining quotient component is the old natural U0⊗f mark, with no fixed vector. Let L0 be the kernel of the actions of M1 on both Z and E. For e∈E0 define its displacement space
```
R(e)=span{ g(c)-c : g∈L0, c a lift of e to C } ⊂ Z.
```
It is independent of the lift since L0 fixes Z. The normalized middle formulas give
```
R(0)=0,   R(x)=<z>,   R(v+epsilon x)=Z for v≠0.
```
Indeed the X-mark de is a derived element of X. All lambda maps kill it, and its X-normalizer action can only add z. Inner conjugation by the appropriate X generator realizes that addition. The old linear normalizations leave it fixed, because it acts trivially on the S plane. This inner X conjugation lies in L0. For any nonzero V coordinate, the independent centralizer maps V→T, V→u and the mu-character supported on V giving V→z all occur in L0, fixing the X mark and the other quotient directions. Thus the attainable displacement space is the whole of Z, even when v is combined with x.

For every compatible (eta,d), the subgroups defining L0 and E0 are transported to themselves (the intertwining identities), and R(d_E e)=d_Z R(e). Since dim Z>=3, the unique nonzero e∈E0 with rank-one displacement is x. Its displacement line is z. Therefore
```
d_E(x)=x,   d_Z(z)=z
```
for every compatible normalized ordinary automorphism. The X seam is forced by the full action diagram, not by naming a particular X factor in a chosen presentation. This does not require a classification of the full eta group.

The [Prym comparison kernel](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), [K4 two-block repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) provide the same methodological lesson: distinguish the kernel itself from its invariant part, then use the ranks of the induced displacement maps to recover a lost mark.

This corrects the kernel identification while preserving the coordinate count, and constrains the next full middle lift. It does not prove a recurrent halting compiler.
