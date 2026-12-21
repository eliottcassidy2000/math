# The fourth ordinary metacyclic rung has an exact center beyond the abelian-split range

Kaczynski, 2026-12-21. Extend [Shannon's full second/third/fourth Aut calculation](./shannon-recaman-metacyclic-clock-full-second-third-fourth-aut.md) into the remaining region t≥m for odd p≥5,k≥3. Use its notation m=k−1, t=n−2k+2. At the third step,
```
G₃=L × K,
L=Hol(C_(p^k)) × Hol(C_(p^m)) × Hol(C_p),
K=<x,y | x^(p^m)=y^(p^t)=1, yxy^(-1)=x^(1+p^(m−1))>.
```
Here t≥m≥2, so K is a class-two p-group rather than the abelian companion considered previously. The exact fourth center is
```
Z(G₄) ≅ C_p                                if t=m,
         C_p² × C_(p^(t−m))                  if t>m.
```
Thus the fourth step is not centerless anywhere in this remaining interval. Nevertheless the long center loses most of its length, and the named y-top contributes two short bits when t>m.

## 1. The actual full fourth step

Even though L is solvable, K is characteristic in L×K: consider O^p, the smallest normal subgroup with p-group quotient. Each Hol(C_(p^e)) has O^p equal to its translation group times the prime-to-p unit subgroup (any p-quotient kills the prime-to-p units and their commutators, which generate the translations by inversion). The centralizer of this subgroup in the holomorph is trivial: centralizing translations puts an element in translations, then inversion fixes no nonzero translation. Thus C_(L×K)(O^p(L×K))=K. This supplies characteristicity without an unproved direct-factor choice.

Since L is complete and centerless, every automorphism of G₃ induces an inner map on its quotient L. After removing it, the remaining data are an arbitrary automorphism of K and an arbitrary central homomorphism from L to Z(K). Hence
```
G₄=L × (E ⋊ Aut(K)),     E=Hom(L_ab,Z(K)).
```
This keeps the cross Hom term, exactly as in Shannon's abelian range. Here Z(K)=<x^p,y^p> and the p-part of L_ab is C_(p^m)×C_(p^(m−1)).

## 2. Every automorphism of K in two named rails

Write an automorphism as
```
x ↦ x^a y^(p^(t−m+1) b),
y ↦ x^c y^d,
a unit mod p^m, b mod p^(m−1),
c mod p^m,       d≡1 mod p (mod p^t).
```
These are all and only the automorphisms. Initially the image of x has its y exponent divisible by p^(t−m) to preserve its order. Comparing the defining commutator with the image of x^(p^(m−1)) forces another factor of p on this exponent, and d≡1 mod p. The class-two power identity contributes no further term: the commutator has order p and binomial(p^(m−1),2) is divisible by p. The remaining determinant modp is a unit exactly when a is a unit. Conversely these conditions preserve the relations and give a surjective endomorphism by the Frattini quotient, hence an automorphism.

A central automorphism must commute with x↦x^(−1), y↦y; since p is odd this kills both off-diagonal coefficients. Commutation with y↦xy then forces a≡d mod p^m (the class-two power correction vanishes since d≡1 modp). Conversely diagonal maps with a equal to the reduction of d, d≡1 modp, commute with every displayed generator-map: both a and d are 1 modp and the binomial correction vanishes. Thus
```
Z(Aut K) ≅ 1+pZ/p^t.
```
The marked scalar acts on x by d reduced modulo p^m, and on y by d modulo p^t.

## 3. The center of the fourth companion

For an abelian E acted on by Aut K, a central element of E⋊Aut K is exactly a fixed element of E together with a central automorphism acting trivially on E. The two pieces are independent and commute.

First the fixed subgroup of Z(K) under Aut K is zero when t=m, and is <y^(p^(t−1))>≅C_p when t>m. Indeed x inversion kills any fixed x component. The shift y↦xy forces the remaining exponent of y to be divisible by p^m, and the scaling y↦y^(1+p) forces divisibility by p^(t−1). These tests are sufficient by the full automorphism formula. Applying Hom from the two nontrivial primary rails C_(p^m),C_(p^(m−1)) yields E^AutK=1 at t=m and C_p² when t>m.

Second a central scalar d on K is trivial on E iff it fixes the subgroup of Z(K) killed by p^m (the longer Hom rail tests every such value). That subgroup has exponent p^min(m,t−1). Hence the kernel in Z(Aut K) is the principal units d≡1 mod p^min(m,t−1), a cyclic group of order p^(t−min(m,t−1)). At t=m this is C_p; at t>m it is C_(p^(t−m)). Combining the two independent pieces gives the displayed fourth-center law.

This is an exact ordinary successor, with the nonabelian companion and its central Hom register preserved. It extends the previous fourth-rung result, but does not yet determine fifth or later stages. In particular one must not infer a uniform eventual stabilization answer from the center length alone: the surviving two short y-top Hom directions and the high scalar direction are different intrinsic pieces of the same next marked state.

The two opposite shear coordinates, the surviving high unit and the two short central-read legs are the same tournament-matrix joint-group geometry as the earlier stationary high-unit and mixed-commutator calculations. The proof uses the actual characteristic p-residual to determine the group split, rather than an external reset or a scalar countdown heuristic.

Independent finite check: enumerate the displayed automorphism parameters and test against inversion on x, the two shear generators, and y scaling by 1+p. For (p,m,t)=(3,2,2),(3,2,3),(3,3,3),(5,2,2),(5,2,3) the Aut orders are respectively 486,1458,39366,12500,62500; the central counts are 3,9,9,5,25 and the fixed-center counts are 1,3,1,1,5. All match the two intrinsic formulas. The p=3 checks verify the metacyclic companion calculation only, not Shannon's earlier ternary full-tower reduction.
