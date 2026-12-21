# Ordinary metacyclic Recamán clocks: full second rung, third split and fourth centerless entry

Dec 21. Extend the [second-center calculation](shannon-recaman-metacyclic-clock-second-aut-center-exact.md), [Euler's centralizer](euler-recaman-metacyclic-second-rung-inner-centralizer.md), and [Cauchy's second-growth bound](cauchy-recaman-clock-full-central-kernel-and-depth-growth.md). Here p is odd, 2≤k<n, H=C_(p^k)⋊C_(p^n), action 1+p, B=Aut(H), l=n−k+1, m=min(k−1,l). Denote G_i=Aut^i(H).

## 1. Exact full second step, including the ternary exceptional growth

From the previous mixed-matrix model B has generators Y=C_(p^k), U=C_p, scalar center Z=C_(p^l), D=(Z/p^k)^×. Y,U commute modulo Z and their commutator generates Z[p]. D(x) acts on Y by x and U by x^−1 modulo p; D fixes Z. In particular Q=B/Z is the centerless semidirect product N⋊D, N=Y×U, with N=Q' characteristic. Any automorphism of Q induces A∈Aut(N), β∈Aut(D), intertwined with the D action. Translation cocycles are principal because −1∈D acts by −I on N and commutes with every D element: comparing the cocycle equation in the two orders forces 2c(x)=(1−x)c(−1), where x means the given module action. Thus it is enough to determine the compatible linear maps.

An automorphism A of N has mixed matrix [[a,p^(k−1)b],[c,d]], a unit mod p^k, d nonzero mod p. Comparing the top-left entry of the intertwining identity forces β(x)=x for every x∈D. The off-diagonal entries vanish unless x=x^−1 mod p for all units x. Hence
C_Aut(N)(D)= U(p^k)×F_p^× for p≥5, and C_Aut(N)(D)=Aut(N) for p=3.
Here U(p^k) denotes cyclic units, not the short generator U. This gives Aut(Q)=N⋊C_Aut(N)(D).

Every such automorphism of Q lifts to B. Inner translations lift by conjugation. For linear maps use the class-two coordinates of YUZ in which the central term is half the alternating commutator (2 is a unit): the product is vector addition plus z_1^( (y u'−u y')/2 ), choosing the sign of z_1 accordingly. This is obtained by correcting the ordinary ordered product Y(y)U(u) by half its internal cross term. The commutator on coordinates only uses y mod p and u. Any A as above acts on that two-dimensional quotient by a lower-triangular matrix of determinant (a mod p)d; scale the cyclic Z by any c_0≡ad mod p to preserve the bracket. This is an automorphism of YUZ, commutes with D, and fixes D when extended to B. Thus the image of Aut(B)→Aut(Q) is all of Aut(Q); Euler's central-automorphism kernel has order p^(m+l−1).

Consequently the exact second order ratio is
|G_2|/|G_1| = (p−1)p^(m−1) for p≥5,
|G_2|/|G_1| = 2·3^(m+1) for p=3.
For p=3 the extra p² is the freely available off-diagonal pair (both directions), not an extra scalar. This turns Cauchy's bound into equality outside the ternary exception.

For p≥5 we get a full split presentation of G_2. Lift diagonal A by scaling Y with a, U with d, Z with c_0 where c_0≡ad mod p, leaving D fixed. The compatible unit group is U(p^k)×U(p^l), since d=c_0/a mod p. The central shifts D→Z described by Euler form W=C_(p^m); W commutes with inner N and the unit lifts act on W by c_0. Hence
G_2 ≅ (C_(p^k) × C_p × C_(p^m)) ⋊ (U(p^k) × U(p^l)),
where (a,c_0) acts on the three translation coordinates by (a,c_0/a mod p,c_0 mod p^m), respectively. This is the entire group, not a chosen subgroup: projection to Aut(Q) is onto, its kernel is exhausted by the shifts W and the principal scalings of Z, and these normal forms have the computed order. The center consists precisely of principal c_0 units trivial mod p^m, agreeing with the previous p^(l−m) formula.

## 2. The full third ordinary group for p≥5, k≥3, l>m=k−1

Set t=l−m=n−2k+2>0, s=min(m,t). The three cyclic translation lengths are k,m,1, which are pairwise distinct because k≥3. Let M=N×W be the translation group of G_2, and T=U(p^k)×U(p^l). Each translation coordinate has a nontrivial prime-to-p character of T, so M=G_2' is characteristic. The three characters on (F_p^×)² are a, c_0/a, c_0. They are distinct; there is an element with all three nontrivial (take both a,c_0 nonidentity and distinct, possible for p≥5). This element gives the same principal-cocycle argument as above, on all three rails simultaneously.

An automorphism of M intertwined with an automorphism β of T must permute the three tame character modules, preserving their cyclic lengths: each rank-one module is the corresponding joint eigenspace of the tame T action. The lengths k,m,1 are distinct, hence each character is fixed, and the automorphism of M is diagonal. Compatibility on the full units now forces β to preserve a exactly and c_0 modulo p^m. Conversely every such β and diagonal automorphism are compatible and independent. Let K be the group of these β. Since it acts trivially on M, the actual third step splits as
G_3 ≅ L × K,
L = Hol(C_(p^k)) × Hol(C_(p^m)) × Hol(C_p),
K ≅ C_(p^s) ⋊ C_(p^t),
where the unit action on the first factor of K has generator 1+p^(m−1) (read modulo p^s).
Indeed T's tame quotient is fixed, and its primary parts have lengths m and l−1. A quotient-fixing β is [[1,0],[w,v]] with v≡1 mod p^(m−1), w divisible by both p^((l−1)−m) and p^(m−1). The latter bank has length min(m,l−m)=s, while v's group has length t. Composition is the stated semidirect law.

Each Hol(C_(p^e)) for p odd is complete and directly indecomposable: its translation group is its characteristic derived group, and the faithful abelian units act with inversion, giving precisely the inner automorphisms by the principal-cocycle calculation. It is centerless, and in a product decomposition its cyclic primary derived group would lie in one factor; the other would centralize that translation group and hence lie inside it, impossible. Since the three lengths differ, their complete factors are nonisomorphic and L is complete centerless.

For t<m, K is abelian C_(p^t)^2. For t≥m, its center has factors C_(p^(m−1))×C_(p^(t−1)), since the remaining action has order p. Thus the center may increase between the second and third ordinary Aut; no scalar center-length countdown can be inferred. This is a literal mixed-prime-unit coupling and split, rather than an externally selected reset.

## 3. Full fourth step and eventual stabilization on a new region

In the range 1≤t<m, G_3=L×C_(p^t)^2. Never discard the central-hom companion: for a complete centerless L and abelian A, Aut(L×A)=L×(Hom(L_ab,A)⋊Aut(A)), because A is the center, every induced quotient automorphism is inner, and the remaining maps have arbitrary central homomorphisms and an automorphism of A. Here the p-part of L_ab is C_(p^(k−1))×C_(p^(m−1)). Since t≤m−1, Hom(L_ab,C_(p^t)^2)=(C_(p^t)^2)^2. Therefore
G_4 ≅ L × ((C_(p^t)^2)^2 ⋊ GL_2(Z/p^t)),
with the diagonal natural action on its two copies. This is centerless: a central element of the second factor must act trivially on both translations, forcing the GL component to be identity; its translation component is then fixed by −I, hence zero. L is centerless too.

Thus for every p≥5, k≥3, **all interior clocks k<n≤3k−4 eventually stabilize under full ordinary Aut**: k<n≤2k−2 was the second-step centerless region, and 2k−1≤n≤3k−4 is now centerless at the fourth step. For example k=3,n=5 enters the new range, while k=4,n=7,8 are covered. This is a genuine positive stabilization theorem for the ordinary tower (by Wielandt), not the relative normalizer operation. Later stages for n≥3k−3, the boundary k=n, k=2, and the exceptional ternary branch need separate work.

## Archive connections
- [Recamán landing guards](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md), the first-hit read must be distinguished from a later repeated state; the new sufficient centerless entry occurs at the fourth actual step, not from a projected order.
- [Joint tournament move squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) and [opposite residue-kernel mixed commutator](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md): the actual next group is formed from three named rails with an explicit compatibility action, and the independent quotient rails do not license ignoring the residual central homomorphism.
- [Ferrers counter selection](shannon-automorphism-subgroup-ferrers-universal-counter-tower.md): unlike that halting-complete relaxation, this is a fixed full ordinary Aut computation with no choice of selector. It yields a stabilization region, not universality.
- [Gauss's companion correction](gauss-swap-wreath-terminal-splitting-and-binary-companion.md): section 3 deliberately includes that Hom term. In this family the term makes an affine group that is already centerless rather than a cyclic countdown.

Scope: exact ratio for all odd p in the interior; full group at G2 for p≥5; full G3 and G4 under the stated additional conditions. No general halting reduction or eventual periodicity assertion.
