# Exact fifth center of the tall rotating branch, including its borderline

Let p≥5, s=e−1≥2, a=T−s≥s. The fourth ordinary group is L×K, where L=J×AGL₂(Z/p^s) and
```
K=V⋊<u>, V=(C_(p^s))², |u|=p^a,
u v u^(-1)=(1+p^(s−1))v.
```
Euler's [canonical power receipt](euler-tall-rotation-fifth-center-power-receipt.md) shows nonzero fifth center if a>s. We compute the *entire* fifth center also at a=s, exploiting the intrinsic fourth-corner operation rather than choosing a coordinate return.

## 1. The affine companion is complete
For A=AGL₂(R), R=Z/p^s, p odd, every affine involution is conjugate by a translation to its linear part: decompose into ±1 eigenspaces using the projectors (1±g)/2. The nonidentity linear possibilities are −I and the rank-one reflection. The centralizer of −I has order |GL₂(R)|=p^(4s−3)(p−1)²(p+1), whereas the reflection centralizer has order p^s|R^×|²=p^(3s−2)(p−1)². Hence −I has the unique involution conjugacy class of maximal centralizer size. Its commutators generate the translation subgroup E (indeed [−I,t]=−2t and −I is central in the quotient), so E is characteristic. An automorphism's restriction to E is linear and after an inner adjustment is identity; the faithful conjugation action then determines the quotient GL₂(R) identically. The remaining crossed homomorphism d has 2d(g)=(1−g)d(−I), so is an inner translation. Thus A is complete.

A is directly indecomposable: every nontrivial normal subgroup meets E nontrivially since C_A(E)=E; its intersection contains E[p], irreducible under GL₂(F_p). So no two nontrivial normal direct factors exist. The earlier complete J is also directly indecomposable: its perfect residual I=S^m is transitively permuted, and any direct decomposition partitions the simple direct factors into invariant subsets; the other factor would centralize all of I, impossible. The two groups are nonisomorphic (J contains the large simple S=PSL_(p^e)(F_q) as a composition factor, which cannot occur in the affine group, whose composition factors come from GL₂(F_p) and p-groups). Thus by uniqueness of direct decompositions of centerless finite groups, L is complete as well.

By the characteristic-isolation proof in Euler's note, K is the centralizer of the perfect residual of L×K, hence characteristic. We have precisely
```
Aut⁵ G ≅ Hom(L_ab,ZK) ⋊ (L × Aut K).
```
L acts trivially on the Hom coordinates. We know (L_ab)_p=C_(p^s)² × C_(p^(s−1)), by the two independent slopes of J and the affine determinant.

## 2. Compute Aut K and its center
Use the exact class-two additive chart on K (p odd): x+y=xy[x,y]^(-1/2), with bracket the commutator. Central commutators and the standard class-two product identity verify that this is an abelian group law, that powers agree with repeated addition, and that bracket-preserving additive maps are exactly the group homomorphisms. The additive module is V⊕W, W=C_(p^a), with bracket
```
[(v,w),(v',w')]=p^(s−1)(w v'−w'v) in V.
```
All additive automorphisms preserving this bracket have block form
```
(A,b;c,d),   A∈GL₂(Z/p^s), b:W→V arbitrary,
c:V→W divisible by p^(a−s+1), d≡1 mod p.
```
The c condition follows by transporting [u,v], which spans p^(s−1)V: its W component must vanish. Mod p, the remaining V equation requires d=1 since A is invertible. Conversely these conditions preserve the bracket for every input, and guarantee invertibility (mod p the block triangular matrix has units on the diagonal; for finite abelian p-groups this implies surjectivity by induction modulo successive p-powers).

A central automorphism of K must commute with diag(−I,1), hence has b=c=0. Commuting with GL₂ forces A=λI, and commuting with arbitrary upper shears b forces λ=d mod p^s. Such scalar pairs commute also with all lower shears and exhaust the center. Therefore
```
Z(Aut K) = {scalar d≡1 mod p, modulo p^a} ≅ C_(p^(a−1)).
```
Meanwhile ZK=pV⊕pW (because the scalar action is of order p and [u,V] has exponent p).

## 3. Exact center of the fifth ordinary rung
Write M=Hom(L_ab,ZK). For a central element of the semidirect product in §1, its L component must be trivial (L centerless), its Aut K component must be central and act trivially on M, and its shear coordinate must be fixed by every Aut K. These three conditions are necessary by commuting with the three generating factors, and sufficient.

The union of images of maps from (L_ab)_p to ZK generates ZK[p^s]. Thus the scalar d in Z(Aut K) must be congruent to 1 modulo p^min(s,a−1), and this condition suffices. It gives a cyclic subgroup of order p^max(1,a−s) (since a≥s≥2).

The fixed subgroup of ZK under all Aut K is trivial for a=s, and is W[p]=C_p for a>s. To see this, diag(−I,1) kills the V coordinate. A remaining w∈pW fixed by all b:W→V must be divisible by p^s, and being fixed by principal scalar 1+p requires w∈W[p] (for a≥2). Both conditions hold for W[p] precisely when a>s. All c and A then have no effect. Consequently M^Aut K=0 if a=s; otherwise it is Hom(L_ab,C_p)=C_p³.

The shear and scalar central pieces commute and have trivial intersection. We conclude the exact formula:
```
T=2s:  Z(Aut⁵ G) ≅ C_p.
T>2s:  Z(Aut⁵ G) ≅ C_(p^(T−2s)) × (C_p)^3.
```
In particular the previously unresolved borderline is still noncenterless, and the tall power receipt is only the diagonal part of the actual center. Three further order-p pieces come from a fixed top digit in the long W shore read by each of the two field/affine slopes and the independent affine determinant. The short branch T<2s has a distinct fifth-rung behavior, as in the preceding work.

The hidden f/g fourth operation is now the bracket of an actual three-leg integral lattice: only the signed mixed term p^(s−1)(wv'−w'v) forces the first nonzero cutoff. The fourth ordinary group's three-register branch becomes the fifth group's three *extra* top-digit shears precisely after crossing the boundary. This is a literal local ternary transition, although a reusable halting compiler remains open.
