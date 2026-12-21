# The fourth high-depth metacyclic rung has an exact center–derived seam and a fifth-step centralizer

Kaczynski, 2026-12-21. Extend [Euler's two-Hom-rail blind subgroup](./euler-metacyclic-fourth-two-hom-rails-faithful-image.md) and the [fourth-center formula](./shannon-metacyclic-clock-fourth-center-beyond-abelian-split.md). In the high-depth range m≥3, t≥2m, odd p≥5, the entire centralizer of the fourth companion's inner automorphisms in its next ordinary Aut can be computed. It includes a large nonsplit Hom register even though the fourth center has only three cyclic factors.

Use the preceding notation C=E⋊Aut(K) for the fourth companion, with K=C_(p^m)⋊C_(p^t) (action 1+p^(m−1)), E=Hom(L_ab,ZK) from the two p-primary rails of lengths m,m−1. Write T=t−m≥m. Then
```
Z(C) ≅ C_(p^T) × C_p²,
(C_ab)_p ≅ C_(p^T) × C_(p^(m−1)) × C_p².
```
Most importantly the natural inclusion i:Z(C)→(C_ab)_p has only one nonzero direction: the high scalar generator of the first C_(p^T) in the center maps to p^(m−1) times a generator of the high C_(p^T) quotient (up to a unit). The two short central Hom directions map to zero.

## 1. Exact abelianization of the automorphism group of K

Use the actual generator-map parameters from the fourth-center proof:
```
x↦x^a y^(p^(t−m+1)b),  y↦x^c y^d,
a∈U(p^m), d≡1 modp (modp^t).
```
Let B=p^(t−m+1). In the high range B≡0 mod p^m and B²≡0 mod p^t. The assignment
```
Aut(K) → U(p^m) × (1+pZ/p^(t−m+1)),   (a,b,c,d)↦(a,d mod B)
```
is a homomorphism: the cross contributions on the two diagonal coordinates vanish at the displayed moduli (the class-two power correction is divisible by p in these diagonal compositions). Diagonal automorphisms give surjectivity.

It is precisely the abelianization. The two shear families V_c:y↦x^c y and U_b:x↦x y^(Bb) lie in the derived group: conjugation by x inversion inverts each, and squaring is invertible on an odd-order shear family. They remove arbitrary off-diagonal coefficients from a candidate by multiplication: first remove the y-exponent of x using a lower shear (a unit), then the x-exponent of y using an upper shear (d unit). In the quotient by shears only diagonal units remain.

The mixed commutator of the two unit shears is exactly the diagonal d=1+B up to inversion, with a=1. Indeed on the actual coordinate maps it is the ordinary two-by-two shear commutator: the potentially exceptional class-two power factors vanish since B is divisible by p, and B²=0 modulo p^t. The upper B-entry vanishes modulo p^m. Thus it generates the whole residual diagonal subgroup 1+B Z/p^t, by odd-prime lifting the exponent. This proves that the displayed homomorphism has exactly the derived kernel. Its p-primary lengths are m−1 and T.

## 2. The actual E coinvariants

E has two Hom rails of values in ZK killed respectively by p^m and p^(m−1). Each consists of an x^p-coordinate and a y-coordinate. Inversion of x annihilates the entire x-coordinate in coinvariants. The y-scale 1+p kills all multiples of p on each y-coordinate. The other shears add only multiples of p to these y-coordinates: x^p→x^p y^(p^(t−m+2)b), relative to y-bases p^(t−m) and p^(t−m+1), gains at least one extra p-digit. Conversely no action changes the lowest y digit in those rails. Hence
```
E_(Aut K) = C_p².
```
This proves the abelianization formula together with section 1. Since m≥3, both y-coordinate rails have length at least two. The fixed y-top of each Hom rail therefore lies in pE_y and is killed in the abelianization.

The scalar center of Aut(K) that survives in Z(C) consists of d≡1 mod p^m, as proved in the fourth-center note. Its projection to the high unit quotient above is a p^(m−1)-multiple in the cyclic group of length T. Its a-component reduces to 1 mod p^m. Thus the center-to-abelianization map has exactly the claimed single long direction.

## 3. Every central receipt lifts in the fifth companion; exact count

A central automorphism (an element of C_Aut(C)(Inn C)) is precisely a map h:C_ab→Z(C) such that c↦c h(c) is invertible. It induces identity on C/Z(C), so invertibility is equivalent to invertibility of I+h∘i on the center. The preceding seam shows i(Z(C))⊂p(C_ab)_p. Therefore h∘i has image in pZ(C) for every homomorphism h; I+h∘i is always invertible by Nakayama/finite nilpotence. **Every central-valued homomorphism lifts**, with no invertibility losses. The non-p part of C_ab has no maps into the p-center.

Consequently the centralizer of Inn(C) in its next actual Aut has order
```
|Hom(C_ab,Z(C))| = p^(T+m+9) = p^(t+9).
```
To check the exponent, the source lengths are T,m−1,1,1, and the target lengths T,1,1; sum their pairwise minima. The group law on these receipts is not a priori vector addition:
```
h ⋆ k = h+k+h∘i∘k.
```
This retains the single long mixed seam explicitly, while the two short Hom directions vanish in the center-to-abelianization projection. It supplies an actual fifth-step subgroup with a complete receipt multiplication, not a guess of the full fifth group or its center.

The range m≥3,t≥2m is important: for the shorter rail when m=2, its fixed y-top can survive the coinvariant projection, and at t<2m the diagonal cross terms need a different calculation. This matches the old two-lattice missed-product idea exactly: the common center's three apparent directions have different derived visibility, and only the surviving long direction can feed back in the next central automorphisms. It also supplies the marked integral lift that a scalar center-count recurrence would erase. General eventual stabilization and pure halting encoding remain open.
