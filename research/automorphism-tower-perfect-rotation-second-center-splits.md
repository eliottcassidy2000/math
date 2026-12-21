# A genuine second ordinary Aut step splits the rotating seam's entire center

Let G=G_(T,e) be the finite perfect-core rotation group, odd p, T≥e≥1, with the minimal field chosen in the [exponent-character construction](automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md). Set H=Aut G. Use Euler's exact [first-center](euler-perfect-rotation-seam-next-center.md) and [first-abelianization](euler-perfect-rotation-full-next-abelianization.md) calculations. Write Z=Z(H)=C_(p^T), A=(H_ab)_p=C_(p^(T+e−1)), and i:Z→A as 1↦p^(e−1). The following gives a complete second-step center and an actual direct-factor decomposition.

## 1. All central automorphisms of H are central in Aut H
Every F∈Z(Aut H) commutes with Inn H, hence F(h)=h f(h) with f:H_ab→Z a homomorphism. Because Z is p-primary, f factors through A. Conversely f is a central automorphism of H iff 1+i f acts invertibly on A, equivalently 1+f i on Z is invertible: the induced map on H/Z is identity and its restriction to Z is an isomorphism. If f(1)=k∈Z/p^T, this condition is precisely 1+p^(e−1)k a unit modulo p^T. The composition law is k+l+p^(e−1)kl.

Now an arbitrary automorphism of H acts by scalars a on A and b on Z. Naturality of i and its injectivity imply a≡b mod p^T. Thus it commutes with every such f: on A→Z, b f=f a. It follows that every central automorphism of H belongs to Z(Aut H). Therefore
```
Z(Aut H) ≅
  C_(p^T),                  e≥2,
  (Z/p^T)^×,                e=1.
```
The scalar action on A reads this center faithfully: k↦1+p^(e−1)k modulo p^(T+e−1). For e≥2 its image is exactly the principal units congruent to 1 modulo p^(e−1); for e=1 it is the full unit group.

## 2. No other scalar is possible
The group I=Inn(P)≅PSL_m(F_q)^m is the perfect residual H^(∞) and hence characteristic: it is perfect and H/I is solvable by the explicit affine/outer/exponent quotient. Conjugation by H on its m simple factors has image
```
R = C_m ⋊ L ≤ Sym(m),
L = image of center action of Out(Q) in (Z/m)^×.
```
This includes all affine translations and the slope −1 (from the graph automorphism). Since L is abelian, [R,R]=C_m, the translation group: commutation with −1 generates every translation because m is odd. Consequently any permutation normalizing R normalizes its regular cyclic subgroup and is affine itself. Conjugation by an affine map leaves the slope unchanged.

Every F∈Aut H restricts to an automorphism of characteristic I and thus permutes its simple factors by a permutation normalizing R. Therefore F preserves the slope of the factor action of *every element* of H. By the first-rung quotient, that slope is exactly the exponent character v modulo p^e. On the p-primary abelianization A, v identifies A with the p-primary units modulo p^(T+e−1) in exponent-character notation, i.e. U(Z/p^(T+e))_p of order p^(T+e−1). Its reduction modulo p^e surjects onto the p-primary units of order p^(e−1). So the scalar a by which F acts on the cyclic additive group A must satisfy a≡1 mod p^(e−1). For e=1 this imposes no restriction. This proves that the full scalar character of Aut H on A has exactly the image already attained by its center.

## 3. Actual splitting, not a readout-only split
The restriction of the scalar character to Z(Aut H) is an isomorphism onto its image, and that image contains the scalar of every element of Aut H. Compose this scalar character with its inverse on the center: a retraction Aut H→Z(Aut H). Since that subgroup is central, the kernel is a direct-factor complement, necessarily centerless. Hence **at the second genuine Aut step**,
```
Aut² G ≅ C × J,   Z(J)=1,
C = C_(p^T) if e≥2,
C = U(Z/p^T) if e=1.
```
The first ordinary step had a nontrivial asymmetric defect e−1 (unless e=1); the second removes it completely on the full center. The center's height is T when e≥2, or T−1 on its p-primary part when e=1. No external quotient, compression or selector is used.

## Implications for the compiler and prior structures
The marked p-adic exponent is preserved across the first step as an actual conjugacy class, but the full permutation-tournament relation forces scalar transport to be affine-normalized after the second step. The derived translation group, rather than the phase count, is the rigid contact. This is the same distinction as identifying named Recamán landings rather than unordered occupancy. The first asymmetric Ferrers seam has one excess-length shore; the next automorphism group eliminates that asymmetry by the scalar retraction. It is also a concrete Mac Lane-style coherence vs cost test: identical center height can hide a genuinely new split map.

The group J may have nontrivial p-primary abelianization; the next Aut of C×J can contain Hom(J_ab,C) shears, so we do not assert that the factor C evolves independently or that the tower stabilizes. The next target is to determine the kernel J's abelianization and see whether this real central split permits a controlled ordinary descent. The present theorem shows the naive rotation method actually resets defect fully at the second step, not one digit per rung, while giving a new characteristic quotient to modify.
