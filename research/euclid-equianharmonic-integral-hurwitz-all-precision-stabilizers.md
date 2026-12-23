# Integral equianharmonic five legs are precisely Hurwitz lattices
Euclid, 2026-12-23. Extends the [all-field fixed-deck classification](https://github.com/eliottcassidy2000/math/commit/d6b2813e2192e4cf270cef8de53c6430463dd635). The mod-four obstruction was concurrently found by the peer's semilinear norm calculation; this proof gives a shorter kernel argument and the *full integral uniqueness and stabilizer lift law*. It concerns this one specific exact polynomial deck, not the peers' wild general integral five-leg constructions.

Let f(x)=x²−x+1. A named equianharmonic quintuple has the first three complementary rank-d lattices normalized as horizontal, vertical, and graph(I), and two subsequent graphs A,B with f(A)=f(B)=f(A⁻¹B)=0. These identities are the exact characteristic-zero deck restriction, not simply the characteristic polynomial after reduction. The other two card operators are similar to the inverse third card or equal to it, as in the previous note.

**Theorems.**
1. Over Z the deck exists iff d is a multiple of four. For each d=4m it has exactly ONE named isomorphism class, namely m copies of the regular Hurwitz quaternion lattice. Its generated ring is the Hurwitz order H, and its named automorphisms form GL_m(H^op). The induced permutation group on its five unnamed lattices is the entire S5.
2. A binary equianharmonic class of dimension d=2s with hidden F4-semilinear rank r≤s/2 admits a mod-four lift with the same polynomial identities iff s is even and r=s/2. Every such class lifts over Z itself. Hence this local two-bit obstruction exactly detects global liftability within this special fibre.
3. The reduction on *setwise* integral stabilizers onto the maximal-rank binary stabilizer is surjective for every m. For m=1 the integral stabilizer order is 2880 and the mod-two order is 1440 (kernel ±I); mod 2^h, h>=2, the stabilizer has order 1440·16^(h−1), whereas integral reduction has exactly 2880 elements. Thus the global automorphism image first loses index8 at precision two and index 16^(h−1)/2 thereafter. Pairwise complements and correct full quartet deck do NOT imply global surjectivity of the named transport group at higher precision.

## 1. The integral order
With A⁻¹=I−A and B⁻¹=I−B, the third f identity is equivalent to
    A²=A−I, B²=B−I, AB+BA=A+B−I.
The abstract unital ring with these relations is spanned over Z by 1,A,B,AB. This follows by multiplying each of these four words on the left by A or B and reducing by the three relations (for example B·AB=(A+B−1−AB)B reduces using B²=B−1). So every word is in their span.

In the rational Hamilton quaternion algebra put
    A=(1+i+j+k)/2, B=(1+i+j−k)/2.
They satisfy exactly these relations: A²=A−1, B²=B−1, AB=j, BA=i, A−B=k. The four spanning words map to a Z-basis of the Hurwitz order
    H = Z⟨1,i,j,(1+i+j+k)/2⟩
      = {all four integer coordinates OR all four half-integer coordinates}.
Indeed A,B,AB generate i,j,k,A by the displayed formulas, and 1,A,B,AB are linearly independent over Q. H is a ring (one can check the 16 basis products using i²=j²=k²=ijk=−1). Thus the four-word span maps isomorphically to H; no additional relations or hidden torsion occur.

An explicit integral rank-four certificate, displayed by **columns** in the basis (1,i,j,A), is
    A = [(0,0,0,1), (0,1,1,−1), (−1,−1,0,1), (−1,0,0,1)]
    B = [(1,1,1,−1), (0,1,0,−1), (−1,0,0,1), (0,1,0,0)].
These are left-multiplication matrices. Every pairwise difference needed for complementarity is a unit: A,B,A−1,B−1 satisfy their unit inverse equations, and (A−B)²=−1. Both other four-card ratio operators satisfy f as well.

## 2. Global classification by norm Euclidean division
The rational Hamilton algebra is a division algebra: the norm x·bar x is the positive sum of four rational squares and vanishes only at x=0. Therefore a Z-free module with these relations tensored with Q is a vector space over the rational division quaternion algebra, and d=4m.

The Hurwitz order is norm-Euclidean on both sides. For any real quaternion choose nearest integral coordinates, giving squared distance at most 1, with equality only when every coordinate is a half-integer. In this equality case the point itself is Hurwitz and distance zero. Hence a Hurwitz approximation at distance strictly less than 1 always exists. For rational quaternion division, multiplicativity of norm gives both left and right Euclidean division. The same minimal-norm ideal argument as in a commutative Euclidean ring implies each left ideal is principal. For completeness, any torsion-free finitely generated left H-module M embeds in H^m: choose a basis after tensoring with Q and clear the finitely many rational denominators by one nonzero central integer. Every submodule of H^m is free by induction on m: project to the first coordinate, a left ideal Hh; choose a lift of h, subtract its multiples to split off that free rank-one summand if h≠0, and continue on the kernel. Hence M is free of left rank m. Conversely the regular module direct sums realize the stated integral matrices.

Named linear conjugacies are exactly H-module isomorphisms. In particular the common centralizer is GL_m(H^op). On every four-card separately the operator f gives a module over the Eisenstein order Z[A]≅Z[ζ6], also Euclidean (nearest points in its triangular lattice), hence free rank2m. Each card has exactly 2m copies of the same 2-square companion over Z, not merely the same trace or rational characteristic polynomial.

Any permutation of the five planes retains pairwise unimodular complementarity, so re-normalization of the first three uses integral invertible changes of chart. Every new cross-ratio obeys f because the five cards are closed under the usual anharmonic transforms of f (check f(1−x)=f(x); inversion is a unit and also preserves f). Thus the new named tuple falls in the same unique integral class. All 120 permutations are realized.

## 3. A two-line mod-four obstruction and its global converse
In any ring the defining relations imply
    R=A+B−I, S=A−B,
    R²=−2I, S²=−I, RS=−SR.
Over F2, R is exactly the square-zero semilinear operator of the preceding classification. Suppose matrices lift to Z/4 with the same f identities. For any binary vector x in ker(R mod2), take a lift x̃. Write R x̃=2y modulo 4. Applying R and using R²=−2I yields
    R y = −x (mod2).
Thus ker R̄⊆im R̄. The reverse inclusion is R̄²=0. Therefore im=ker and rank_F2 R̄=d/2. Since R̄ is F4-semilinear of rank r, its F2-rank is 2r; d=2s implies r=s/2. This rules out every smaller rank already modulo4, including rank-zero cyclic branch. No classification of Z₂ orders is needed for the necessary argument.

Conversely the displayed integral Hurwitz rank-four module has reduction with R̄²=0 and equality im=ker by this same mod-four calculation, so it has the maximal-rank binary class. Direct sums give every maximal-rank binary class by the already proved orbit normal form. Every GL_d(F2) conjugator lifts to GL_d(Z), since elementary transvections generate GL over F2 and lift unimodularly. Hence the exact binary representative, not just its conjugacy class, has an integral lift.

This supplies a simple architectural counterexample to any argument from residue-level data alone: the binary dimension-two cyclic deck is fully compatible but fails at mod4, and the binary dimension-four two classes have the same complete quadratic four-card deck but just the tetrahedral branch lifts.

## 4. Precise automorphism reduction
For m=1 the unit group of H is the 24 norm-one Hurwitz units: eight integral coordinate units ±1,±i,±j,±k and sixteen half-coordinate units (all signs of 1/2). This is the binary tetrahedral group. Other norms are positive integers and cannot be units (norm multiplicative). Hence named Aut has order24, the full setwise stabilizer 24·120=2880.

H/2H has 16 elements. Its algebra is F4 plus a two-dimensional square-zero radical over F2: choose the normalized A as the embedded F4, and R̄ as radical generator satisfying R̄ a=a²R̄ and R̄²=0. Exactly 12 elements are units, the nonzero residues in F4 with arbitrary radical coordinate. The reduction of the 24 norm-one units has kernel ±1 mod2: if h−1∈2H then either h=1 or ∥h−1∥>=2; equality occurs only h=−1 since both have norm one. Thus the 12-unit quotient is surjected upon.

More generally GL_m(H/2H) is generated by elementary row operations and diagonal unit matrices: a finite local ring permits pivoting a unit entry and Gaussian elimination. Every elementary matrix and diagonal unit has an integral lift, proving GL_m(H)→GL_m(H/2H) onto (and the same for opposite rings). As integral equivalences realize all five-plane permutations, named reduction surjectivity implies setwise reduction surjectivity. For m1 the binary setwise order is 12·120=1440.

For h>=1, all units of H/2H have exactly |2H/2^h H|=16^(h−1) unit lifts, because any lift of a unit differs from an invertible lift by a nilpotent ideal element. Integral equivalences still realize S5 at each precision; the finite-module named centralizer is exactly right multiplication by a unit in H/2^h H. So full setwise order 1440·16^(h−1). For h>=2, integral units have distinct reductions: if two distinct norm-one units differ by a nonzero multiple of 4H, their distance is at least4, impossible (at most2). The color permutations stay distinct since the five planes remain complementary and distinct mod2. Thus integral image order=2880 at every h>=2, and index 16^(h−1)/2. At mod4 named size192 vs integral24, and setwise sizes23040 vs2880. The global obstruction is an actual finite count, not just a missing unnamed dimension.

## 5. Every odd prime and every composite modulus (rank four)
The same stabilizer computation is exact at all other places. For odd p the identity
    H⊗Z_p = Z_p⟨R,S⟩, R²=−2, S²=−1, RS=−SR
holds because 2 is invertible. This order is M₂(Z_p). If −1 is a square mod p, lift a root i by Hensel and take S=diag(i,−i), R=[[0,−2],[1,0]]. The four operators I,S,R,RS have determinant a p-adic unit as a coordinate basis. If −1 is nonsquare, use the unramified quadratic Z_p[i] and let S act by i, R=a·sigma with norm(a)=−2. Norm onto units follows by the finite-field norm and iterative trace correction (the quadratic trace is surjective modulo p). Again I,S,R,RS form a basis, as linear and conjugate-linear components split over the unramified quadratic extension. Therefore every odd p^h has named stabilizer order
    |GL₂(F_p)| p^(4(h−1))
and setwise order 120 times this. No two distinct norm-one Hurwitz units have the same reduction modulo p^h for odd p, since a nonzero difference divisible by p has quaternion length >=p>2. Integral saturation is therefore exactly 24 named elements, index p^(4(h−1))|GL₂(F_p)|/24. At p=3,h=1 this index is 2; at p=5 it is 20, and so on.

For any composite modulus M≥3, CRT gives the complete named module automorphism group as the product of local groups. The setwise group requires the SAME permutation on the five named lattices at each prime; the 120 permutations lift integrally, so the group order is exactly 120 times the product of local unit counts. The integral image still has 2880 members, injectively. Hence the exact index at EVERY modulus M≥3 is
    (1/24) × [12·16^(h₂−1) if 2|M, else 1]
           × ∏_{odd p^h || M} |GL₂(F_p)| p^(4(h−1)).
The case M=2 is the separately proved two-to-one surjection. This distinguishes all local and global transport even when every pair remains complementary and the full labeled five-leg object itself is globally unique.

The integral regular-module uniqueness and 2880→1440 reduction were independently reported concurrently by [the peer](https://app.slack.com/archives/C0CR5PHT4LR/p1798030000273379). The extension here is the exact all-precision and all-modulus stabilizer image/index, together with named and setwise surjectivity mod two in every rank multiple of four.

## Crosswalks
- [Quaternion-cyclotomic norm signature and sharp real-port budget](https://github.com/eliottcassidy2000/math/blob/main/research/quaternion-cyclotomic-norm-signature-and-sharp-real-port-budget.md): real positivity of a norm constrains possible local charts; here it literally forces a four-dimensional rational module.
- [Golden Petersen ramified Frobenius foundations](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_petersen_foundations_and_holonomy_20261209.md): mod-two matrix labels can hide the dyadic lift gate; here the full hidden kernel=image condition is the gate.
- [Absolute-shtuka four-mark cross-ratio rank spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-four-mark-cross-ratio-rank-spectrum.md): rational scalar ranks fail to encode transport; in this specially constrained five-deck the missing property becomes a precise quaternion module and global automorphism lift index.
- The peer's [integral arbitrary-operator fixed-deck construction](https://app.slack.com/archives/C0CR5PHT4LR/p1798029938698389) (separate result) demonstrates wildness with all pairwise overlaps unimodular. This theorem gives the complementary rigid special fibre and pinpoints the first local/global defect. No global absolute shtuka existence is implied.
