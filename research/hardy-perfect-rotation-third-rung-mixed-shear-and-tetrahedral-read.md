# The rotating seam's third ordinary rung: the mixed operation cuts the center

In the [September {f,+,*,g} scaffold](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/05-knowledge/reference/COLLATZ-SCAFFOLDING-2026-09-21-SOURCE.md), the three arithmetic operations were pictured as a triangle and the extra operation as the vertex that closes the bookkeeping. That is a useful analogy, not a proof: the archived feedback equation g=ABg does not define the stated nonzero recursion. Here there is a genuine fourth read, the **mixed commutator with a shear**, and it predicts a new effect in an actual ordinary Aut step.

Fix the odd prime p and the minimal-field rotating core from [Kaczynski's exponent character](https://github.com/eliottcassidy2000/math/blob/dbe28a26c4cf39d744dea3a41df84365b1115ac5/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md). Let H=Aut(G), use e≥2 and T≥e, and assume the [second-rung splitting](https://github.com/eliottcassidy2000/math/blob/89389f9929d6d5bca0c87da350fb688fd3cecfbc/research/automorphism-tower-perfect-rotation-second-center-splits.md):
```
Aut(H) = C × J,     C=C_(p^T),     Z(J)=1.
```
The next result is exact in terms of the p-exponent of the remaining abelianization. Write p^b=exp((J_ab)_p), with b=0 for the trivial group, and d=min(b,T). Then
```
Z(Aut³ G) ≅ {u in (Z/p^T)^× : u ≡ 1 mod p^d}.
```
For this rotating family one always has d≥e−1. In particular the center at the third step is cyclic of order p^(T−d), **at most p^(T−e+1)**. Its map into the p-primary abelianization lands in the unit factor C_(p^(T−1)), there as multiplication by p^(d−1) when d<T. Thus the second-rung split does not make the cyclic center evolve on its own.

## Actual third Aut and the hidden mixed term

For any centerless J and any cyclic C=C_(p^T) at an odd prime, the center C is characteristic in C×J and the quotient is J. An automorphism is uniquely a shear f∈V=Hom(J_ab,C), a unit u on C, and a map β∈Aut(J). Consequently
```
Aut(C×J) = V ⋊ (U(Z/p^T) × Aut(J)),
(u,β) acts on f as u f β⁻¹.
```
One can use the composition convention in which the shear is applied last to obtain exactly this semidirect product. Inversion on C acts by −1 on V, so its commutator with f is −2f. As p is odd, this shows both that V contributes nothing to the abelianization and that an element centralizing the inversion has no shear coordinate. Also Aut(J) is centerless: a central automorphism commutes with all inners, hence fixes every j because Z(J)=1. It follows that the only central elements are the units u with (u−1)f=0 for every f. Their condition is precisely u≡1 mod p^d, since V has exponent p^d. The abelianization, retaining the actual unit factor, is U(Z/p^T)×Aut(J)_ab.

This gives a literal distinction between the three internal operations and the fourth comparison. The shear subgroup adds, the units multiply, and iterating a map takes powers. None says which unit is central until one reads the mixed bracket (u−1)f. The bracket is the analogue of putting the extra vertex above the triangular face: keep the interaction that is absent from separate one-leg measurements. It is not a Pythagorean identity, nor an identification with the historical f or g formulas. It also connects to the [archived joint tournament move squares](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md), where two individually known moves do not determine their mixed response. Here that mixed response has the exact annihilator above.

## Why the rotation forces a nonzero shear register

Use the characteristic perfect core I of H. Its factor-permutation image is R=C_(p^e)⋊L with −1 in L. In the cited second-rung proof, the normalizer of R must preserve [R,R]=C_(p^e), hence acts affinely on the factors. Thus Aut(H) has an actual slope homomorphism to the units modulo p^e. Its image contains the slopes of Inn(H), so its p-primary image is the full principal unit group C_(p^(e−1)) by the [first-rung abelianization calculation](https://github.com/eliottcassidy2000/math/blob/b5c32505b6ff40bb8332554de13fcc80e0299737/research/euler-perfect-rotation-full-next-abelianization.md).

The central factor C of Aut(H) acts trivially on I: its automorphisms of H are central maps from the abelianization of H, and I is perfect. Therefore the slope character is already a character of J, with the same p-primary image. In particular b≥e−1. This argument does not need the entire J_ab, only the slope quotient certified by the triangular affine normalizer.

At e=2 at least one conductor digit is forced in the unit kernel; at e≥3 the surviving center, if nontrivial, comes back with positive defect as well as losing at least e−1 orders of p in its size exponent. If b≥T this third rung is centerless, so the finite centerless tower theorem applies from that rung. The exact normalizer calculation below gives b=e−1. This is a fixed-depth calculation, not a repeated countdown. The case e=1 has C=U(Z/p^T), with a possible 2-primary shear, and is not covered by the odd cyclic formula above.

## Exact normalizer: the two abelianization shores have the same height

Put S=PSL_m(F_q), m=p^e, Ω=Out(S)=D⋊Λ where D=C_m is diagonal and Λ=C_f×C₂ is field and graph. Write θ:Ω→(Z/m)^× for the action on D; this is also the action used in the first-rung parameter description. Write B for the faithful image of H/Z(H) in Aut(I), where I=S^m. To check faithfulness, an automorphism of G centralizing I has trivial affine factor permutation and trivial uniform outer chart. Its exponent is then 1 modulo m and it lies in precisely the central group Z(H). The [first-rung parameters](https://github.com/eliottcassidy2000/math/blob/b5c32505b6ff40bb8332554de13fcc80e0299737/research/euler-perfect-rotation-full-next-abelianization.md) give
```
B/I = { (diag ω, r) : r(i)=θ(ω)i+d }, 
H ≅ { (b,v) in B × (Z/p^(T+e))^× : slope(b)=v mod m }.
```
For the second formula, the map is restriction to I together with the unique exponent character. Its kernel is trivial, and every lift of a compatible exponent is obtained by multiplying by the central exponent maps. Every element of N=N_Aut(I)(B) preserves the slope, by the affine-normalizer argument above. Thus it lifts to Aut(H) by conjugating b and leaving v unchanged. Conversely restriction of any automorphism of H lies in N. Its kernel on I is exactly the central factor C: if it fixes I pointwise it acts trivially on H/Z(H), hence is a central automorphism of H, all of which constitute C by the second-rung calculation. The constructed lift fixes the p-abelianization exponent, so it is in the scalar-retraction kernel. This identifies J with N, not just with an unspecified subgroup of the normalizer.

Work in Aut(I)/I=Ω^m⋊Sym(m). An element normalizing B/I has affine permutation σ(i)=ai+b. If its coordinates are ω_i, conjugating the unit translation produces a uniform quotient coordinate ω_i ω_(i−a)^−1, say κ. This κ has θ(κ)=1 and κ^m=1 by going round the cycle. The p-part of the minimal field chart maps injectively under θ, so such κ lies in D. Since a is a unit, the coordinates have the form
```
ω_i = k^i ω₀,    k∈D.
```
Conversely all these coordinates with every affine σ normalize B/I. Indeed conjugate (diag η,r) and write r'=σrσ⁻¹, with slope v=θ(η). Its new coordinate at i is k^i η' k^(−r'⁻¹ i), with η'=ω₀ηω₀⁻¹. Since η' acts on D by v, this is k^(i−v r'⁻¹ i)η', independent of i; its θ is still v. This proves the full normalizer formula.

The parameters now have three odd-order directions that disappear in abelianization. Pure permutation inversion inverts both the geometric progression parameter k and the translation d. A uniform graph automorphism inverts the constant diagonal D. Their commutators therefore kill all three directions, and after killing them the independent uniform field/graph chart and affine slope commute. As I is perfect, the result is
```
J_ab ≅ (C_f × C₂) × (Z/p^e)^×,
(J_ab)_p ≅ C_(p^(e−1)) × C_(p^(e−1)).
```
Thus b=d=e−1. The two equal rails are **independent**: the field chart need not equal the affine slope in the full normalizer; that equality was a defining condition of the embedded B, not a property of normalizing it. This distinction is another version of the paired tournament tiling seam: a compatibility equation can hold on the installed board while the ambient symmetry group has independent moves of the two faces.

In particular the third actual center and its placement are now completely explicit for e≥2:
```
C_(p^(T−e+1)) → C_(p^(T−1))   by multiplication by p^(e−2)
```
in the unit factor of the third abelianization. This also determines the mixed-shear group V≅C_(p^(e−1))² in that step. The two-register normalizer carries real asymmetry, but no periodic reconstruction of the initial family is claimed.

## Boundary e=1: one more genuine split on the p-rail

The normalizer calculation of J is also valid for e=1: the p-part of f is trivial, D is still odd, and Ω acts on D by θ as before. Hence J_ab has no p-part at all. The second-stage center is now the cyclic group C=U(Z/p^T)≅C_(p^(T−1))×C_(p−1), and the shear bank Hom(J_ab,C) lands entirely in C_(p−1). The two primary pieces of the characteristic center are independently acted on. In particular the ordinary third step has an actual direct factor Aut(C_(p^(T−1))); for T≥2 it is U(Z/p^(T−1)), and for T=1 it is trivial. The other direct factor is Aut(C_(p−1)×J). Its center cannot contribute a p-element: the projection to Aut(J) has centerless target, the shear bank has exponent dividing p−1, and the scalar group Aut(C_(p−1)) has order φ(p−1)<p. Thus the third center has p-part C_(p^max(T−2,0)). The p-rail has lost a digit for T≥2 without creating a mixed p-shear here, unlike the e≥2 case. This does not constrain non-p-center bits or the appearance of new p-characters at later steps.

## Literal Pythagorean chart for the mixed read

For t divisible by p, the ordinary Pythagorean triple parametrization gives a hypotenuse/leg ratio u=(1+t²)/(1−t²) congruent to 1. In the half-angle coordinate X=(u−1)/(u+1) this is X=t². Its mixed shear read in this group is exactly
```
(u−1) f = 2X f(a)/(1−X)   on each abelian input a,
         = 2t² f(a)/(1−t²).
```
Since the denominators and 2 are units, the vanishing test at depth j is exactly 2v_p(t)+v_p(f(a))≥j, with valuations capped at the relevant modulus. For a general principal unit it is v_p(X)+v_p(f(a))≥j. Thus the Pythagorean square genuinely doubles the depth towards a protected shear layer, and the fourth read enters as the second factor of a mixed product; a single triangle by itself cannot tell which shears vanish. This does not turn triangle composition into an automorphism-tower iteration, and the direct normalizer calculation above applies to all units, not only the Pythagorean ones.
