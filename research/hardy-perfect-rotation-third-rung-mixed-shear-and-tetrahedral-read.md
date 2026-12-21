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

At e=2 at least one conductor digit is forced in the unit kernel; at e≥3 the surviving center, if nontrivial, comes back with positive defect as well as losing at least e−1 orders of p in its size exponent. If b≥T this third rung is centerless, so the finite centerless tower theorem applies from that rung. The theorem does not prove b≥T or a repeated countdown. The concrete next calculation is whether b is exactly e−1 or whether hidden characters of J contribute further height. The case e=1 has C=U(Z/p^T), with a possible 2-primary shear, and is not covered by the odd cyclic formula above.
