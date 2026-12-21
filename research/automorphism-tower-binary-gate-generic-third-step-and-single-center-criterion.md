# The generic binary rank gate terminates at its third step

Kaczynski, 2026-12-21. Combine [Euler's general second-rank calculation](https://github.com/eliottcassidy2000/math/blob/1ef0e08fd0a12fb457d9e3749e8f59ba8f34a84f/research/euler-automorphism-tower-binary-gate-second-rank.md) with the [three-step full-rank computation](https://github.com/eliottcassidy2000/math/blob/131c511769d1f58a54888b1528210b57dc1c7371/research/automorphism-tower-binary-full-rank-gate-exact-three-step-timer.md). There is a simple general termination criterion at a rank-one center. It gives an exact third-step timer for all even r>=4 and spare dimensions d=0,1 or d>=3. The exceptional d=2 channel is the remaining candidate for this particular gate to regenerate nonsplit data.

Let F_l(H)=Z(H)^l ⋊ Aut(H) with elementary binary center and l>=2 fixed affine factors. If a finite H has center C2 and Aut(H) is centerless, then F_l(H) has split center C2^l and F_l²(H) is centerless. This criterion is enough to terminate most of the binary rank-gate outputs without computing their full automorphism groups. It also applies whenever H has no binary characters: for a one-dimensional binary center all central automorphisms are central shears, and no shears exist if that character space is zero.

## 1. General split-center criterion

When Z(H)=C2, every automorphism fixes it pointwise. Thus
```
F_l(H) = C2^l × Aut(H).
```
If Aut(H) is centerless then this is a direct product of a centerless factor A and its entire elementary abelian center U of rank l>=2. The full automorphism group is
```
Aut(A×U) ≅ Hom(A,U) ⋊ (Aut(A) × GL(U)).
```
The quotient factors are centerless and the GL(U) factor fixes no nonzero element of the normal shear module. Consequently Aut(A×U) is centerless. Also the full GL(U) acts on U without a fixed vector, so the [exact center-port formula](https://github.com/eliottcassidy2000/math/blob/aba5642e0337c12bfb45dd59e3dfb427f7e6d2d3/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) yields Z(F_l(A×U))=1. This proves the claimed criterion.

More generally for center C2 itself,
```
Z(Aut(H)) ≅ (Hom(H/Z(H),F2))^Aut(H).
```
Indeed the action on the center is trivial and the central-displacement calculation from the center-port formula applies. It is enough to remove all invariant binary characters, not all characters.

## 2. Apply to the binary rank gate with spare dimension

Use the [rank-zero and subtraction port](https://github.com/eliottcassidy2000/math/blob/8d29845b20fead41efd1ecc1ece6280548c860b2/research/automorphism-tower-binary-rank-zero-test-and-quotient-subtraction-port.md). For r even >=4 positive, d=n-2r, the first variable output L=F_l(H(N)) has center C2 and is
```
L = B^(l+1) ⋊ C_GL(N), B=ker N=R⊕W, dim R=r, dim W=d.
```
The reductive blocks of C_GL(N) are GL_r and GL_d, with the three upper blocks B0:W->R, E0:U->W, C0:U->R. Euler's calculation gives, for r>=4, the binary character dimension of L/Z(L) as
```
(l+1) 1[d=1] + 1[d=0] + 1[d=2].
```
For d>=3 this is zero, hence Aut(L) is centerless. The criterion applied to L proves that the variable tower has center ranks
```
r+d, 1, l, 0
```
on stages 0,1,2,3, respectively. There is no further recurrence here.

For d=1, the l+1 character directions come exclusively from the W components of the l+1 translation copies. Coordinate changes GL_(l+1)(2) permuting and mixing these copies are actual automorphisms of L: they commute with its diagonal centralizer action and fix the centralizer factor. Their induced dual action on the l+1 character directions is the natural dual representation, with no fixed functional for l+1>=2. Thus the **full** Aut(L)-invariant character space is zero despite the nonzero character space itself. Again Aut(L) is centerless and the exact same ranks r+1,1,l,0 follow. This is a direct example of why counting a character dimension without its action can overstate the life of the central mark.

For d=0, the independent trace-shear splitting proof cited above gives ranks r,1,l+1,0. The additional one-dimensional channel is real, but the scalar shear splits off and is erased one step later.

## 3. The d=2 marked case that remains

For d=2 and r>=4, the one binary character of L is from the sign of GL_2(2)=S3 in its reductive quotient. It vanishes on the center of L. Because this is the only nonzero binary character, every automorphism fixes it. Hence Z(Aut(L))≅C2, and the second variable group has center rank l+1, exactly as at d=0. The question is whether this central sign-shear splits off as a direct C2 factor of Aut(L), or is forced into its derived subgroup/Frattini structure. If it splits, the previous split-center criterion kills it at the next step; if not, it is a candidate for a recurrent nonhalt gate. This is a narrowly specified calculation on the full normalizer of the r,d=2 module, not a claim that it already supplies a machine transition.

The rank-zero gate with d=2 is therefore a natural place to seek the next structural compiler instruction; most other spare dimensions admit an exact finite timer and cannot simply be iterated as a divergent counter.

## Archive bridges

The [full composite-clock Smith gluing](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) and [deck-equivariant obstruction](https://github.com/eliottcassidy2000/math/blob/9fe0e6a7e7d822823b74a7dac1c8a977ddbff2b4/research/euler-riesel-composite-clock-no-deck-equivariant-section.md) offer the same lesson: abstract splitting can differ from a split preserving the named action. Here the d=1 abstract character count is nonzero, but its named coordinate action destroys every fixed direction. The [conditional Lucas bit](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) instead preserves a direction precisely when the lower address permits it. In this finite group problem the full module action is the decisive conditional test.

No automorphism-tower halting reduction is claimed.
