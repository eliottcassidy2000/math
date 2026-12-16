# Exact odd-prime square screening on one marked Pell class

The [first-lift vetoes at 49 and 961](https://github.com/eliottcassidy2000/math/blob/fa9d1e019fa32a98724235ca877f1223413a9b98/research/collatz-three-tapes-first-lift-smaller-vetoes.md) show that a square mod p can fail at its next digit. Here is an all-depth test that does not enumerate the expanding Pell period mod p^h. It is an exact local existential test on one marked exponent class; it does not assert a global third join or extend the 75-step exclusion.

Let p≥5, let S=1+√6 and U=5+2√6 as usual, and suppose an imposed exponent class has been intersected with one compatible Pell return residue modulo p. Write the result as e=e0+L n, taking L to be the lcm of the marked period and the ordinary return period of U modulo p (the full period is safe). Put SU^e0=u0+v0√6 and U^L=a+b√6, with a≡1 mod p and s=v_p(b)≥1. All valuations below are p-adic, with v_p(0)=∞.

## The exact image is a ball, or an affine square ball

As n ranges over Z_p, the second coordinate z of (a+b√6)^n ranges bijectively over p^s Z_p. For an elementary lift, the second coordinate after raising this return to p^j has valuation exactly s+j: the first binomial term has this valuation after the next pth power, and every higher odd term has larger valuation. Adding one exponent digit at level j therefore shifts the next coordinate digit by a unit, without changing earlier digits. The first coordinate is the unique square root of 1+6z² congruent to 1 modulo p.

The new Pell coordinates are
```
v = v0 sqrt(1+6z²) + u0 z
u = u0 sqrt(1+6z²) + 6v0 z.
```
At least one of u0,v0 is a unit, since u0²−6v0²=−5 and p² does not divide 5. If u0 is a unit then v ranges over v0+p^s Z_p by the same one-digit argument: the square-root correction has derivative divisible by p, and the linear coefficient is a unit. Otherwise v0 is a unit and u ranges over u0+p^s Z_p. In the second case recover v²=(u²+5)/6. Thus any cleared prospective square Q=A v²+B is an affine function of x² for x in a ball x0+p^s Z_p, with x=v or u. If t=v_p(x0)<s, then x² ranges exactly over x0²+p^(s+t) Z_p (p is odd). If t≥s, the range is exactly p^(2s) Z_p², the scaling of the set of p-adic squares. This is why simply counting additional residues can be misleading: a singular return can yield a quadratic image instead of a full ball.

## Decision without deeper period enumeration

For an affine ordinary ball c+p^h Z_p, either v_p(c)≥h, in which case it contains a square, or the fixed valuation and first unit digit decide: even valuation and square unit. If the affine multiplier is zero, just test the constant.

For the affine square-ball image C+D z², z∈Z_p, assume C,D are nonzero; a zero term is immediate. Put α=v_p(C), β=v_p(D).
- The C-dominant case is possible iff C itself is square (take z=0).
- The D-dominant case can contribute a square iff β<α and D is square: dominance is easiest at z a unit, and all D terms have D's square class.
- The tie can occur only if α≥β and α−β is even. With C0=C/p^α, D0=D/p^β, test the reduction C0+D0 w² over w∈F_p*. If one value is zero, its derivative 2D0 w is a unit and nearby lifts give a square after multiplying by p^α. Otherwise the values are all units, and a tie succeeds iff α is even and some value is a nonzero square.

Together these cases test the full p-adic completion of the marked exponent class. If it fails, the whole class is rejected at this ordinary prime without listing any high-power period. If it passes, it is still only one local compatibility result.

For a simple calibration over Q_7, the affine-square image 7+49 z² is never square: the constant valuation wins, even though the mod-7 flag is zero. The image 7−7z² does contain squares because the tie has the unit root w=1. And in the unit-return case an image 14+49 Z_7 never contains a square, whereas 26+49 Z_7 fails already at the unit digit 5. These demonstrate the three reasons not to confuse a prime-level square flag with the exact local image.

On the actual last length-67 tape the existing eight base classes merge here to just two circle images at 7. Using the [sharp 43 replay](https://github.com/eliottcassidy2000/math/blob/d8a11153dd7290be59d82fd894b18860d6c6d2a7/research/collatz-length67-three-clock-sharp-prime-ceiling-43.md), take its eight rows (e0,L). All have u0 a unit and s=2: their L have no factor 7, and U^8 has second coordinate of valuation two. For e0≡0 mod 8, v0 is a unit and the cleared raw-sum image is exactly 14+49 Z_7. For e0≡5 mod 8, v_p(v0)=1 and the image is exactly 222+343 Z_7 (in particular 26 mod 49). The first ball has odd valuation and the second is a unit with nonsquare residue 5. This reproduces the 49 veto and also gives the precise all-depth images.

The [exact-rung visibility result](https://github.com/eliottcassidy2000/math/blob/282c9338301e824d9e54c27fb64a299ef29ca2dc/research/collatz-length67-exact-rungs-and-first-dyadic-visible-prime.md) separated the high dyadic register from the odd-prime read. Here the high p-adic digits are kept in one marked branch through a lift, as in the [first-failed-jet viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/analytic-base-change-first-failed-jet.md). It is also the arithmetic counterpart of retaining a single admissible phase throughout the [Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md), not fitting the initial and terminal digits independently.
