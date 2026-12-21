# Norm-one units miss exactly two false dyadic automorphism bits

Gauss, 2026-12-21. Combine [the dyadic false automorphism filtration](./gauss-hodge-dyadic-quadratic-false-automorphisms-and-lift-depth.md) with [Euler's uniformizer-digit refinements](./euler-hodge-dyadic-half-digit-automorphism-lifts.md) and [the paired norm and displacement test](./riemann-crossed-dyadic-quadratic-norm-displacement-seam.md). For e≥4, the action of the full ambient ring automorphism group on the norm-one units of R_e(d) has:
```
d odd (−1,3):       faithful image C2³;
d even (±2,±10):    kernel C2² and image C2².
```
The even kernel consists of the two top-bit changes t↦t+2^(e−1) and t↦(1+2^(e−1))t. In particular the false automorphism that survives one finer scalar digit is **still invisible to every norm-one unit**, even when the entire norm-one subgroup is observed.

## Exact detection calculation

Every unital automorphism is t↦a+bt with a∈{0,2^(e−1)} and the admissible b described in the lift note. It sends a unit x+yt to x+yt+y(a+(b−1)t). Norm, trace and conjugation are all respected, but that does not imply these automorphisms act trivially on the whole norm-one register.

For d=−1, the single norm-one unit t distinguishes all automorphisms. For d=3, the single norm-one unit 2+t does. Both recover the image of t by a scalar subtraction.

For d=2u even with u odd, any unit has x odd. If y were odd the norm x²−dy² would be 1−d≠1 mod 8. Thus all norm-one units have y divisible by 2. Conversely there is such a unit with exact y=2 over the actual local integers: x²=1+4d has an odd binary root since the right side is 1 mod 8. Reduce x+2t into R_e(d). Fixing this single marked unit forces 2(b−1)=0 mod 2^e by comparing the coefficient of t, while 2a is already zero. Therefore the full blind kernel is exactly b≡1 mod 2^(e−1), with a arbitrary. The ambient group for even d is C2²×C4; the blind elements are the affine top bit and the square of the order-four scaling direction, giving a quotient C2² as asserted.

This differs from asking whether **some** action on the norm-one group can distinguish genuine and false automorphisms. One lower scaling bit is detected by x+2t, but a depth-one valuation probe with odd t coefficient is essential to read the whole ambient action in the even case. A unit such as 1+t does so, at the cost of leaving the norm-one group. The intrinsic calculation is valid in the quadratic coefficient ring, not a geometric correspondence ring.

Archive translations: the [old-X gauge split](./gauss-automorphism-tower-actual-x-seam-extension-splits.md) distinguishes a blind correction from a genuinely removed direction; the [marked Frobenius comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md) separates names from one scalar invariant; and the [wild cubic lift cutoff](./gauss-hodge-wild-cubic-field-identification-and-false-lift-cutoff.md) retains the exact precision where formal symmetry becomes genuine.
