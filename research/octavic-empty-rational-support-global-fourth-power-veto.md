# Empty rational support: the global fourth-power veto at every nonzero even address

The [simultaneous dyadic classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/586610392b57be1cf1314f044b90a6be2cc50467/sources/gauss-octavic-simultaneous-rational-unit-power-ladder.md) permits rational-unit fourth powers when β≡0 mod 8. The global result is different for **empty rational coefficient support**, i.e. when all allowed coefficient ratios are ±1.

**Theorem.** For any nonzero even integer β, the four octavic coordinates do not simultaneously lie in a projective fourth-power chart in the named global field F with coefficient ratios ±1. At β=0 they do, and the same local within-pair bound rules out eighth powers there. This does not exclude nontrivial rational coefficient support, algebraic-unit coefficients, or taking roots in a larger field.

Use the [global field classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c03c7b58e6c7599944f76f15be59fb1f2caeb32f/sources/gauss-octavic-even-rational-dyadic-splitting-units.md). Write Δ=β²−8, δ=9−2β, W+2/W=β, X+X⁻¹=2/W−2, and Y+Y⁻¹=W−2. The normalized tuple has two within-pair ratios X⁴,Y⁴ and a cross ratio
```
R = −2 (XY)²/W².
```
The within-pair ratios are literally fourth powers. So the question is whether R or −R is a fourth power in F. This question does not depend on replacing X or Y by its reciprocal.

The cited local results already dispose of β not divisible by eight. Hence below β≠0 is divisible by eight, and Δ has rational local squareclass −2 at 2, because Δ/8≡7 mod 8. The squareclass of δ is locally trivial at 2.

## Global quartic fields

If δ is a rational square then [F:Q(W)]=2. The [cross-pair norm at exponent 2[F:Q(W)]](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b37a2cb9e366480802c00b54e52f209655024c35/sources/octavic-even-return-global-cross-norm-power-obstruction-20261216.md) forces Q(W)=Q(√2) for a fourth-power lift with empty rational support. This contradicts the dyadic squareclass −2 of Δ. Equivalently the required Pell condition Δ=2b² fails mod 32 when β is divisible by eight.

## Global dihedral fields

If δ is not a square, the quadratic subfields of F have squareclasses Δ, δ, Δδ. None is the rational class of 2: at the dyadic place their classes are respectively −2, 1, −2. Thus √2 is not in the **global** field F, even though its named local completion contains √2.

First let β<0. Both real W roots are negative, and both traces X+X⁻¹ and Y+Y⁻¹ are strictly less than −2. Thus F in this embedding is a real field. A square for one sign of R would require √2 or √(−2), and neither is in F.

Now let β>0. Since √2 is absent, −R cannot even be a square. If R is a fourth power, √(−2) belongs to F and one of its square roots
```
±Z,  Z = √(−2)·XY/W,
```
must itself be a square in F. Choose the real embedding with W>4 (available for β≥8). Here Y is real, while X lies on the unit circle and complex conjugation c takes X to X⁻¹. Consequently
```
Z c(Z) = 2Y²/W².
```
If ±Z=T², this same product equals (T c(T))². Multiplying its square root by W/Y would put √2 in F. Contradiction. This complex-conjugation norm is the extra test beyond individual reciprocal pairs and the dyadic classification. At β=8, for example, Δδ=−392 has squareclass −2 and the cross ratio is a global square, yet the norm rules out a fourth power with either sign.

## The exceptional zero address

For β=0 take W²=−2 and the reciprocal signs with XY+(XY)⁻¹=0, one of the two trace values 3−β±√δ. Then R=(XY)²=−1, so choosing its coefficient ratio −1 turns it into 1, while X⁴ and Y⁴ are already fourth powers. The [within-pair dyadic depth at β=0](https://github.com/eliottcassidy2000/math/blob/25c0a1b8b13f4f1fe85ebd271b00245086e7b250/research/octavic-even-address-sharp-rational-pair-power-depth.md) is two, excluding eighth powers even with arbitrary rational dyadic-unit ratios.

No assertion about the full absolute shtuka construction follows.

## Additional necessary condition with arbitrary rational support on the positive branch

For positive β divisible by 8, allow an arbitrary rational dyadic-unit ratio C. Write q=−2/C. A fourth-power lift R/C=T⁴ forces q to be square in F, and ±sqrt(q)XY/W=T². Since q has odd dyadic valuation, its squareclass must be Δ or Δδ (δ is a unit). If q<0, complex conjugation at W>4 would force −q square in F, by the same norm that excluded the empty-support case. The only real quadratic subfield is Q(sqrt(Δ)). Comparing classes would make −δ=2β−9 a rational square, impossible because it is 7 mod 16. Therefore q>0, its class is Δ, and C is negative.

Now use the involution swapping W and 2/W and swapping X and Y (the independent signs of the full D4 action allow this choice). It fixes XY and negates sqrt(q). Multiplying ±sqrt(q)XY/W by its image gives −q(XY)²/2. Since the original element was a square, −q/2 must be square in F. Its class is −2Δ, which is locally trivial at 2 but negative rational. The only possible nontrivial quadratic subfield class is therefore δ. In particular

    −2(β²−8)(9−2β) must be a rational square.

For β=8t this is the integer condition (8t²−1)(16t−9) square. The two factors have gcd dividing 49, and the first is 7 mod 8, so their common squarefree part must be 7. Hence the condition implies 8t²−1=7u² and 16t−9=7v² for integers u,v. This is necessary, not sufficient for a global lift. It excludes β=16 immediately; β=8 satisfies the necessary condition but still fails with empty support. A finite search of positive t<20,000,000 found only t=1 for this necessary condition; no finiteness or uniqueness assertion follows.
