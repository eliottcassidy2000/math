# The two winning square joins have no infinite bounded-tape third join

Fix the two length-32 inverse tapes at the first two landings in the [sharp shared-seed result](collatz-shared-seed-raw-square-joins-sharp-32.md), with their [independent first-meeting replay](collatz-length-32-pell-witness-first-meetings-checked.md). Start the positive shortcut orbit at B−5 with B=8^k m, k≥7 and m as in that setting.

For every fixed pair of horizons J,L, **only finitely many seeds having both named square joins can have a third fresh raw-square join at a later landing j≤J using an inverse tape of length ≤L**. Inside the initial repeated 110 ascent we can drop the bound J altogether. This does not exclude isolated triples or unbounded inverse tapes, and after the ascent it does not give a uniform bound on the landing index.

## Separate affine zeros, not just residues of sampled roots

Write the jth landing along a specified forward parity word as
```
y_j=(3^g B+C_j)/2^j.
```
At landing 3 the value is (9/8)B−5, congruent to 1 mod 3. Its incoming step is even, and the only possible distinct incoming edge would be odd, which exists only if y_j≡2 mod 3. So there is no third fresh join there. The same reasoning skips the end of each complete initial 110 block.

At j=4 the forward numerator constant is C₄=−112. Each later even step preserves the numerator constant, and an odd step replaces it by 3C_j+2^j. Hence 16 divides C_j for every j≥4, irrespective of the subsequent parity.

An inverse tape of positive length l with h odd commands sends y to (2^l y−D)/3^h, with D integral. Thus the *raw sum* y+rival has its unique zero in B at
```
[2^j D − (3^h+2^l) C_j] / [(3^h+2^l)3^g].
```
The denominator is odd. From j≥4 this zero belongs to 16 Z₂. The two pinned raw sums instead have exact zeros 92064214136/14755320499 and 115309443476/14755320499, with valuations 3 and 2. For independent replay, start with the affine landing constant C=−7 or −10 and denominator d=1; the next inverse bit b updates (C,d) to (2C−bd,3^b d). The listed words give d=10460353203 and C=−64873848783 or −154842715791. Add the landing constant a second time as part of forming rival + landing, not as another inverse step.

For a fixed forward and reverse word for the third landing, the three affine raw forms now have distinct zeros, hence their product is a nonsingular cubic. Clear denominators by multiplying the squared side by a square of a common denominator. An integer B realizing three square sums gives an integral point on this genus-one curve. [Siegel's theorem and the effective genus-one method of Baker–Coates](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/integer-points-on-curves-of-genus-1/2E2195CEC3D50EA56836A7C0945603B3) make this a finite, in-principle effective filter. There are finitely many words under J and L. The cubic product check is necessary only; a surviving B must still pass each separate square, parity, strict height and first-meeting condition.

## Why a bounded reverse tape controls the landing inside the ascent

At j=3q+r still in the repeated 110 segment (0≤r<3), put T=(9/8)^q. Then y_j≥TB−10. Each reverse command multiplies the shifted value y+1 by at least 2/3 for positive y. A rival <B−5 reached in at most L reverse steps therefore requires
```
(2/3)^L T(B−9) < B−4,
q < [L log(3/2)+log 2] / log(9/8).
```
The second inequality uses B≥8^7. So a reverse length cap forces a uniform forward cap in this segment, and the cubic argument applies. Along any infinite subfamily with the two original wins, a third fresh square join in this ascent must eventually exceed every fixed reverse length cap (or not occur). Tightening local residue filters on one fixed short menu cannot give an infinite third Pell progression.
