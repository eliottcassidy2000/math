# A smoothed carry tail lowers the cubic upper constant to 21

In the unrestricted signed critical carry model, the asymptotic upper bound improves from [Euler's 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) to
```
limsup L_min(r)/r^3 <= 21.
```
The change is to smooth the *real carry box before projecting onto its moment jet*. Controlling neighboring carries separately paid edge cost 145 times their height. A fixed-width moving average pays only 17.5 times the control height, while the polynomial tests barely change on a cubic-length window. Exact quotient rounding then recovers the integer tail. This does not address the pinned phase or prove Collatz.

## Carry and edge budgets

Keep the same integral ramp, b=17^r, D=17b+65, a=64/81, y_0=b, y_s=0. By the [ramp estimate and exterior functional](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md), limsup s/r <= τ=ln(17)/ln(81/64)<12.1, and the required tail moments are the exterior signed geometric functional minus the ramp.

Use an integer grid I=[u,u+M], u=s+1, M=21r^3, and real controls v_i in [−0.96b,0.96b], extended by zero outside I. For W=256 define y_j=(v_j+...+v_(j-W+1))/W. This tail is zero through s, has finite support ending at u+M+W−1, and its zero joins obey the same edge bound as its interior:
```
|81y_j−64y_(j+1)| <= 17·0.96b + (128/W)·0.96b = 16.8b.
```
Indeed y_j−y_(j+1) is the difference of two controls divided by W. This is the available slack before rounding, not an assumption that the integer rounding preserves smoothing.

## The smoothed moment box still contains the target

For a real polynomial p of degree <r, put S=max_I |p|, with the maximum taken over the real interval, and q(x)=(p(x)+...+p(x+W−1))/W. The tail moment equals Σ_i v_i q(i). On the real interval [u,u+M+W−1], Chebyshev extrapolation bounds |p| by S exp(2r sqrt(W/M)), which is (1+o(1))S. The interval form of Markov's inequality then gives max |p'| = O(r^2 S/M)=O(S/r). Hence max_I |q−p|=O(S/r), and S<=(1+O(1/r)) max_I |q|. Apply the same discrete Legendre/variation estimate as Euler to q, to get
```
S <= (1+O(1/r))/(21r) · Σ_(i in I) |q(i)|.
```

At real distance d to the left of I, the sharper Chebyshev bound is S cosh(2r sqrt(d/M)), using arcosh(1+2d/M)<=2 sqrt(d/M). Integrate the charge along the ramp instead of evaluating its worst endpoint at every site. Since s/r is eventually less than 12.1, |y_j|<=b, and the smooth ramp envelope is uniformly continuous in d/r on this interval, the total ramp moment in absolute value is at most
```
b S r [ ∫_0^12.1 cosh(2 sqrt(t/21)) dt + o(1) ].
```
The exterior geometric term is O(bS), as in Euler: the inequality 2r sqrt((s+1+n)/M) <= O(1)+λ n/2 + O(1/r) ensures absolute summability against a^(n−1), where λ=ln(81/64).

Combining the bounds, the target support divided by bΣ|q(i)| is at most
```
∫_0^(12.1/21) cosh(2 sqrt(t)) dt + o(1) < 0.956 + o(1).
```
For an entirely rational check bound the endpoint by 577/1000. The series is Σ_(k>=0) 4^k t^(k+1)/((k+1)(2k)!). Sum through k=4 and bound the remainder by the k=5 term times 1/(1−26/1000); this is <956/1000. Thus convex separation gives real controls of height 0.96b that simultaneously satisfy all r tests.

The resulting tail polynomial has integral first r Hasse coefficients, since the required whole jet and the prefix jet are integral. Apply the [quotient-by-(z−1)^r rounding lemma](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md) on its entire support. The change in any edge is at most 145·2^(r−1)=o(b); for sufficiently large r this fits within 17b+65. The ramp and boundary remain unchanged. Length is 21r^3+O(r), proving the bound.

## Archive lenses

- [The curried toothpick extension grammar](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/05-knowledge/results/toothpick_grammar_creators_20261116/GRAMMAR.md) moves a tournament extension through a quadratic statistic. Our parallel is operational: transpose the carry average onto the test polynomial instead of estimating the smoothed carry image coordinate by coordinate.
- [The odd-scale square-sum false-edge coefficient](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/research/square-sum-false-edge-density-exact-crt-coefficient.md) retains triangular pair occupancy under a mesh sum rather than using its maximum. This motivated summing the actual distance profile of the ramp.
- [The ten-window fractional Bessel tail](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/research/henriksson-fractional-bessel-tail-ten-windows.md) avoids charging the entire exterior at the worst derivative. The analogue here is to split the linear-in-r occupied ramp from the O(1) geometric tail, rather than pay the same extrapolation price for both.
