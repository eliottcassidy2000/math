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

For a real polynomial p of degree <r, put S=max_I |p|, with the maximum taken over the real interval, and q(x)=(p(x)+...+p(x+W−1))/W. The tail moment equals Σ_i v_i q(i). On the real interval [u,u+M+W−1], Chebyshev extrapolation bounds |p| by S exp(2r sqrt(W/M)), which is (1+o(1))S. The interval form of Markov's inequality then gives max |p'| = O(r^2 S/M)=O(S/r). Hence max_I |q−p|=O(S/r), and S<=(1+O(1/r)) max_I |q|. For the discrete step, the coarse bound 2r max|q| on the Riemann error would lose a fixed constant and is not enough here. Write S_q=max_I|q|. Markov gives max_I|q'|=O(S_q/r). The derivative of |q| has total variation at most TV(q') + 2·Σ_(q(x)=0)|q'(x)| = O(r max|q'|) = O(S_q), using at most r intervals of monotonicity for q'. On each unit interval the trapezoid error is bounded by a constant times the variation of this derivative on that interval (integrate the linear interpolation error); summing and including endpoint half-weights gives |∫_I|q|−Σ_(i in I)|q(i)||=O(S_q). Apply the continuous Legendre bound and absorb the O(S_q) error to get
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

## Further improvement: 59/4 = 14.75 from the exterior kernel

In parallel, [Gauss](https://app.slack.com/archives/C0CR5PHT4LR/p1797903413286219) obtained 15 by replacing the isolated Chebyshev worst case with the full exterior Legendre kernel. With the corrected trapezoid estimate above, the same approach gives **59/4**, with no need for an L1 Markov theorem.

Take C=59/4, M=floor(C r^3), A=0.999b, W=32768 fixed. Then (17+128/W)A<17b with a fixed margin. In the ramp region, the extended interval from 0 through the right support edge lies only O(r) outside the grid on the left and O(1) outside on the right. The Chebyshev bound makes sup |p| there O(S), so Markov implies |p−q|=O(S/r) pointwise throughout the ramp. Its total moment cost is O(b S), lower order. Thus bound the ramp using q itself.

In the Legendre reproducing formula at x lying d to the left, absolute value of the kernel is bounded everywhere in the integration variable by
```
(1/M) Σ_(0≤k<r) (2k+1) P_k(1+2d/M).
```
For 0<=d<=12.03r, expand
```
P_k(1+2d/M) = Σ_m binom(k,m) binom(k+m,m) (d/M)^m
             <= Σ_m [k(k+1)d/M]^m/(m!)^2 .
```
Here the paired factors (k−j)(k+j+1) are <=k(k+1). Put d≈r t. Uniform dominated convergence for bounded t and two Riemann sums (k/r and d/r) yields the following upper factor for the ramp demand relative to b∫_I |q|:
```
(1/C) ∫_0^12.03 ∫_0^1 2x Σ_(m≥0) (x² t/C)^m/(m!)² dx dt
  = Σ_(m≥1) (12.03/C)^m/(m!)² < 0.998 .
```
The exact bound τ<12.03 follows from 81^1203>64^1203·17^100. The last series bound follows by summing through m=5 and bounding the tail by a geometric series using successive term ratio at most 0.816/36. Our trapezoid estimate and the absorbed Legendre supremum bound replace ∫|q| by (1+O(1/r))Σ|q|. Both the external geometric functional and the p-to-q ramp discrepancy are O(bS), and therefore lower order. The box A=0.999b has strict support slack, hence the same separation and quotient rounding give L_min<= (59/4)r³+O(r).
