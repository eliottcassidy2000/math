# Project 04: the image ceiling and the height feedback have different thresholds

Retain the real inequalities of [P.M72190](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M72190.lean), except that the last is written p ≤ 10^700(d+h)^b with arbitrary fixed b>0. This is a controlled deformation of the real interface, not a replacement for the released arithmetic height theorem. The actual source has b=120.

Let t=log A, x=log p, 1≤d≤(A/10^30)^(1/7), and define
```
J  = 10^33 d^7 x^3 exp(−x/4)
D0 = dx + d log 6 + 80d² + 2d³x + d² log d + J
a  = 3600 A x [2d²/(exp(x)+1) + 10^33 d^7 exp(−x/4)]
K  = 3600 x [1+A(1+D0)]−1
```
The upper-height inequalities eliminate exactly to (1−a)h ≤ K. Write xf for the large solution a=1. It is a genuine change in the feasible height interval: for x≤xf near xf, all large heights work, while for x>xf the height is capped by K/(1−a). For fixed bounded b>0, all large A have a unique upper endpoint x* above xf, given exactly by
```
1−a(x*) = K(x*)/[ exp((x*−700 log 10)/b) − d ].
```
Indeed a decreases for x>4. On x>xf and x>2b, dividing d+K/(1−a) by x² leaves a positive nonincreasing function (see the exact normalized formula in the [scalar boundary proof](https://github.com/eliottcassidy2000/math/blob/debfed9c4da4c753bea2782ea55ecb6b39b9791e/research/absolute-shtuka-project04-exact-uniform-real-exponent.md)). The image log-margin has derivative at most 2b/x−1<0, diverges positively at the pole and tends to −∞. Thus the new upper endpoint is unique and exact.

## The two leading scales

Suppose log d/t → β ∈ [0,1/7]. Then
```
x*/t → max{ 4(1+7β), b(1+3β) }.
```
The first term is the rate of xf: putting U=log(3600·10^33 A d^7), solve x/4−log x=U up to o(1), giving xf=4U+4log(4U)+o(1). The 2d²/(p+1) feedback term is negligible there. Above the first rate by a fixed linear margin a is exponentially small. There K=(7200+o(1))A d³x²(1+1/(2d²)), uniformly for x comparable to t; the terms O(log d/(dx)) and J/(d³x) vanish. The image margin therefore has leading rate b(1+3β)−x/t. Below the feedback rate but at positive linear x the interface allows arbitrarily large h, so combining the two comparisons gives the maximum above. At the exact power law d=cA^β and the tie b=4(1+7β)/(1+3β), the image branch still wins by (2b−4)log t+O(1): at its no-feedback root x0=b(1+3β)t+2b log t+O(1), a=O(t^(1−b/2))=o(1), hence x*=x0+o(1).

## The marked crossover and the lower-rate side

Set Q=K(xf) exp((700log 10−xf)/b), and retain s=x*−xf rather than only x*/t. For b in a compact positive interval, if Q stays bounded above and away from zero as A grows, s is bounded positive and satisfies
```
exp(s/b)(1−exp(−s/4)) = Q (1+o(1)).
```
This is a genuine joint read of both bounds: on bounded s, a(xf+s)=(1+s/xf)exp(−s/4)+o(1), K(xf+s)/K(xf)→1, and d exp((700log 10−xf−s)/b)=o(1), since Q=O(1) and d/K(xf)→0. The monotone equation brackets s between fixed positive constants, proving the approximation. If Q→0 the same equation with Taylor at xf yields s∼4Q, including exponentially small gaps; use the derivative a′(xf)=−1/4+o(1) instead of subtracting two approximate numbers. In particular for b(1+3β)<4(1+7β),
```
log(x*−xf)/t → (1+3β) − 4(1+7β)/b < 0.
```
Thus the cutoff in the feedback-dominated regime hugs the pole; replacing 1−a by 1 would give a wrong leading power. For b=120 the source is far into the image regime for every allowed β, and the earlier fixed-degree analysis applies. At β=0 the critical b is 4; at β=1/7 it is 28/5. Neither threshold establishes any new arithmetic premises or constructs the absolute shtuka.
