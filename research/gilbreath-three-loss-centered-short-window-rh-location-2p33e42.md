# A centered prime count puts the odd three-loss slab above 2.33×10^42 under RH

**Conditional on the ordinary Riemann hypothesis; no GRH arithmetic-progression estimate is used.** For the specified hypothetical odd first failure with exactly three units of loss, the first actual-prime plateau slab must start above **2.33×10^42**. This improves the [previous RH endpoint fence at 5.4×10^40](https://github.com/eliottcassidy2000/math/blob/d68974a464b4343d8ef6cf2adb4ee32d49290db3/research/gilbreath-three-loss-live-coordinate-location-transfer.md). It does not prove Gilbreath, constrain other routes, or improve the unconditional numerical bound.

The inherited slab has L=345744867380 consecutive prime gaps, physical length at least S=155216000000000000000000 ([span proof](https://github.com/eliottcassidy2000/math/blob/11b9555814705344daa95007816f772f83fc2a6e/research/heraclitus_gilbreath_three_loss_live_repair_coordinates_20261215.md)), and starts at A>10^34 even without RH ([location proof](https://github.com/eliottcassidy2000/math/blob/d68974a464b4343d8ef6cf2adb4ee32d49290db3/research/gilbreath-three-loss-live-coordinate-location-transfer.md)). In particular every subinterval of the slab contains at most L+1 primes. We use that exact containment, not merely a global bound on the two endpoints.

## Retain the quantitative mass instead of just the prime-existence verdict

Apply [Dudek–Grenié–Molteni, arXiv:1503.05403, Eq. (3.1)](https://arxiv.org/pdf/1503.05403#page=5) with
```
lambda = log x, c = 1/2+2/lambda,
h = c sqrt(x) lambda, beta = lambda/pi, T = sqrt(x)/(pi c).
```
For 10^34≤x≤2.331×10^42 we have 78<lambda<97.6, 1/2<c<0.526, T>14.14 and h<x/sqrt(3), so the displayed inequality applies. The subtracted terms in (3.1), divided by sqrt(x), sum to less than lambda/2+1.9. A uniform check (retaining ample slack) is:
- log T = lambda/2 − log(pi c) < lambda/2 − 0.45.
- The next term is (2/pi)(log T)/beta < 1.
- The constant term 3−log(2pi) is below 1.17.
- The next two beta terms are bounded respectively by 2 log(2pi)/lambda < 0.048 and 2pi/lambda < 0.081.
- All other terms together are below 0.001: the cube-root term is 3x^(−1/6)<0.000007, while h/x<52·10^(−17), log T<49 and beta>24 bound the remaining multiples of h/x; the last tiny reciprocal term is 3/(x h sqrt(x)). The five displayed numerical allowances sum to less than 1.9.

Consequently the logarithmic prime mass on (x−h,x+h) is at least 0.1 sqrt(x). Count primes rather than prime powers, as (3.1) already does. This uses the inequality behind the prime-existence claim, not its weaker stated alternative at the larger halfwidth for sqrt(x) witnesses.

## Fit the analytic window inside the first S units of the slab

Suppose A≤2.33×10^42 and center at x=A+S/2. Then 10^34<x<2.331×10^42 and sqrt(x)<1.527×10^21. The length is bounded by
```
2h = sqrt(x)(log x+4) < 1.527×10^21 · 101.6 = 1.551432×10^23 < S.
```
So the window lies strictly in the slab. Its logarithmic prime mass is at most 99(L+1)<4×10^13, because x+h<2x and log 2<0.7. But RH gives mass greater than 10^16, a contradiction. In particular this bounds the *start*, not just the endpoint. Keeping the class labels would be needed to attack the separate [sharper mod-15 count](https://github.com/eliottcassidy2000/each-problem/blob/0b26dc80c4012959244aa69635ae96fd5c76623f/gilbreath/three-loss-sharp-mod15-two-class-veto.md); no such class estimate is claimed here.

## Exact rational checks of the fit

For the logarithms, use 2.7182818<e<2.7182819 and raise the upper comparison to the fifth power.
```js
const L=345744867380n,S=155216n*10n**18n;
const a=233n*10n**40n,xMax=2331n*10n**39n,b=1527n*10n**18n;
const v=27182818n,d=10000000n,u=27182819n;
if(!(2n*a+S<2n*xMax && b*b>xMax &&
     u**78n<d**78n*10n**34n &&
     v**488n>d**488n*xMax**5n &&
     1016n*b<10n*S && 99n*(L+1n)<4n*10n**13n))
  throw Error("centered RH interval");
```
