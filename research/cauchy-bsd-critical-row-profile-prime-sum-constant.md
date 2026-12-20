# The limiting critical-row profile has an explicit prime-sum constant

Use the [discrete local profile](https://github.com/eliottcassidy2000/math/blob/0a43dcaa0632809efb4fe3b97f8c204d1c8c0ed7/research/bsd-finite-degree-critical-prime-band-discrete-row-law.md) and [Euler's row-switch expansion](https://github.com/eliottcassidy2000/math/blob/cf690d52cce926d9e7ab5e3b073e6cc0167c47e1/research/euler-bsd-finite-degree-critical-row-inverse-clock.md). Let c=49/50, F0=5c²/4, and
```
F(t)=F0 f(t/(40c)),
f(u)=16u max_(m integer ≥1) m[1−sqrt((m+1)u)]_+².
S(T)=sum_(p prime) (log p)/(p+1) F((p+1)/T).
```
This is a theorem for the limiting profile sampled on actual primes:
```
S(T) = F0 log T + F0[−γ + 2 ζ′(2)/ζ(2) + log(20c) − 4/3 − J] + o(1),
J = integral_(0 to ∞) [f_cont(u)−f(u)] du/u ≈ 0.07299.
```
Here f_cont replaces integer m by a positive real m. The full additive constant for c=49/50 is about −0.17759. This does **not** assert that the finite-height arithmetic optimization has the same constant: replacing its finite profile, prime by prime, needs a uniform o(1) bound after weighting, as well as the separate transfer assumptions.

## Subtract the flat part before using the PNT

By partial summation with a standard strong [prime number theorem estimate](https://arxiv.org/abs/1401.2689), sum_(n≤x) Λ(n)/n = log x + C + o(1); the existence of C follows from integrability of the PNT error after division by x². Abel summation at s→0+ and −ζ′(1+s)/ζ(1+s)=1/s−γ+O(s) give C=−γ. Remove prime powers of order at least two and change the prime denominator from p to p+1:
```
sum_(p≤x) log p/(p+1) = log x − γ − sum_p 2 log p/(p²−1) + o(1)
                      = log x − γ + 2ζ′(2)/ζ(2)+o(1).
```
Now subtract F0 on t≤20c. The remainder is O(t) near zero, continuous away from the subtracted step, and compactly supported. Weighted prime sums on each fixed t-annulus converge to integration against dt/t by the PNT (use step approximations); the discarded small t<δ contributes O(δ) uniformly by Chebyshev's bound. The resulting additional constant beyond the flat part is F0 times the integral of (f(u)−1)/u from 0 to 1/2. The shift from p to p+1 in the scaled position changes neither the annulus limit nor the cutoff constant.

## Integrate the continuum, then charge the row discretization

For u<1 let δ=sqrt(u(m+1)) at the real maximum. The stationarity identity is u=δ(2δ−1), with δ increasing from 1/2 to 1. Set x=2δ−1, so u=x(x+1)/2 and f_cont=(x+1)(1−x)³. Consequently
```
f_cont du/u = (1/x−1−3x+5x²−2x³) dx.
lim_(ε→0) [integral_(ε to 1) f_cont du/u + log ε] = −4/3−log 2.
```
Subtract J to recover the discrete integral, proving the formula. For a numerical replay sum the exact elementary integrals on each interval between row switches, then bound the tail: for u<1/8, use m=floor(1/(4u))−1 to get 1−8u≤f(u)≤1. A million switches give an analytical tail bound below 0.000002 on J (separate from ordinary floating-point error in the replay).

## The inner row oscillation averages to a second-order cost

In physical t coordinates, G(t)=F0 f_cont(t/(40c)) satisfies
```
G(t)−F(t) = (t²/160) dist(10c/t,Z)² + O(t³).
integral_(0 to η) (G(t)−F(t)) dt/t = η²/3840 + O(η³).
```
The first line is the uniform short-side expansion. For the second, change variables to z=10c/t. The squared distance has period one and mean 1/12. Subtract its mean; the periodic primitive is bounded, so integration by parts gives O(η³) against the transformed z^(−3) weight. This explains why the row penalty survives prime averaging but does not generate a term linear in the inner cutoff η. The statement takes the prime-bank limit for a fixed annulus first and then shrinks η; it does not assert prime equidistribution through moving sawtooth cells on arbitrary joint scales.

Archive crosswalk: the [Pell–Mondrian cutoff](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/mondrian-pell-frontier-log-statistics-and-uniform-cutoff-law.md) distinguishes uniform and logarithmic weights, here dt versus dt/t; the [strict lattice-face card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/strict-lattice-face-prime-ranking.md) keeps an actual discrete row cost; the [Collatz choice ladder](https://github.com/eliottcassidy2000/math/blob/a7066bdefaebf8a59e923658c583d97caaaa45f2/05-knowledge/results/collatz_procgen_20260922_synthesis.md) is the contrasting case where local choices cannot simply be summed as if they already share a global carrier. Here the prime-sum reduction is exact only for the specified scalar surrogate.

```js
const c=49/50,p0=5*c*c/4;
const U=m=>((Math.sqrt(m+2)+Math.sqrt(m))/(2*Math.sqrt(m+1)*(Math.sqrt(m+1)+Math.sqrt(m))))**2;
const I=(m,u)=>16*m*(u-(4/3)*Math.sqrt(m+1)*u**1.5+(m+1)*u*u/2);
let sum=0,top=.5;
for(let m=1;m<=1000000;m++){
 const low=U(m);
 sum+=I(m,top)-I(m,low)-Math.log1p((top-low)/low);
 top=low;
}
const B=-.57721566490153286+2*(-.93754825431584377)/(Math.PI*Math.PI/6);
console.log([sum,8*top, -4/3-sum, p0, B, p0*(B+Math.log(20*c)+sum)]);
```
