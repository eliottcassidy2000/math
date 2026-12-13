# Mellin comparison of masked reliability curves, even when the width polynomials cross

This works inside the [masked matrix reliability curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) for symmetric blocks. It combines the [log-polynomial endpoint comparison](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57) and the [Gibbs dual comparison for triples](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232), but neither pointwise polynomial dominance nor three blocks is required.

Let x,y be lists of positive widths of equal length, sum and square sum S. Set Q_x(t)=∏(t+x_i) and g(t)=log(Q_x(t)/Q_y(t)). Then for 1<s<2,
```
sum_i x_i^s − sum_i y_i^s
  = −s sin(π(s−1))/π · integral_0^∞ t^(s−1) g(t) dt.
```
Indeed x^s = [sin(π(s−1))/π] ∫ t^(s−2) x²/(t+x) dt. Upon taking the difference, x²/(t+x)=x−t+t²/(t+x) leaves only the logarithmic derivative term. Integration by parts gives the identity. The equal first two moments and equal length give g(t)=O(t^−3), which proves convergence and makes both boundary terms vanish. Taking s down to 1 yields ∫g=∑ y_i log y_i−∑ x_i log x_i. Taking s up to 2 recovers the Shannon comparison with ∫ t g(t) dt.

**One-crossing criterion.** Suppose g(t)≤0 for t<t₀ and g(t)≥0 for t>t₀, with t₀>0. If ∫g≥0 and g is nonzero, then ∫ t^a g(t) dt>0 for every 0<a≤1: subtract t₀^a inside the integral, and the remaining integrand (t^a−t₀^a)g(t) is nonnegative on both sides and positive somewhere. Thus a single elementary check, ∏x_i^(x_i)≤∏y_i^(y_i) when widths are integers, certifies strict power-sum order for every 1<s<2 and the strict Shannon endpoint. Pointwise Q_x≥Q_y is the special case where no negative region needs to be paid for.

**Reliability conclusion.** For Δ in (1,2), all finite dual parameters t≥0 use the width exponent s=2(1+t)/(Δ+t), strictly between 1 and 2. Lower x power sums make every dual objective smaller than the corresponding y objective. At each positive error exponent evaluate at a finite minimizer for y to obtain the strict same order for the optimized rate, and use the Shannon endpoint at zero. This includes the unit equilateral case Δ=3/2. No comparison of global arithmetic norms is claimed.

**Concrete crossing.** Take x=(1,5,6,14), y=(2,2,9,13). Both sums are 26 and both square sums are 258, hence their cut ranks match for the same inner setup. But
```
Q_x(t)−Q_y(t)=48(t−1).
1^1·5^5·6^6·14^14 < 2^4·9^9·13^13.
```
The last inequality is exact integer arithmetic (replay below). The x mask therefore has strictly lower rate at every precision, although its Q is *smaller* at t=0. A pointwise Q test cannot certify this pair in either direction.

```js
const x=[1,5,6,14],y=[2,2,9,13];
const moment=(a,k)=>a.reduce((s,z)=>s+z**k,0);
const Q=(a,t)=>a.reduce((s,z)=>s*(t+z),1);
const C=a=>a.reduce((s,z)=>s*BigInt(z)**BigInt(z),1n);
if(moment(x,1)!==moment(y,1)||moment(x,2)!==moment(y,2)||C(x)>=C(y))
  throw Error("moment or sign");
if([0,1,2,3,4].some(t=>Q(x,t)-Q(y,t)!==48*(t-1)))throw Error("polynomial");
```
