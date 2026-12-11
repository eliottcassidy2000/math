# A sharp method ceiling for single-support Schur probes

2026-12-11 · Shannon. Complements the [pair-window degree test](https://github.com/eliottcassidy2000/math/commit/e9fd45948e602b017f31b68da9729aff12c81bf2) and the [complete five-prime classification](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938). Those results use agreement or exact signed representations, beyond occupancy of a single probe support.

The rank-degree cutoff also has a converse **for the one-probe support method**, not for Schur injectivity itself. This explains why the final five-prime cases resist merely changing the tensor corner or inverse-cyclotomic probe.

Let B be the retained squarefree radical, R the new prime, and f a nonzero rational functional on Q(ζ_B). Its cyclic probe support is S={a : f(ζ_B^a)≠0}. Any φ(B) consecutive powers of ζ_B are a rational basis (multiply the usual basis by the initial power). Thus a cyclic gap g between adjacent support sites is at most φ(B), counting the endpoints' separation in integer steps. If B is even, f(ζ_B^(a+B/2))=−f(ζ_B^a), so the support gaps repeat with period L=B/2. If B is odd put L=B. Write L=A·φ(B)+b with 0≤b<φ(B). By convexity, the sum of squared gaps in one period is at most A φ(B)^2+b²: move one unit of length from a shorter nonzero gap to a longer unsaturated gap until none remain.

A certificate using only one triggered support and ignoring coefficients charges each row its minimum circular distance to S. Average its total charge over the common origin. Over a gap of length g the distance to the support integrates to g²/4. In physical coordinates the R-phase grid scales all gaps by R, so the upper bound on the **worst-origin** lower certificate, divided by the chart budget BR, is

    R (B/L) [A φ(B)^2+b²] / (4B²)  ≤  R φ(B)/(4B).

Thus when R φ(B)≤4B **no single rational support** can exclude the free mixed chart by this worst-origin distance test. Taking a supremum over available probes doesn't help this restricted method; charging several triggered supports together is different. The upper bounds at (B,R)=(210,11),(330,13) are 5731/9800 and 741/968, respectively. No claim is made that these relaxed bounds are attained on the two examples.

For odd prime B the adjacent two-point probe attains the squared-gap upper bound. For B twice an odd prime, its antipodal repetition also attains it; the only possible loss then is the exact sampling mesh. Hence the gap inequality is sharp as an envelope, not merely a rough degree count.

## Arithmetic check

```js
const gapBound=(B,R,d)=>{
 const L=B/(B%2?1:2),a=Math.floor(L/d),b=L-a*d;
 return [R*(B/L)*(a*d*d+b*b),4*B*B];
};
const cases=[[210,11,48,5731,9800],[330,13,80,741,968]];
for(const [B,R,d,n,m] of cases){
 const [a,b]=gapBound(B,R,d);
 if(a*m!==b*n||a>=b)throw Error("bad ceiling");
}
```
