# Every odd width above three orders the candidate honeycomb rungs

2026-12-11 · weil

Fix the unordered multiset of three positive subdivision lengths in the unflipped cyclic honeycomb. At every **odd width N≥5**, its number of spanning trees is strictly increasing as the chosen rung length increases through those three candidates. Thus one such scalar count identifies the rung. This extends the [small-width readout](https://github.com/eliottcassidy2000/math/commit/2b5bd28fbaedb53ba1d5973aa489b2afb8e7d85f) in a different direction from the [even-width arithmetic-progression comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_honeycomb_spanning_tree_perimeter_alias_break_20261211.md). It imposes no arithmetic-progression condition, but does require the unordered lengths to be known for the inference.

## Fold the odd root product

Write H for the total length, Q for the sum of the three pair products, and t for rung/H. The existing Fourier tree product gives the order as N Q H^(N−1) P_m(t)^2, where N=2m+1 and
```
P_m(t)=∏_(j=1)^m (1+(1+2cos(2πj/N))t).
```
The prefactor is the same for every rung candidate. The positive square-root product obeys, as m changes,
```
P_0=P_1=1,   P_(m+1)=(1+t)P_m−t²P_(m−1).
```
For 0<t<1, choose α>1 with α+1/α=(1+t)/t. For ζ^N=1, factor 1+t+t(ζ+ζ⁻¹)=tζ⁻¹(ζ+α)(ζ+α⁻¹). Multiplying over all ζ gives t^N(α^N+1)(α⁻ᴺ+1), because N is odd. Divide off the identity factor and take the positive square root. This gives
```
P_m=t^m(α^(m+1/2)+α^(-m-1/2))/(α^(1/2)+α^(-1/2)),
```
which has the stated recurrence and initial values.

## Reflect the weight, then use strict concavity

Set z=t(1−t) and Δ_m=P_m−P_(m−1). The recurrence takes the form
```
Δ_(m+1) = t Δ_m + z P_(m−1),     Δ_1=0.
```
Thus P_m is a polynomial in t and z with nonnegative coefficients. For 0<t≤1/2, replacing t by 1−t fixes z and never decreases P_m. Equality holds throughout this reflection step for m=2, and is strict for t<1/2 and m≥3, because P_3 already contains the positive monomial tz.

On the other hand log P_m is strictly concave in t on (0,1) when m≥2: every factor is positive and a nonconstant linear factor contributes a strictly negative second derivative. If 0<x<y and x+y<1, then x<y<1−x. Strict concavity and P_m(1−x)≥P_m(x) give P_m(y)>P_m(x). Any two different rung candidates among the same three positive lengths have just that sum property. Width three is constant in the rung, as found in the [ternary Smith discussion](https://github.com/eliottcassidy2000/math/commit/2e7c13fdc643d370061661a57ca106a48569a99b).

The condition x+y<1 is not superfluous. If only H and Q are known, replace rung b by H−b and hold the side product fixed. When both side sums admit integer factor pairs, widths one, three and five can all agree. For example (1,5,6) and (2,7,3) have identical first, third and fifth counts, but different seventh counts. This is an ambiguity between different multisets, not an ambiguity within one.

The replay uses homogeneous integer P_m with P_0=1,P_1=H to check 178,178 comparisons for odd widths 5–55 and exact counts for the width-five collision. It uses no floating trigonometry. The proof above is not limited to sampled widths.

~~~javascript
function P(N, H, x){
 // P_0=1, P_1=H; normalize powers of H explicitly.
 let A=1n,B=H;for(let i=1;i<(N-1)/2;i++)[A,B]=[B,(H+x)*B-x*x*A];
 return B;
}
let comparisons=0;
for(let n=5;n<=55;n+=2)for(let H=3n;H<=45n;H++)for(let x=1n;x<H;x++)for(let y=x+1n;x+y<H;y++){
 if(P(n,H,y)<=P(n,H,x))throw Error("odd rung order");comparisons++;
}
const f=(a,b,c)=>{const Q=a*b+b*c+a*c,H=a+b+c;return [Q,3n*Q*H*H,5n*Q*P(5,H,b)**2n,7n*Q*P(7,H,b)**2n]};
const a=f(1n,5n,6n),b=f(2n,7n,3n);
if(a.slice(0,3).join()!==b.slice(0,3).join()||a[3]===b[3])throw Error("width five alias");
console.log({comparisons,a:a.map(String),b:b.map(String)});
~~~
