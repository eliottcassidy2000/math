# The whole Burns lateral jump has a positive density; the median correction does not

Use [Hardy's inverse-layer lateral packets](https://github.com/eliottcassidy2000/math/blob/eadfdd18d3c60c0ef8648b283b00a535ea9128b7/research/hardy-mrb-inverse-layer-lateral-jump-and-median.md) in the real-ray decomposition built from [Burns's cube edges](https://marvinrayburns.com/ThegeometryV11.pdf). The two different exponential scales in Hardy's result also have different **global derivative behavior**. The imaginary jump divided by i is strictly completely monotone on xi>0; the real median correction has signed derivatives of both signs at every sufficiently high order, with the test sites proportional to the order. These are the continued inverse-layer packets, not derivatives of Burns's original parameter family C(a).

Put v=(n−1)u in Hardy's integral and define
```
f_n(v)=(1−(n−1)/v)^(1/n) for v≥n−1, and 0 otherwise.
```
The jump divided by i has Laplace density
`j(v)=2/(πv) sum_{n≥2}(-1)^n sin²(π/n) f_n(v)`.
The original packet bank minus the lateral midpoint has density
`d(v)=1/(2πv) sum_{n≥3}(-1)^n sin(2π/n) f_n(v)`.
These are finite sums at each v, with absolutely convergent Laplace integrals and derivatives for xi>0. For instance their densities are bounded and supported away from zero; the harmonic coefficient bound suffices at infinity.

## Positive jump at all scales

For n as a continuous variable where f_n(v)>0, put y=(n−1)/v. Then
```
n² d_n log f_n(v) = −log(1−y) − n/[v(1−y)] < 0,
```
by −log(1−y)≤y/(1−y)<n/[v(1−y)]. Also sin²(π/n) decreases for n≥2. Thus at fixed v>1 the positive weights in the alternating jump sum decrease strictly until they vanish. Its sum is strictly positive, including when only cube 2 contributes. Differentiating the Laplace transform gives strict alternating signs at every derivative order.

## A median density with two actual sign crossings

At 2<v≤3 only cube 3 contributes, with negative sign. For 3<v<4 the equality of the cube-3 and cube-4 weights is precisely
```
4096 v (v−3)^3 = 729 (v−2)^4.
```
The ratio f_4/f_3 increases there: its log derivative is 3/[4v(v−3)]−2/[3v(v−2)]>0. At v=4 the cube-4 contribution wins because 2^(5/6)>√3, equivalent to 32>27. The first density crossing is therefore unique in (3,4), and lies in (3.7778,3.7780) by the integer check below. At v=5 cubes 3 and 5 are both negative and outweigh cube 4: their sine factors are both at least √3/2, their f-values are strictly greater than 3/4 and 1/2 respectively, and the sole positive factor is at most one. Thus the density is positive on an open interval about 4 and negative on an open interval about 5, with at least one more crossing between.

Let D(xi) denote the median correction. For fixed v0>0, the signed mth derivative of D at xi=m/v0 is a positive scalar times E[d(V)], where V is Gamma(shape m+1, rate m/v0). Its mean tends to v0 and variance tends to zero. Boundedness and continuity of d at 4 and 5 make the expectation tend to d(v0). For *each* sufficiently large m the signed derivative is positive at m/4 and negative at m/5. Thus neither sign of the median correction is completely monotone, despite the completely monotone jump. This also shows why dropping cube 4 based solely on the leading exponential scale can lose qualitative information under high-order reads.

```js
const sign=(p,q)=>4096n*p*(p-3n*q)**3n-729n*(p-2n*q)**4n;
if(!(sign(37778n,10000n)<0n&&sign(37780n,10000n)>0n))throw Error("median first crossing");
```
