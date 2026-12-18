# Geometric deadline menus are optimal, with a sharp local quadratic loss

For the [nested deadline channel](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md), exponentiated capacity is an edge sum. The [finite sparse-menu result](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) gives O(km²) optimization and a loss bound δ²/8 nats when omitted edges lie in log gaps ≤δ. The special secant shape makes both results sharper:

* With endpoints fixed and arbitrary intermediate masses allowed, the exact optimum is **equal logarithmic spacing**.
* The exact local log-loss envelope over a gap h is **log[(h/e)/g(h)]**, where (g(h) = (1−e^{−h}) exp(−h/(e^h−1))). It is at most h²/24, with sharp coefficient 1/24 as h→0. This replaces the generic 1/8 coefficient.
* With only m available masses, leftmost optimal DP predecessors are monotone. Divide-and-conquer yields **O(km log(m+1))** real operations for k deadlines, not counting any numerical precision certification.

## Exact geometry

For a positive edge a<b, write h=log(b/a). Its secant slope is log b+h/(e^h−1) and its weight is g(h). The edge from zero has weight one. Increasing the endpoint or decreasing the first positive mass only lengthens an adjacent log gap without changing that first edge, so when k≥2 we can include both available extremes.

Put u(h)=h/[4 sinh²(h/2)]. Then `g'/g = u > 0` and `g''/g = u·(u+1/h−coth(h/2))`. With x=h/2 the sign of the bracket is negative precisely when
```
2x sinh x cosh x − sinh² x − x² > 0.
```
Its derivative is 4x sinh²x and its value at zero is zero. Thus g is strictly concave. If B=log(q_max/q_min)>0 and J=k−1, Jensen gives the attainable maximum
```
C_k = log(1+J·g(B/J)).
```
The unique positive masses attaining it form a geometric progression from q_min to q_max. At fixed B, the fine-mesh limit is log(1+B/e), and the k-deadline shortfall equals B³/[24(e+B)J²]+O_B(J⁻⁴).

## Sharp gap loss

By Jensen on each fine positive edge, its weight is at most its integral ∫dq/(e q). A refinement of the coarse edge of log length h therefore has summed weight at most h/e, attained in the limiting fine mesh. The worst ratio against the coarse weight is exactly (h/e)/g(h). If F is its log, then
```
F'(h) = (1/h)[1−((h/2)/sinh(h/2))²].
```
It is nonnegative and at most h/12. For the latter claim put x=h/2. For x≥sqrt(3) the needed lower bound (x/sinh x)²≥1−x²/3 is immediate; below that threshold use sinh(x)/x≤(1−x²/3)^(-1/2), by comparing the even-power series coefficientwise. The coefficient ratios on the right are (2j+1)/[6(j+1)], at least 1/[(2j+2)(2j+3)] on the left. Integrating gives F(h)≤h²/24. Its series begins h²/24−h⁴/960. When a finite deadline menu merges only log gaps ≤δ (any larger gaps have no omissions), the same ratio bound applies to the sum of edge weights, so its total capacity loss is at most F(δ)≤δ²/24. The 1/24 coefficient is sharp for a fine refinement of **one local edge**, not asserted sharp for every full menu at fixed endpoints.

## Finite menu optimization

For fixed stage, write x_j=log(q_j). For two possible predecessors i<i′, their score difference at destination j is a constant plus g(x_j−x_i)−g(x_j−x_i′), which is nonincreasing in x_j by concavity. Thus the leftmost maximizing predecessor never moves back as j increases (new available predecessors are farther right). Compute the middle destination's maximizer, then recurse on the two halves with their predecessor ranges cut at that maximizer. At each depth the total scanned range is O(m), giving the stated O(km log(m+1)) bound. The code checks this routine against the quadratic recurrence on 900 finite menu instances; the monotonicity proof is exact and does not rely on floating point.

These are exact claims about a conditional nested channel. Sparse menus preserve optimized capacity up to the stated loss, not a fixed input prior, exact seam rank, or an actual prime-gap distribution.

```js
const G=x=>{if(x===0)return 0;const y=Math.exp(-x),u=-Math.expm1(-x);return u*Math.exp(-x*y/u);};
function dp(x,k,fast){
 let a=Array(x.length).fill(-Infinity);a[0]=0;
 for(let r=1;r<=k;r++){
  const b=Array(x.length).fill(-Infinity);
  function put(l,h,lo,hi){
   if(l>h)return;const j=(l+h)>>1;let ix=-1,v=-Infinity;
   for(let i=lo;i<=Math.min(hi,j-1);i++){const u=a[i]+G(x[j]-x[i]);if(u>v){v=u;ix=i;}}
   if(ix<0)throw Error([r,j,lo,hi]);
   b[j]=v;put(l,j-1,lo,ix);put(j+1,h,ix,hi);
  }
  if(fast)put(r,x.length-1,r-1,x.length-2);
  else for(let j=r;j<x.length;j++)for(let i=r-1;i<j;i++)b[j]=Math.max(b[j],a[i]+G(x[j]-x[i]));
  a=b;
 }return a.at(-1);
}
let seed=5;const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/2**32);
for(let j=0;j<100;j++){
 const m=10+Math.floor(40*rnd()),x=[0];for(let i=1;i<m;i++)x.push(x.at(-1)+.01+rnd());
 for(let k=1;k<Math.min(m,10);k++)if(Math.abs(dp(x,k,true)-dp(x,k,false))>1e-12)throw Error([j,k]);
}
for(const h of [.01,.02,.1,1,3,10,25]){
 const F=Math.log((h/Math.E)/G(h));
 if(F<-1e-14||F>h*h/24+1e-13)throw Error([h,F]);
}

```
