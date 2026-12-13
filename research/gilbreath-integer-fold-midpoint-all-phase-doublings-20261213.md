# A single marked midpoint counts every integer phase doubling

Use the [fold-return bound](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0) and [width-four midpoint test](https://github.com/eliottcassidy2000/math/commit/3076839bbc54550a2a33ffe79464d65dc0e73bf1). The related [binary clock theorem](https://github.com/eliottcassidy2000/math/commit/27122652d0329f3eefaabfe135035b8915b92f1f) does not apply to hot columns. This note gives an exact algorithm for the genuine integer regime and any prescribed periodic driver.

Let y_0,...,y_(P−1) belong to [0,H]∩Z, and F be the return map on [0,H] obtained by applying x↦|x−y_t| in order. Find the first integer l with F(l)≤l by binary search, since F−id is nonincreasing. If F(l)=l take c=l; otherwise take c=l−1/2. The latter formula holds because all fold breakpoints are integral, so on [l−1,l] the slope is −1 (the only possible crossing slope) and its intercept is integral. Thus c is a continuous fixed point even when no integer fixed point exists.

Follow this one center through the period to obtain c_t. Set
```
R = min( c, H−c, min_(0≤t<P) |c_t−y_t| ).
```
If the center itinerary uses an even number of strict reflections (c_t<y_t), or R=0, there is no two-cycle. Otherwise **every two-cycle, and only those**, is the pair (c−s,c+s) with s>0, s≤R and c±s integers. In particular their number is floor(c+R)−floor(c), and the procedure takes O(P log(H+2)) arithmetic operations. No scan over all initial heights or reflection words is required.

Proof: the endpoint distance of a swapped pair must be preserved at every fold, so at no tick may a cusp lie strictly between the two endpoints. The full segment is then carried isometrically, with center following a fixed-point orbit and the swap requiring odd reflection parity. Moreover F−id crosses zero strictly at the center of a swap, making that center the unique fixed point globally. This explains why choosing the first integral crossing cannot miss a different candidate. Conversely |c_t−y_t|≥s makes every fold affine on the proposed segment with exactly that reflection parity; endpoints exactly on a cusp are allowed. The segment stays within [0,H] because every fold maps that interval to itself. Hence the radius formula is necessary and sufficient. Every periodic orbit of the return has length at most two: a nonexpanding bijection on a finite orbit preserves all distances, and a real-line finite isometry is the identity or a reflection. For a driver of least period P, a swap is exactly a genuine doubling at the next column.

Replay: 30,000 integer drivers of lengths up to 24 and caps up to 400, checking the computed number against all initial heights.

```js
function calc(H,w){
 const F=x=>w.reduce((x,y)=>Math.abs(x-y),x);
 let l=0,h=H;
 while(l<h){const m=(l+h)>>1;if(F(m)<=m)h=m;else l=m+1;}
 const c=F(l)===l?l:l-0.5;
 let x=c,rad=Math.min(c,H-c),minus=0;
 for(const y of w){rad=Math.min(rad,Math.abs(x-y));minus^=+(x<y);x=Math.abs(x-y);}
 if(x!==c)throw Error('center');
 return minus?Math.max(0,Math.floor(c+rad)-Math.floor(c)):0;
}
let state=911,checks=0;
function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>12)%n;}
for(let a=0;a<30000;a++){
 const H=1+rnd(400),w=Array.from({length:1+rnd(24)},()=>rnd(H+1));
 const F=x=>w.reduce((x,y)=>Math.abs(x-y),x);
 let n=0;for(let x=0;x<=H;x++){const y=F(x);if(y>x&&F(y)===x)n++;}
 if(calc(H,w)!==n)throw Error([H,w,n,calc(H,w)]);checks++;
}
console.log(checks);
```
