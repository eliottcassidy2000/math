# The exact quintic Gilbreath forcing threshold is 25

For 25 increasing samples of a real polynomial of degree at most five at successive integers, some consecutive seven samples have a zero or a repeated absolute difference, starting with the six gaps. In contrast, a monotone 24-site quintic below passes all 346,104 seven-subsets. The [independent root budget](https://github.com/eliottcassidy2000/math/blob/209f1e402f2c6c10759a8da9bef3f1d80e948f56/research/nemenyi-gilbreath-quartic-exact-fourteen-site-threshold.md) would give 27. Its failure to be sharp is explained by two extra marks: interlacing and the centroid of the roots.

## Root locations rule out 25 survivors

There are 19 consecutive seven-site windows, indexed 0 through 18. A strict sign change between indices i and i+1 of signed difference row r spoils the starts i−(5−r),…,i, clipped to [0,18]. A zero in a window not already spoiled gives the conclusion, so integer roots need not be counted as spoiled starts. To cover all 19 starts the cubic, quadratic, and linear rows at orders 2,3,4 must have respectively three, two, and one strict crossings. Missing even the smallest of these loses two from the available 20 marks. If two successive roots of the same row lie in adjacent unit intervals, their windows overlap by at least two before clipping, which also loses at least two from the total budget. So each such root pair is separated by more than one real unit.

For real roots u<v of a polynomial P that are consecutive and satisfy v−u>1, ΔP has a root strictly between u and v−1. Indeed ΔP(u)=P(u+1) and ΔP(v−1)=−P(v−1) have opposite signs. Applied to the three roots of Δ²f and the two roots of Δ³f, this forces crossing indices a,b,c in order 2, d,e in order 3, and f₀ in order 4 to satisfy
```
a ≤ d < b ≤ e < c,    d ≤ f₀ < e.
```
A second exact constraint comes from the coefficients. If the three cubic roots are α,β,γ then the linear root after two forward differences is (α+β+γ)/3−1, by expanding Δ² of the cubic polynomial. Because each root lies in its own open unit interval, the linear root interval must meet ((a+b+c)/3−1,(a+b+c)/3). None of the 14 covering ledgers surviving the interlacing test meets that interval.

The entire finite covering check is below; its output is (420,14,0). Each bit is one consecutive start, not a polynomial coefficient.
```js
const W=19,full=(1<<W)-1;
const masks=(r)=>Array.from({length:24-r},(_,i)=>{
  let z=0;for(let k=Math.max(0,i-(5-r));k<=Math.min(W-1,i);k++)z|=1<<k;
  return z;
});
const A=masks(2),B=masks(3),C=masks(4);
let cover=0,interlaced=0,centroid=0;
for(let a=0;a<A.length;a++)for(let b=a+1;b<A.length;b++)for(let c=b+1;c<A.length;c++)
for(let d=0;d<B.length;d++)for(let e=d+1;e<B.length;e++)for(let f=0;f<C.length;f++){
  if((A[a]|A[b]|A[c]|B[d]|B[e]|C[f])!==full)continue;cover++;
  if(!(a<=d&&d<b&&b<=e&&e<c&&d<=f&&f<e))continue;interlaced++;
  if(3*(f+1)<=a+b+c-3||3*f>=a+b+c)continue;centroid++;
}
if(cover!==420||interlaced!==14||centroid!==0)throw Error("ledger");
```

## 24-site certificate

Use y₀=0, y₁=151978134, with second differences
```
100003 i³ -3151147 i² + 28562597 i -68378295,     0≤i≤21.
```
The signs cross in intervals starting at (3,10,17), (6,13), and (9) at orders 2,3,4. The named 24-site run has an exact replay against every seven-subset, not just consecutive windows:
```js
const z=[0,151978134];
for(let i=0;i<22;i++)z.push(2*z.at(-1)-z.at(-2)+100003*i**3+(-3151147)*i*i+28562597*i+(-68378295));
if(z.some((x,i)=>i&&x<=z[i-1]))throw Error("order");
let checked=0;
function visit(a,j){
  if(a.length===7){
    let q=a.slice(1).map((x,i)=>x-a[i]),v=[...q];
    while(q.length>1){q=q.slice(1).map((x,i)=>Math.abs(x-q[i]));v.push(...q);}
    if(v.includes(0)||new Set(v).size!==21)throw Error("board");
    checked++;return;
  }
  for(let k=j;k<=z.length-7+a.length;k++)visit([...a,z[k]],k+1);
}
visit([],0);
if(checked!==346104)throw Error("count");
```

This gives the exact forcing ladder (4,7,14,25) through degree five. It is an integer polynomial-board result, not a claim that the 24 sites occur as consecutive primes or a result about the leading ones in Gilbreath's conjecture.
