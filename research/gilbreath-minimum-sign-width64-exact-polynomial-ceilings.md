# Rank-stratified degree ceiling at width 64 for minimum-sign frozen probes

Extend the [quadratic and cubic classification](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md) to exact maximum order at width 64. The board has 16 four-source blocks, with minimum sign price conditional on each single-edit rank. Rank refers here to the number of surviving singleton edit directions.

| single rank | maximum order of the frozen probe polynomial at z=1 | number of rows attaining that order |
|---|---:|---:|
| 0 | 6 | 2 |
| 2 | 4 | 16,624 |
| 4 | 5 | 684 |
| 6 | 6 | 4 |
| 8 | 6 | 2 |
| 10 | 5 | 920 |
| 12 | 4 | 42,368 |
| 14 | 3 | 59,392 |
| 16 | 7 | 2 |

Every odd rank has maximum order 2. Order v means cancellation through probe degree v−1. In particular rank 12 fails to cancel a quartic despite being able to cancel a cubic, while ranks 6 and 8 can cancel a quintic. Full rank has exactly two top-order rows, the two signs of the Prouhet stencil. These are finite statements at width 64; no all-width higher-degree optimum is asserted.

**Method.** Divide the probe polynomial by (1−z)^2 as in the linked source. Each zero block at index t contributes ±(1+z)z^(4t) to the quotient; each positive block contributes ±(1−z)z^(4t). Consecutive pairs have fourteen options at the given minimum sign price. Split eight pairs into two independent groups of four. For each group record the first m Taylor coefficients at 1, and the rank; match opposite coefficient keys and add ranks. Thus each side enumerates 14^4=38,416 half-rows rather than scanning 14^8 full rows. A matched record of m coefficients means order at least m+2. Integer binomial coefficients are bounded exactly in the replay below.

```js
const options=[
 [1,1,0,0],[1,-1,0,0],[-1,1,0,0],[-1,-1,0,0],
 [0,1,1,0],[0,-1,1,0],[0,1,-1,0],[0,-1,-1,0],
 [1,0,0,1],[-1,0,0,1],[1,0,0,-1],[-1,0,0,-1],
 [0,0,1,-1],[0,0,-1,1]];
const D=6;
function C(x,j){let z=1;for(let i=0;i<j;i++)z=z*(x-i)/(i+1);return z}
function half(j0){
 const out=[];
 const B=Array.from({length:4},(_,j)=>options.map(v=>{
  const b=Array(D).fill(0);
  for(let t=0;t<2;t++)for(let m=0;m<D;m++){
   const i=8*(j0+j)+4*t;
   b[m]+=v[t]*(C(i,m)+C(i+1,m))+v[t+2]*(C(i,m)-C(i+1,m));
  }
  return [b,Number(!!v[2])+Number(!!v[3])];
 }));
 function rec(j,b,r){
  if(j===4){out.push([b,r]);return}
  for(const [v,c] of B[j])rec(j+1,b.map((x,t)=>x+v[t]),r+c);
 }
 rec(0,Array(D).fill(0),0);return out;
}
const A=half(0),B=half(4),best={}, rows={};
for(let m=0;m<=D;m++){
 const L=new Map();const counts=Array(17).fill(0);
 for(const [v,r] of A){
  const key=v.slice(0,m).join(",");
  if(!L.has(key))L.set(key,Array(9).fill(0));
  L.get(key)[r]++;
 }
 for(const [v,r] of B){
  const q=L.get(v.slice(0,m).map(x=>-x).join(","));
  if(q)q.forEach((n,s)=>counts[r+s]+=n);
 }
 if(m===0&&counts.reduce((a,b)=>a+b,0)!==14**8)throw Error("total");
 for(let r=0;r<=16;r++)if(counts[r]){best[r]=m+2;rows[r]=counts[r]}
 if(m===D&&counts.some(Boolean))throw Error("unexpected order ≥8");
}
console.log(best,rows);
```

This enumerates frozen polynomial probes, not which sign chambers or edits the primes realize.
