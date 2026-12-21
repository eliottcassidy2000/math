# The log-rotation grid pushes the continuous Collatz obstruction to 7/8

For every continuous intercept **0<b≤7/8**, and every λ>0, the marked Collatz affine envelope has surviving fair-parity mass **Ω(0.965915^t)**. This is strictly slower decay than the pure multiplier rate ρ*. It extends the lower threshold from [845/1024](https://github.com/eliottcassidy2000/math/blob/f6a314b942c78df57dc528a8a90b234bd05a9e0d/research/hadamard-collatz-continuous-obstruction-through-845-over-1024.md). With the [101/100 upper certificate](https://github.com/eliottcassidy2000/math/blob/1fa4f07b9be7e8bd3cfc5a8fc2f651da88d39c9a/research/lagrange-collatz-continuous-intercept-101-over-100.md) and the [open slower-rate set](https://github.com/eliottcassidy2000/math/blob/73068640da8c42afb744b78873225bd263fefe76/research/gauss-collatz-continuous-intercept-obstruction-thirty-three-sixty-fourths.md), this gives **7/8 < bcrit ≤ 101/100**. It is a statement about the continuous tail envelope, not positive-integer descent.

## An exact marked rotation at high height

The earlier [octave grid](https://github.com/eliottcassidy2000/math/blob/b44a4cacb6afa199dfa5327f1a23fd5da0b2daa8/research/cauchy-collatz-continuous-intercept-thirteen-sixteenths-dyadic-obstruction.md) subdivided each octave arithmetically. Here, instead, use **665 geometrically spaced marks per octave**, since 389/665 lies just below log₂(3/2). Make the mantissas dyadic rationals with a common denominator 2^41. The grid is a finite stack of octave copies, all of whose points are exact rationals once these integer mantissas have been chosen.

Except at the cap, the high register advances exactly **−665** on an even step and **+389** on an odd step. The latter is stronger than approximating 3/2: at each mantissa i the pure multiplier lies between marks i+389 and i+390. The smallest gap to the next mark, in the comparison after clearing 2 from 3/2, is over 2^41/512. Thus above the octave starting at 512 even the affine +1/2 fails to reach that next mark. The low marks are not forced onto the rotation: the replay uses the true affine odd update there and retains the additional increases. The near-rational rotation mirrors the [Beatty first-crossing ledger](https://github.com/eliottcassidy2000/math/blob/cd00f21afb7d9c71a22d9280e269f9eee81297f3/research/collatz-first-coefficient-crossing-exact-beatty-maximal-correction.md), while the [marked Bott pullbacks](https://github.com/eliottcassidy2000/math/blob/458e6f92bb5ba8eb249b267c131f9848400d3b21/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) motivate keeping the named phase and not just the multiplier. The [operator-ring solution](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) distinguishes the actual word from this finite word count.

## Exact lower bound

Freeze b0=7/8 and work with x=b0 A+B. If x>b0 at every prefix then A+B/b>1 for every b≤b0, since B≥0. Round the actual updates x/2 and (3x+1)/2 downward to the grid, cap high values, and send values without a live lower mark to the dead state. Each positive grid route stays above b0, and by monotonicity the true coordinate dominates the grid route. The first odd step from b0 reaches a live grid point.

There are **41,358** live states. With dead state weight zero, an integer vector verifies
```
100000 (w_even + w_odd) ≥ 193183 w
```
at every live state, including the starting grid state's weight 15,799,778. The smallest slack is 6,879,690. Iteration gives at least a constant times (193183/100000)^t live words, and the odd start only affects the constant. The comparison to ρ* is also exact: at q=49/100, the multipliers' powers are strictly below 0.712026 and 1.219790, certified by raising both bounds to the hundredth power. Thus ρ*≤ρ(49/100)<0.965908<0.965915. The floating iteration proposes a weight vector only; every accepted inequality and every transition is checked with integers.

```js
const S=2n**41n,Q=665,J=62,p=389,cut=7n*S/8n;
const M=Array.from({length:Q},(_,i)=>BigInt(Math.floor(Number(S)*2**(i/Q))));
function step(i){return M[i%Q]<<BigInt(Math.floor(i/Q));}
for(let i=0;i<Q;i++)if(3n*M[i]<2n*step(i+p)||2n*step(i+p+1)-3n*M[i]<=S/512n)throw Error('log clock '+i);
const X=[];
for(let j=-1;j<J;j++)for(const y of M){const z=j<0?y>>1n:y<<BigInt(j);if(z>cut)X.push(z);}
if(X.some((x,i)=>i>0&&x<=X[i-1]))throw Error('unordered grid');
const n=X.length,floor=y=>{let a=0,b=n;while(a<b){let t=(a+b)>>1;if(X[t]<=y)a=t+1;else b=t;}return a-1;};
const E=Int32Array.from(X,x=>floor(x>>1n)),O=Int32Array.from(X,x=>floor((3n*x+S)>>1n));
const start=floor((3n*cut+S)>>1n);
let v=Float64Array.from(X,x=>(Number(x)/Number(X.at(-1)))**.488),w=new Float64Array(n);
for(let j=0;j<9500;j++){let hi=0;for(let i=0;i<n;i++){const t=(E[i]<0?0:v[E[i]])+v[O[i]];w[i]=t;if(t>hi)hi=t;}
for(let i=0;i<n;i++)w[i]/=hi;const V=v;v=w;w=V;}
const z=Array.from(v,x=>BigInt(Math.floor(x*1e15)));
let slack=null;
for(let i=0;i<n;i++){
 if(z[i]<=0n)throw Error('zero weight '+i);
 const r=100000n*((E[i]<0?0n:z[E[i]])+z[O[i]])-193183n*z[i];
 if(r<0n)throw Error('integer witness '+i);
 if(slack===null||r<slack)slack=r;
}
if(n!==41358||start<0||712026n**100n*2n**49n<=1000000n**100n||
 1219790n**100n*2n**49n<=1000000n**100n*3n**49n)throw Error('rate or census');
const out={n,start,weight:String(z[start]),slack:String(slack)};

console.log(out);
```
