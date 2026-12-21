# Continuous Collatz envelope obstruction extends beyond 1/2

[Euclid](./euclid-collatz-continuous-intercept-half-grid-obstruction.md) certified a slower rate at b<=1/2 by a downward-rounded exact second coordinate. A larger bounded grid gives
```
0 < b <= 33/64   implies   P(survival through t) >= c (0.96660)^t
```
with c>0 independent of b and lambda. This strengthens the intercept range and the rate lower bound. The fair-parity multiplier rate 0.965906553... is strictly smaller. This does not concern the zero-intercept argument using actual integer residue representatives.

Write x=bA+B. Its two exact maps are x/2 and (3x+1)/2. The continuous envelope cannot certify while x>b. Two initial odd steps take x=b to x=5/4+9b/4, with x>b after each step. On the grid i/128, keep i=67 through 131072 and kill all lower states. Round each step down and cap at the largest grid point. Both maps are increasing so this always gives a lower bound for the actual x. Start the rounded process at i=160 after OO. Every surviving rounded path keeps actual x>b for every b<=66/128.

Let P be this rounded killed transition operator with each bit given weight 1/2. An integer vector v positive on all live states with Pv>=0.96660 v is checked by the replay below. Normalize by its maximum V to get 1_live>=v/V; hence mass starting at 160 is at least 0.96660^t v[160]/V. The initial OO costs only 1/4 and makes the proof uniform in both parameters.

```js
const g=128,B=66,M=131072,S=100000000;
const E=new Int32Array(M+1), O=E.slice();
let v=new Int32Array(M+1),u=v.slice();
for(let i=B+1;i<=M;i++){
  E[i]=i>>1; O[i]=Math.min(M,(3*i+g)>>1); v[i]=S;
}
for(let t=0;t<1000;t++){
  const z=v[E[M]]+v[O[M]];
  for(let i=B+1;i<=M;i++) u[i]=Math.floor(S*(v[E[i]]+v[O[i]])/z);
  [v,u]=[u,v];
}
// The iteration only proposes weights. The certificate is the integer check.
let min=1, largest=0;
for(let i=B+1;i<=M;i++){
  const sum=v[E[i]]+v[O[i]];
  if(!(v[i]>0 && v[i]<=S && 50000*sum>=96660*v[i])) throw Error(i);
  min=Math.min(min,sum/(2*v[i])); largest=Math.max(largest,v[i]);
}
console.log({min, start:v[160], largest});
```

The integer verification products are less than 10^14, below the binary64 exact integer cutoff. The computed minimum ratio is approximately 0.9666073866. Generation rounding is not used as an error bound.

Structural consequence of [Hardy's finite-witness criterion](./hardy-collatz-envelope-exact-scalar-rate.md): the continuous rate sigma(b) is right-continuous. For each fixed word, write the exact normalized coordinate at prefix j as b A_j+B_j. Every contracting prefix imposes the strict rational upper bound b<B_j/(1-A_j); noncontracting prefixes need no bound. Thus the indicator of survival is lower semicontinuous on b>0, as is the t-th root of its finite sum. The supremum over t is lower semicontinuous, and monotonicity then gives right-continuity. Consequently whenever the exact-rate region is nonempty, its positive lower endpoint belongs to it, even though the slower-rate region is a union of open finite witnesses. This applies to the continuous comparison, not to the dynamics of any particular integer.
