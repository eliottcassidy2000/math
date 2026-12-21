# A dyadic-octave certificate pushes the continuous Collatz obstruction to 13/16

For every continuous intercept 0<b≤13/16 and every λ>0, the marked affine envelope has surviving fair-parity mass **Ω((48301/50000)^t)**. This is a rate of **0.96602**, strictly slower than the multiplicative exponent ρ*=0.965906553…. It moves the lower endpoint of the continuous threshold beyond 3/4. It does not contradict the [integer-cylinder estimate](https://github.com/eliottcassidy2000/math/blob/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5/research/heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md) with no intercept, and gives no assertion about the orbit of an individual integer.

Write the shortcut affine coefficients as A,B. Freeze b0=13/16 and use the exact coordinate x=b0 A+B of each tail. This coordinate follows x/2 and (3x+1)/2. If x>b0 then A+B/b0>1, and since B≥0, also A+B/b>1 for every b≤b0. Hence the same surviving words work simultaneously throughout the asserted intercept range and for every λ, independently of the first envelope coordinate.

## A logarithmic grid, exact downward transitions

Use x=i/1024 near the threshold, and in the high octave [2^j,2^(j+1)) use exactly 1,024 grid points with mesh 2^j/1024, for j=0,…,40. Keep only values strictly above b0. Saturate high outputs at the last grid point and round every other transition downward. The automaton has **42,175 states**. A smaller, 10,295-state comparison grid already reaches 25/32 at rate 0.96594, improving on the intercept of Shannon's [25,088-state certificate at 3/4](https://github.com/eliottcassidy2000/math/blob/389b91d7755af918cf4eb58b7a58f3d86be9070d/research/shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md). The labels and transition comparisons are exact integers below 2^53. A transition below the first grid point goes to the dead state. By monotonicity of both maps the real coordinate dominates this grid state at every surviving prefix.

Let C be the two-edge transition operator, with one edge for each parity (both count if they have the same image). With the dead state given weight zero, the integer vector in the replay has all positive live entries and satisfies
```
25000 (w_even+w_odd) ≥ 48301 w
```
at every live state, with minimum slack **4,104,264** for the deterministic vector generated below. A first odd step from the true initial point b0 reaches a live rounded state with weight 14,543,869. Iterating the inequality on the integer vector gives at least a constant times (48301/25000)^k surviving grid words of length k. Divide by 2^k and absorb the initial odd step. To check the rate separation without a decimal approximation to ρ*, use ρ*≤ρ(1/2) and ρ(1/2)^2=(2+√3)/4; the replay squares the corresponding rational inequality to verify ρ(1/2)<48301/50000.

Only the integer comparisons are needed to validate the vector. Floating iteration proposes its entries and cannot cause a false pass. The construction exploits both the [renewable original affine coordinate](https://github.com/eliottcassidy2000/math/blob/24a369f3e77a6559f9d87a467c4d8c34e4854dba/research/riemann-collatz-small-intercept-continuous-envelope-obstruction.md) and the [operator-ring expansion](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md). The [Beatty first-hit boundary](https://github.com/eliottcassidy2000/math/blob/cd00f21afb7d9c71a22d9280e269f9eee81297f3/research/collatz-first-coefficient-crossing-exact-beatty-maximal-correction.md) distinguishes preserving all prefixes from a final-height count, and [CRT/Bott marked pullbacks](https://github.com/eliottcassidy2000/math/blob/458e6f92bb5ba8eb249b267c131f9848400d3b21/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) motivate keeping the scale register rather than pooling all high states. The [finite-witness/open-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/73068640da8c42afb744b78873225bd263fefe76/research/gauss-collatz-continuous-intercept-obstruction-thirty-three-sixty-fourths.md) therefore puts the critical intercept strictly above 13/16.

```js
function grid(B,D,J,rounds){
 const X=[];for(let i=B+1;i<D;i++)X.push(i);
 for(let j=0;j<J;j++){const d=2**j;for(let i=D;i<2*D;i++)if(i*d>B)X.push(i*d);}
 if(3*X.at(-1)+D>Number.MAX_SAFE_INTEGER)throw Error('integer range');
 const n=X.length, floor=y=>{let a=0,b=n;while(a<b){let m=(a+b)>>1;if(X[m]<=y)a=m+1;else b=m;}return a-1;};
 const e=Int32Array.from(X,x=>floor(Math.floor(x/2))),o=Int32Array.from(X,x=>floor(Math.floor((3*x+D)/2)));const start=floor(Math.floor((3*B+D)/2));
 let v=new Float64Array(n).fill(1),w=new Float64Array(n),rate=1;
 for(let j=0;j<rounds;j++){
  let hi=0;
  for(let i=0;i<n;i++){let z=(e[i]<0?0:v[e[i]])+v[o[i]];w[i]=z;if(z>hi)hi=z;}
  for(let i=0;i<n;i++)v[i]=w[i]/hi;rate=hi;
 }
 let low=Infinity,min=1;for(let i=0;i<n;i++){
   let z=(e[i]<0?0:v[e[i]])+v[o[i]];if(v[i]>0)low=Math.min(low,z/v[i]);min=Math.min(min,v[i]);
 }
 return {B,D,J,n,low,rate,min,v0:v[start],start,e,o,v};
}
for(const [B,D,J,rounds,a,count] of [
 [200,256,40,3500,48297n,10295],[832,1024,41,4500,48301n,42175],
]){
 const d=grid(B,D,J,rounds), w=Array.from(d.v,x=>BigInt(Math.floor(x*1e12)));
 let slack=null;
 for(let j=0;j<w.length;j++){
  const gap=25000n*((d.e[j]<0?0n:w[d.e[j]])+w[d.o[j]])-a*w[j];
  if(w[j]<=0n||gap<0n)throw Error('integer witness '+j);
  if(slack===null||gap<slack)slack=gap;
 }
 const b=50000n,u=4n*a*a-2n*b*b;
 if(u<=0n||u*u<=3n*b**4n)throw Error('rate');
 if(w.length!==count||w[d.start]<=0n)throw Error('grid census');
 console.log({threshold:B/D,states:w.length,weight:String(w[d.start]),slack:String(slack)});
}
```
