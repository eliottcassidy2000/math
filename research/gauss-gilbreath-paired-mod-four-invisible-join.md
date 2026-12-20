# Two mod-four lifts do not improve the weight-three join decision

[Littlewood's one-digit read](https://github.com/eliottcassidy2000/math/blob/9f907f60ad74f6df46743582f64f2694c2d8014b/research/littlewood-gilbreath-fence-mixed-precision-hidden-join.md) asked whether lifting both primes 61 and 71 to mod 4 would ever change the best guess. **No:** with both lifts and every other prime parity, the largest likelihood ratio favoring the rarer join is exactly
```
347649344128344413829 / 345750696364183072157 < 1.005492.
```
It never reaches 2, the prior odds against that join. The optimal classifier always guesses the more frequent join and succeeds with probability 2/3. Even for *equal* priors, the second lift gives no further classification gain: the joint total variation is exactly **15156341/8589934592**, equal to that with just the 61 lift and all other parities. This equality concerns total variation, not equality of posterior values at every observation.

## Conditional reduction

The [high-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) and [exact parity law](https://github.com/eliottcassidy2000/math/blob/497a563c8ed842922038c1dd26046ac8a3cfab60/research/gauss-gilbreath-optimal-fence-parity-fourier-law.md) identify the independent weight-ten choice from the 17 parity. Subtract those now-known high edits and the first weight-three alternative. The other alternative translates the remaining two-edit counts by (−1,+1) on (61,71). No other coordinate changes. The variable low registers are the six-bit chart with 71 restored; use mod 4 at 61 and 71, and mod 2 at 37,41,47,53,67. Every other observed bit becomes deterministic. Thus one compares the low law with its exact translate. Conditioning on the independent weight-ten flag does not change either likelihood ratio or total variation.

For each of the 512 characters, weight every edge by its character at the two-prime edit mask. The characteristic value is a product of signed/complex Kirchhoff cofactors from the five two-edit components. Integral inverse Fourier transform gives the exact low counts. The grouped absolute differences before and after dropping the last (71) lift agree; therefore every coarse cell's two fine differences have the same weak sign. This certifies the equal-prior claim without rounding. [Hadamard's integer-count bracket](https://github.com/eliottcassidy2000/math/blob/5d6a6f047cbbbebb714a4f5fbc00cdce5b0d7049/research/hadamard-gilbreath-weight-three-readout-bayes-bracket.md) shows why that conclusion cannot be transferred to full integer counts. Everything here concerns CRT fence repairs, not consecutive-prime runs.

Append to the [61-fence replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md):
```js

const I=[37,41,47,53,67,61,71],dims=[2,2,2,2,2,4,4],N=512;
const powers=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]];
const neg=([a,b])=>[-a,-b];
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const zero=([a,b])=>a===0n&&b===0n;
function div([a,b],[c,d]){let t=c*c+d*d,x=a*c+b*d,y=b*c-a*d;if(x%t||y%t)throw Error("div");return [x/t,y/t]}
function det(a){let b=[1n,0n],s=1n;for(let k=0;k<a.length-1;k++){let j=a.findIndex((r,i)=>i>=k&&!zero(r[k]));if(j<0)return [0n,0n];if(j!==k){[a[k],a[j]]=[a[j],a[k]];s=-s}let v=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=div(sub(mul(a[i][j],v),mul(a[i][k],a[k][j])),b);b=v;}return a.at(-1).at(-1).map(v=>v*s)}
function coords(a){return dims.map(d=>{let c=a%d;a=(a-c)/d;return c})}
function cof(g,k){const [n,E]=g;const L=Array.from({length:n-1},()=>Array.from({length:n-1},()=>[0n,0n]));for(const [a,b,v] of E){const x=powers[k.reduce((t,s,j)=>t+s*v[j]*4/dims[j],0)%4];if(a)L[a-1][a-1]=add(L[a-1][a-1],x);if(b)L[b-1][b-1]=add(L[b-1][b-1],x);if(a&&b){L[a-1][b-1]=sub(L[a-1][b-1],x);L[b-1][a-1]=sub(L[b-1][a-1],x);}}return det(L)}
const K=Array.from({length:N},(_,i)=>coords(i)),bits=I.map(p=>1<<P.indexOf(p));
const low=components(2).filter(V=>V.length>1).map(V=>{
 const E=[];for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)
 if(D[V[a]][V[b]]===2)E.push([a,b,I.map(p=>+(A[V[a]][P.indexOf(p)]!==A[V[b]][P.indexOf(p)]))]);
 return [V.length,E];
});
const F=K.map(k=>low.reduce((a,g)=>zero(a)?a:mul(a,cof(g,k)),[1n,0n]));
const Q=K.map(x=>{let y=F.reduce((s,v,i)=>add(s,mul(v,powers[(4-K[i].reduce((t,h,j)=>t+h*x[j]*4/dims[j],0)%4)%4])),[0n,0n]);if(y[1]||y[0]%512n)throw Error("DFT");return y[0]/512n});
const idx=K.map(x=>x[0]+2*x[1]+4*x[2]+8*x[3]+16*x[4]+32*((x[5]+1)%4)+128*((x[6]+3)%4));
let tv=0n,worst=[0n,1n],pools=new Map;
for(let i=0;i<N;i++){
 const a=Q[i],b=Q[idx[i]], diff=a-b, key=i%256;
 if(a>2n*b)throw Error("threshold");
 tv+=diff<0n?-diff:diff;pools.set(key,(pools.get(key)??0n)+diff);
 if(a*worst[1]>b*worst[0])worst=[a,b];
}
const marginal=Array.from(pools.values()).reduce((s,v)=>s+(v<0n?-v:v),0n);
if(tv!==marginal||tv*8589934592n!==2n*F[0][0]*15156341n
 ||worst[0]*345750696364183072157n!==worst[1]*347649344128344413829n)throw Error("certificate");

```
