# Cubic perturbation is both sufficient and necessary locally for the 41-site sextic

[Littlewood's sextic](https://github.com/eliottcassidy2000/math/blob/e83249a01405776560371fe2dc19c08ce4d33349/research/littlewood-gilbreath-sextic-exact-consecutive-threshold-42.md) passes all consecutive eight-site tests. [Hardy](https://github.com/eliottcassidy2000/math/blob/cef8aa22e7d8ef238b5d8f4ed75e25c32af221d2/research/hardy-gilbreath-sextic-all-subsets-exact-threshold-42.md) already closed the all-subset threshold with a different perturbation. Here the perturbation is restricted to be of low degree, and the minimum such degree in a neighborhood of the original polynomial is **three**.

## A local quadratic obstruction

At the index set (8,14,18,20,24,30,32,38) all board entries are positive, hence all signs are constant in a neighborhood of the coefficients. The baseline has a repeated 17546372 (orders five and three) and a repeated 8628420 (orders seven and three). In each pair the difference of the two entries, as a linear form on the eight original values in that sign chamber, is
```
(1,-3,2,2,-4,2,1,-1).
```
Its moments at orders 0,1,2,3 on the listed indices are (0,0,0,−3456). Thus *every sufficiently small quadratic perturbation* leaves both equalities unchanged, while cubic perturbation can remove them. This statement does not rule out a quadratic perturbation that leaves the chamber.

## A sufficient explicit cubic

Put g(i)=(i−20)^3−300(i−20), the scaled third Chebyshev polynomial on the full 0–40 index interval. Then |g|≤2000. The repaired integer witness is 384001 f(i)+g(i). Indeed the perturbation to a board value at order j is bounded by 2000·2^j, by induction using the absolute-value Lipschitz inequality. Any distinct pair of locations has j,k≤7 and cannot both have order seven; the sum of their two errors is therefore at most 384000. Every baseline board that already passes must still pass. The same estimate keeps the strictly increasing top data.

Exhaustive enumeration of the **unperturbed** witness finds just 624 bad boards among 95,548,245, with minimum index span 12. All 624 pass after the explicit cubic repair, computed separately with exact BigInts. This proves the claimed degree threshold in the local sense and produces another all-subset witness. It is not a prime-run or actual-prime adjacency claim.

The [quintic census](https://github.com/eliottcassidy2000/math/blob/b909b3756aebd11842841dd6c108c4840a23adf1/research/nemenyi-gilbreath-quintic-twenty-five-site-threshold.md) motivates testing nonconsecutive addresses; the [moment-chart barrier](https://github.com/eliottcassidy2000/math/blob/33c429dd56b790d6b2017c40a2fb51e8338668e8/research/weil-gilbreath-moment-chart-density-barrier-all-depths.md) motivates checking the exact surviving moment within one sign chamber. The [marked grid-lock argument](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md) motivates separating the protected bulk from the exceptional addresses.

## Replay

The hash table only accelerates equality at baseline; stored values and stamps are exact (all baseline values are nonnegative below 2^32, and no stamp wraps). The repaired values are tested separately with BigInts.

```js
const y=[0,10000000];
for(let i=0;i<39;i++)y.push(2*y.at(-1)-y.at(-2)+100*i**4-7606*i**3+195013*i**2-1913326*i+5277059);
const g=i=>(i-20)**3-300*(i-20),M=384001n;
const z=y.map((v,i)=>M*BigInt(v)+BigInt(g(i)));
function pass(A){
 let a=A.slice(1).map((v,i)=>z[v]-z[A[i]]);
 const S=new Set();
 while(a.length){
  for(const x of a){if(x<=0n||S.has(x))return false;S.add(x);}
  a=a.slice(1).map((v,i)=>v>a[i]?v-a[i]:a[i]-v);
 }
 return true;
}
const f=(function test(y,stop=Infinity){
 const A=new Int32Array(8),X=new Int32Array(7);for(let i=0;i<8;i++)A[i]=i;
 let n=0,B=[];const stamps=new Uint32Array(64),values=new Uint32Array(64);let min=Infinity;
 do{
  n++;for(let i=0;i<7;i++)X[i]=y[A[i+1]]-y[A[i]];
  let fail=false;
  for(let w=7;w&&!fail;w--){
    for(let i=0;i<w;i++){const v=X[i];if(v<=0){fail=true;break;}let h=Math.imul(v^(v>>>13),-1640531527)>>>26;while(stamps[h]===n&&values[h]!==v)h=(h+1)&63;if(stamps[h]===n){fail=true;break;}stamps[h]=n;values[h]=v;}
    for(let i=0;i<w-1;i++)X[i]=Math.abs(X[i+1]-X[i]);
  }
  if(fail){B.push(Array.from(A));min=Math.min(min,A[7]-A[0]);if(B.length>=stop)break;}
  let k=7;while(k>=0&&A[k]===y.length-8+k)k--;if(k<0)break;
  A[k]++;for(let j=k+1;j<8;j++)A[j]=A[j-1]+1;
 }while(true);
 return {n,B,min};
 })(y);
if(f.n!==95548245||f.B.length!==624||f.min!==12||!f.B.every(pass)||z[40]!==237639061860112n)throw Error("replay");
console.log({boards:f.n,baselineFailures:f.B.length,unrepaired:0});
```
