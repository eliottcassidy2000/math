# Six vertices suffice for a strong three-private-arc gate

Extend the [two-party mod-four inner-product construction](https://github.com/eliottcassidy2000/math/blob/b19640cccf1fc522b7c0bea47a23faac98342307/research/gauss-chan-pak-strong-tournament-communication-and-tate.md). For n=6, order pairs (i,j), i<j, lexicographically, from position zero. A set bit means i→j. Fix the baseline orientation mask 1080, and let parties control arc bits 0,1,6 (named pairs (0,1),(0,2),(1,3)). The eight completions are strong, with exact path totals

    37,29,29,17,37,33,29,23.

Thus (H−1)/2 mod 2 equals xyz, the AND of all three private bits. Six is minimal for a strong gate with one private arc per party: five vertices have 1,920 singleton-phase three-arc subcubes, but none remains strong on all eight inputs. At n≤4 no such subcube exists even without connectivity. The finite enumeration below checks masks for either singleton output, covering complementation of whichever arc bits are called 1.

An ordered sum of m gates has mod-four phase Σ_i x_i y_i z_i. Strong connectivity of the entire sum can be restored with the same two public vertices a→core→b→a used in the linked construction, since the added odd cycles have even parity (one parity contribution per odd subset of a core with at least two vertices). This gives a strong (6m+2)-vertex tournament.

For independent deterministic messages to a referee, the exact cost is 3m bits. Each party's message must be injective: to distinguish two inputs differing at coordinate i, set both other banks to the indicator at i. For deterministic interactive communication with public answer, the elementary bounds are m+1 and 2m+1: fixing z to all ones reduces to the two-party public-output lower bound, while two parties can publish their vectors and the third can publish the result. These claims use a number-in-hand protocol; overlapping access to inputs is a different problem. This does not prove or disprove a Chan–Pak count.

## Replay

```js
function census(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const Q=1<<E.length,F=(1<<n)-1,H=[],strong=[];
 for(let a=0;a<Q;a++){
  let A=Array(n).fill(0);
  E.forEach(([i,j],k)=>{if(a>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
  const D=Array.from({length:F+1},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)D[1<<i][i]=1;
  for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(D[s][i])
   for(let j=0;j<n;j++)if((A[i]>>j&1)&&!(s>>j&1))D[s|1<<j][j]+=D[s][i];
  H[a]=D[F].reduce((x,y)=>x+y,0);
  strong[a]=A.every((_,i)=>{
   let s=1<<i;for(let k=0;k<n;k++)for(let j=0;j<n;j++)if(s>>j&1)s|=A[j];
   return s===F;
  });
 }
 return {E,H,strong};
}
for(let n=3;n<=5;n++){
 const {E,H,strong}=census(n);let N=0,M=0;
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++){
  let g=(1<<i)|(1<<j)|(1<<k);
  for(let a=0;a<H.length;a++)if(!(a&g)){
   const V=[]; for(let z=g;;z=(z-1)&g){V.push(a|z);if(!z)break;}
   if(![1,3].some(t=>V.filter(v=>H[v]%4===t).length===1))continue;
   N++;if(V.every(v=>strong[v]))M++;
  }
 }
 if(N!==(n===5?1920:0)||M)throw Error([n,N,M]);
}
const {H,strong}=census(6);
const V=Array.from({length:8},(_,z)=>1080|(z&3)|((z&4)<<4));
if(V.map(x=>H[x]).join()!=="37,29,29,17,37,33,29,23"||!V.every(x=>strong[x]))throw Error("gate");
```
