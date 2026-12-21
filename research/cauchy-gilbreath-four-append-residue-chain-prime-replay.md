# Four arbitrary appends: residue-chain reserve on 14,337 prime edges

Apply the [phase-sensitive residue-chain mass bound](https://github.com/eliottcassidy2000/math/blob/9e5e62022ffe2a6b2cadd67937061cd61edb5202/research/cauchy-gilbreath-pascal-lift-residue-chain-mass.md) to every actual edge at append indices 2048 through 16384, counted from prime 3. Let G at each edge be the larger of 12 and its largest driver, and consider **all ordered lists of four hypothetical half-gaps in [0,G]**. All four appends are safe on every tested actual prefix. This is stronger than a check only along the actual next four gaps, but is still finite and does not recharge the reserve after the four steps.

Using the count-only [polynomial Pascal reserve](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md) with the same entry index and G, the largest inspected depth count is 800. Keeping actual residue chains reduces the worst depth count to **378**. It reduces the count on **all 14,337** edges; the minimum, median, and maximum savings are 39, 97, and 448. On the largest-saving edge, ending at 156007 with G=43, the moving cut endpoints change from (6,85,267,447,800) to (6,85,171,261,352). These are the endpoints found by the two algorithms, not optimal read budgets for all possible certificates.

At each stage j, the old and current edges are binary beyond the common entry b. Compute a guaranteed number of ones of the current stage on [b,L), using the old parity data through L−j. Once the guaranteed number reaches G−1, a new append of height at most G must cool by L: each old one reduces any height above one by one. That gives the common entry for the next stage. Stage zero uses the exact old mass; dyadic stages one and two use exact unconstrained binary-lift mass; stage three uses the inexpensive residue-chain bound. Binary entry of the original edge is checked by row 146, whose binarity propagates to deeper rows. The replay uses no modeled prime gaps after the starting edge.

```js
const check=()=>{
const Q=1<<14,W=1600,N=250000,b=new Uint8Array(N),P=[];for(let i=2;i*i<N;i++)if(!b[i])for(let j=i*i;j<N;j+=i)b[j]=1;for(let i=3;i<N&&P.length<=Q;i+=2)if(!b[i])P.push(i);
const edge=new Int32Array(W),H=146;
function reserve(e,h,G,countOnly){
 let b=h;const see=[b];
 for(let j=0;j<4;j++){
  if(countOnly||j===0){
   let need=countOnly?((j===0?1:j===3?4:2)*(G-2)+j+1):G-1;
   while(b<e.length&&need>0)need-=e[b++];
   if(need>0)return null;
   see.push(b);continue;
  }
  const q=j===3?4:j,m=Array(q).fill(0),o=Array(q).fill(0),l=Array(q).fill(0);
  let total=0,n=b;
  for(;n<e.length&&total<G-1;n++){
   const k=n-b,r=k%q;
   if(k>=q){total-=Math.min(o[r],l[r]-o[r]);m[r]^=e[n-q]^(q===j?0:e[n-q+1]);}
   l[r]++;o[r]+=m[r];total+=Math.min(o[r],l[r]-o[r]);
  }
  if(total<G-1)return null;b=n;see.push(b);
 }
 return see;
}
let ans=[],best=null,miss=0,cnt=0,nonpos=0,max={t:0,r:0};
for(let j=0;j<Q;j++){
 let y=(P[j+1]-P[j])/2,h=0,G=12,len=Math.min(j+1,W);
 for(let i=0;i<len;i++){const v=edge[i];edge[i]=y;if(y>1)h=i+1;if(y>G)G=y;y=Math.abs(y-v);}
 if(h>H)throw Error("binary");
 if(j>=2047){
  const e=edge.slice(0,len),t=reserve(e,h,G,true),r=reserve(e,h,G,false);
  if(!t||!r){miss++;continue;}
  const row={j:j+1,p:P[j+1],h,G,t,r,delta:t.at(-1)-r.at(-1)};ans.push(row);
  if(!best||row.delta>best.delta)best=row;
  if(row.delta>0)cnt++;else nonpos++;
  max.t=Math.max(max.t,t.at(-1));max.r=Math.max(max.r,r.at(-1));
 }
}
return {N:ans.length,miss,best,cnt,nonpos,min:Math.min(...ans.map(r=>r.delta)),median:ans.map(r=>r.delta).sort((a,b)=>a-b)[Math.floor(ans.length/2)],max};
};
const r=check();
if(r.N!==14337||r.miss||r.nonpos||r.min!==39||r.median!==97||
  r.max.t!==800||r.max.r!==378||r.best.p!==156007||r.best.delta!==448)throw Error("frontier");
```
