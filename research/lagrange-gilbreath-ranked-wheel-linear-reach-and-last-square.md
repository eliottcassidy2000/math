# Rank-only wheel: all left-anchor reaches in one monotone scan

**PROVED** linear reach computation in the rank-only wheel relaxation and **FINITE-EXACT** checks on the published million-gap panel. This generalizes the [rank-only cap edge model](https://github.com/eliottcassidy2000/math/blob/c38b8edeedbcfbfcb92dc2032c5bf9addfebf1c3/research/lagrange-gilbreath-ranked-wheel-cap-without-gap-parity.md) from one edge to every possible left anchor. It is different from [Euclid's parity-aware one-pass cover](https://github.com/eliottcassidy2000/math/blob/b8eb0eea6f684afc706655a9917c6ca923ca8f2d/research/euclid-gilbreath-one-pass-wheel-cap-and-violation-counter.md), which advances from one chosen left anchor. Certified prime ranks are still an input.

Let W be the increasing wheel-admissible half-coordinates. Fix cap B on one segment, and let D(t) be the first wheel index for which W[D(t)]−W[t]>B (or infinity). Two pointers give D for every t; D is nondecreasing. Define skip cost g(t)=D(t)−t−1. An edge from wheel indices a to b with d true ranked gaps has slack s=b−a−d. It fails exactly when
```
min{ g(t) : a<=t and D(t)<=b } <= s .
```
Indeed any violating wheel jump spends at least g(t) skips. Conversely a violating span fitting inside [a,b] with at most s skips can be enlarged to one of exactly s+1 wheel steps inside [a,b]. Fill every other step by consecutive wheel neighbors. This is a genuine admissible rank-only counterexample, not a claim that the omitted and inserted positions are both primes.

The left boundary a of this minimum and its right boundary (last t with D(t)<=b) advance monotonically as the prime anchors advance. Maintain a deque in increasing skip cost, inserting newly eligible t and deleting expired t. A failed endpoint is tested again at the next left anchor, never moving the right boundary back. The all-anchor reach array therefore uses **O(number of wheel positions + number of true ranks)** after sieving, not a separate scan for each candidate span. The witness-erasure optimizer then consumes the precomputed reaches. The queue computation does not apply unchanged to arbitrary supplied parity colors, where admissibility depends on the slot.

## Checks on the eight standard cap intervals

Through 17, compare **every** reach to the previous direct wheel-span test; they agree. The faster scan extends to larger wheels without using gap parity in the cap test. Totals include all eight right anchors.
| wheel bound | clean total | least trusted interior for two erasures | total at that trust |
|---:|---:|---:|---:|
| 17 | 84,352 | 404 | 257,348 |
| 31 | 78,096 | 359 | 238,290 |
| 47 | 73,848 | 332 | 225,613 |
| 97 | 66,694 | 281 | 203,779 |

## Exact cutoff for zero additional anchors

For all three named schedules (exact heads 4,009, 3,971 and 2,732), the first rank-only wheel cutoff with zero additional internal anchors is **4,027**. This matches the full reconstruction cutoff in [Kaczynski's parity-aware comparison](https://github.com/eliottcassidy2000/math/blob/c31c8444a2bdca4417e70125b48ceefcdaf71cfd/research/gilbreath-cap-cover-extremal-wheel-paths-indexed-prime-endings.md), not its lower 3,761 cutoff for cap certification with the full parity tape.

At preceding wheel prime 4,021, the last segment has exactly one spare wheel position, 4,027²=16,216,729. Without interior parity, include that extra candidate and omit the genuine prime 8,917,523, leaving consecutive *candidate* positions 8,917,463 and 8,917,663: an admissible 200-integer jump in the relaxation, violating the cap 77. The actual consecutive gaps there are 60 and 140. This shows explicitly why an impostor at one site can spend rank slack in an entirely different place. Removing it at 4,027 gives zero slack and all named caps pass. No claim is made that verified ranks or the extra sieving work are free.

## Exact replay (linear reaches and erasure budgets)
```js
console.log((()=> {
const N=1048576,M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const E=new Int32Array(N+1),V=new Int32Array(N+1);
for(let i=0;i<N;i++){let a=(p[i+1]-p[i])/2;E[i+1]=E[i]+a-(a&1?1:2);V[i+1]=V[i]+(a&1?0:1);}
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],C=[36,43,43,57,66,74,77,77];
function makeWheel(q){
 const limit=(M-1)/2,Q=new Uint8Array(limit+1);
 for(let r of q)for(let h=(r-1)/2;h<=limit;h+=r)Q[h]=1;
 let W=[], map=new Int32Array(limit+1).fill(-1);
 for(let h=1;h<=limit;h++)if(!Q[h]){map[h]=W.length;W.push(h);}
 W=Int32Array.from(W);
 const rank=Int32Array.from(p,x=>map[(x-1)/2]);
 function edge(i,j,B){const a=rank[i],b=rank[j],step=b-a-(j-i)+1;
   if(step<=0)throw Error("infeasible");
   for(let k=a;k+step<=b;k++)if(W[k+step]-W[k]>B)return false;
   return true;
 }

return {edge,W,rank};
}
function linear(W,rank,a,b,B){
 const A=rank[a],Z=rank[b],n=Z-A,D=new Int32Array(n+1);
 let x=0;for(let t=0;t<=n;t++){if(x<t+1)x=t+1;
  while(x<=n&&W[A+x]-W[A+t]<=B)x++;
  D[t]=x;
 }
 const Q=new Int32Array(n+1);let head=0,tail=0,t=0,j=a;
 const R=new Int32Array(b-a+1);
 for(let i=a;i<=b;i++){
   const l=rank[i]-A;
   if(j<i)j=i;
   while(j<b){
    const r=rank[j+1]-A;
    while(t<=n&&D[t]<=r){
     if(t>=l){const v=D[t]-t-1;while(tail>head&&D[Q[tail-1]]-Q[tail-1]-1>=v)tail--;
      Q[tail++]=t;}
     t++;
    }
    while(head<tail&&Q[head]<l)head++;
    const slack=r-l-(j+1-i);
    if(head<tail&&D[Q[head]]-Q[head]-1<=slack)break;
    j++;
   }
   R[i-a]=j-a;
 }
 return R;
}
const wheel17=makeWheel([3,5,7,11,13,17]);
function solve(a,b,B,e,indexed,wheel){
 const span=b-a, R=indexed===4?linear(wheel.W,wheel.rank,a,b,B):new Int32Array(span+1), hit=new Uint8Array(span+1);
 let k=a;
 function ok(i,j){return indexed===3?wheel17.edge(i,j,B):indexed===2?(p[j]-p[i])/2-(j-i)+1<=B:indexed===1?E[j]-E[i]+1+(V[j]>V[i])<=B:p[j]-p[i]<=2*B}
 if(indexed!==4)for(let i=a;i<=b;i++){if(k<i)k=i;while(k<b&&ok(i,k+1))k++;R[i-a]=k-a;}
 const next=new Int32Array(span+1);next[span]=span;let scarce=0;
 for(let i=span-1;i>=0;i--){const t=R[i];if(t<span&&t-i<=e){if(t===i)throw Error("infeasible");scarce++;next[i]=t;for(let j=i+1;j<=t;j++)hit[j]=1;}else next[i]=next[i+1];}
 const vertices=[0];for(let i=1;i<span;i++)if(hit[i])vertices.push(i);vertices.push(span);
 const m=vertices.length,h=new Int32Array(m).fill(2**30),o=new Int32Array(m).fill(2**30);
 h[0]=0;o[0]=0;const sel=new Int32Array(span+1);
 let arcs=0;
 for(let u=0;u<m-1;u++){
   if(h[u]===2**30)continue;
   const x=vertices[u],stamp=u+1,limit=next[x];
   let i=x,g=0,active=0,lastAdded=-1;
   for(let v=u+1;v<m&&vertices[v]<=limit;v++){
    const y=vertices[v], trust=h[u]+(y<span);
    if(trust>h[v])continue;
    arcs++;
    while(i<y&&R[i]<y){
     if(sel[i]===stamp)active--;
     let j=R[i];
     while(active<e+1){
      while(j>i&&sel[j]===stamp)j--;
      if(j<=i)throw Error("not enough");
      sel[j--]=stamp;g++;active++;
     }
     i++;
    }
    const q=o[u]+g;
    if(trust<h[v]||q<o[v]){h[v]=trust;o[v]=q;}
   }
 }
 const trust=h[m-1],optional=o[m-1];
 return {trust,optional,total:trust+optional+1,scarce,arcs};
}
const out=[];
for(let i=0;i<C.length;i++){
 const r=linear(wheel17.W,wheel17.rank,split[i],split[i+1],C[i]);
 for(let a=split[i],j=split[i];a<=split[i+1];a++){
  if(j<a)j=a;while(j<split[i+1]&&wheel17.edge(a,j+1,C[i]))j++;
  if(r[a-split[i]]!==j-split[i])throw Error("reach mismatch");
 }
}
const wheels=[17,31,47,97];const plist=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
for(const top of wheels){const wheel=top===17?wheel17:makeWheel(plist.filter(p=>p<=top));for(const e of [0,1,2,3]){
 const rows=C.map((B,i)=>solve(split[i],split[i+1],B,e,4,wheel));
 out.push({top,e,trust:rows.reduce((a,b)=>a+b.trust,0),total:rows.reduce((a,b)=>a+b.total,0),rows:rows.map(v=>v.total)});
}}
return out;
})());
```

## Exact replay (zero-anchor cutoff)
```js
console.log((()=> {
const H=8145044,N=1048576,mask=new Uint16Array(H+1),p=[],ps=[];
for(let q=3;q*q<=2*H+1;q+=2)if(!mask[(q-1)/2]){
 ps.push(q);
 for(let h=(q*q-1)/2;h<=H;h+=q)if(!mask[h])mask[h]=q;
}
for(let h=1;h<=H;h++)if(!mask[h])p.push(2*h+1);
const tests=[
 {id:"old",s:[4009,7884,15395,30747,61514,125575,256613,518330,N],C:[36,43,43,57,66,74,77,77]},
 {id:"3971",s:[3971,12470,26290,54754,115582,243094,504518,N],C:[36,43,57,66,74,77,77]},
 {id:"2732",s:[2732,5741,12470,26290,54754,115582,243094,504518,N],C:[36,36,43,57,66,74,77,77]}
];
function test(t,q){
 let max=0,fail=[];
 for(let i=0;i<t.C.length;i++){
  const a=t.s[i],b=t.s[i+1],A=(p[a]-1)/2,B=(p[b]-1)/2,W=[];
  for(let h=A;h<=B;h++)if(!mask[h]||mask[h]>q)W.push(h);
  const d=W.length-(b-a),cap=t.C[i];let v=0,pair=[];
  for(let k=0;k+d<W.length;k++){let s=W[k+d]-W[k];if(s>v){v=s;pair=[2*W[k]+1,2*W[k+d]+1];}}
  if(v>cap)fail.push({i,v,cap,pair,slack:d-1});
 }
 return fail;
}
return tests.map(t=>{
 let lo=-1,hi=ps.length-1;
 while(hi-lo>1){const m=(hi+lo)>>1;if(test(t,ps[m]).length)lo=m;else hi=m;}
 return {id:t.id,first:ps[hi],previous:ps[lo],fail:test(t,ps[lo]),after:test(t,ps[hi])};
});
})());
```
