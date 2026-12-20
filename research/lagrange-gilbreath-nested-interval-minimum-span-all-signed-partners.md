# All signed partners save one unit on the shortest nested interval bank

**FINITE-EXACT.** Fix [Euler's fourteen negative cuts in their purchase order](https://github.com/eliottcassidy2000/math/blob/9e4061d513e20f805701019916509c7d6a14ce72/research/euler-gilbreath-wheel47-one-nested-optimal-interval-bank.md), but allow **every rank cut** whose shifts (in units of two half-gaps) lie in {0,+1} across the full linked 47-wheel, including frozen cuts. The best total rank span over banks attaining every interval deadline optimum is **267,127**, one less than [the fixed lifetime pairing](https://github.com/eliottcassidy2000/math/blob/252b28ce157e115c135196e14d8f21d4d309c826/research/shannon-gilbreath-nested-interval-bank-ferrers-count-shortest-pairing.md). The decisive swap is 225965 → 225966, paired with 235564. There are **64** optimal physical banks in this signed universe, all with bottleneck **74,972**, also the smallest possible bottleneck. Neutral endpoint choices count as distinct physical queries. The negative order remains fixed.

For the first two purchased bits (the row-114 plateau in this ordering), the complete nondominated `(span paid, final span)` list is `(74973,401242), (82967,283117), (120586,267127)`. Enlarging the partner universe thus preserves the prefix-versus-final tradeoff.

## Why 255,124 partner cuts reduce to twelve deadline tests

The [deadline-language count](https://github.com/eliottcassidy2000/math/blob/1cead6e9a93bf9b0f3f61389ca55748565752305/research/lagrange-gilbreath-wheel47-nested-bank-deadline-language.md) used only twelve named positive partners and cut 0. Now recompute the language on all **255,124** positive-or-neutral cuts, using the full forward/backward wheel graph and no supplied endpoint. On each deadline, for every bad option not hit by its negative prefix, collect all positive marks with nonzero shift on it. These are its remaining clauses. Options outside a marked group have zero shift at that group's cuts. Each accepted interval pins both endpoints by opposite signs, so hitting these remaining clauses is necessary and sufficient in the signed universe by the frontier factorization.

After eliminating supersets and redundant later obligations, the only change to the former deadline language is that the final requirement for 225965 becomes **225965 or 225966**. Other cuts may still serve as cheap partners because once their slot's obligations are covered, an innocuous endpoint of an interval pins the negative cut. A cut is represented by the bitmask of the twelve requirements it hits. For each slot and bitmask, retain only its nearest physical locations (all tied locations for counting). Then the minimum-total/optimal-count recurrence runs over the union of masks along the schedule. A cap on interval length gives the bottleneck test; prefix and suffix minimum costs on the same mask give the exact Pareto table.

## Replay

Use `v` and the true prime array `p` from the [grouped staircase replay](https://github.com/eliottcassidy2000/math/blob/aa8660309a91d858c8ff8a5b4f68c8b86c06029a/research/lagrange-gilbreath-wheel47-exact-interval-deadline-staircase.md), keeping all 110,284 options. The signed partner census uses the layered-graph construction below; testing from all full endpoints is essential. The true prime array is only a reference for displacement and measured bands, never supplied as an exact input on a candidate tape.

```js
function build(){function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}

function inspect(Q,N,D){
 const {P,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);
 for(let q of Q)for(let k=2*q;k<M.length;k+=q)M[k]=0;
 let base=3,L=[Int32Array.of(0)],positions=[3],width=1;
 for(let t=0;t<N;t++){
   base+=2*lo[t];positions.push(base);let u=hi[t]>lo[t],a=[];
   for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}
   L.push(Int32Array.from(a));width=Math.max(width,a.length);
 }
 let live=new Set(L[N]),gap=new Int32Array(N+1),cert=new Uint8Array(N+1);cert[N]=1;let sets=new Array(N+1);sets[N]=Int32Array.from(live);
 for(let t=N-1;t>=0;t--){
  let next=new Set, u=hi[t]>lo[t];
  for(let k of L[t])if(live.has(k)||(u&&live.has(k+1)))next.add(k);
  cert[t]=+(next.size===L[t].length);sets[t]=Int32Array.from(next);live=next;
 }
 let maxLag=0,witness=-1,previous=0,counts=0,stat={},debt=0;
 for(let i=0;i<=N;i++){
  if(cert[i]){previous=i;if(i>=D)counts++;} 
  gap[i]=i-previous;
  if(i>=D){stat[gap[i]]=(stat[gap[i]]??0)+1;debt+=gap[i];if(gap[i]>maxLag){maxLag=gap[i];witness=i;}}
 }
 return {N,D,p:P.at(-1),counts,stat,maxLag,witness,cut:witness-maxLag,prime:P[witness+1],debt,width,terminal:L[N].map(k=>positions[N]+4*k),cert,gap,L,sets,lo,hi,positions};
}
return inspect;}

const N=[224659,149679,202317,31554,104073,235564,141332,189715,100985,256419,99445,152542,161438,235590], D=[[80,14],[84,13],[88,10],[90,8],[92,7],[94,6],[96,4],[97,3],[114,2],[116,1],[128,0]];
const graph=build()([3,5,7,11,13,17,19,23,29,31,37,41,43,47],262144,0);
const good=[],is=new Uint8Array(262145);
for(let j=0;j<=262144;j++){
 const k=(p[j+1]-graph.positions[j])/4, L=graph.sets[j];
 if(!L.includes(k))throw Error("reference");
 if(L.every(x=>x===k||x===k+1)){good.push(j);is[j]=1;}
 if(N.includes(j)&&!L.every(x=>x===k||x===k-1))throw Error("negative");
}
const assert=(q,msg)=>{if(!q)throw Error(msg);};
const clauses=[];
for(const [t,r] of D.slice().reverse()){
 const m=new Map;
 for(const [g,l,E] of v.late){
  const h=j=>E.reduce((s,i)=>s+(i<j?v.d[i]/2:0),0);
  if(l<=t||N.slice(0,r).some(j=>h(j)))continue;
  let b=[];for(let j=E[0]+1;j<=E.at(-1);j++)if(is[j]&&h(j))b.push(j);
  if(!b.length)throw Error("uncovered");
  m.set(b.join(),b);
 }
 const L=[...m.values()].sort((a,b)=>a.length-b.length||a[0]-b[0]);
 for(const x of L){if(!clauses.some(([,y])=>y.every(j=>x.includes(j))))clauses.push([r,x]);}
}
assert(good.length===255124&&JSON.stringify(clauses)==="[[1,[149686,149687]],[3,[104065]],[3,[149687]],[4,[157674]],[10,[225278]],[13,[104077]],[13,[235563]],[14,[126171]],[14,[161445]],[14,[163628]],[14,[225970]],[14,[225965,225966]]]","language");
const masks=new Map;
clauses.forEach(([,L],i)=>L.forEach(p=>masks.set(p,(masks.get(p)??0)|(1<<i))));
const C=N.map(n=>{const m=new Map;for(let p of good){
 const b=masks.get(p)??0,d=Math.abs(n-p),o=m.get(b);
 if(!o||d<o[0])m.set(b,[d,[p]]);else if(d===o[0])o[1].push(p);
}return [...m].map(([b,[d,L]])=>[b,d,L]);});
const A=Array.from({length:15},(_,k)=>clauses.reduce((m,[r],j)=>r<=k?m|(1<<j):m,0));
function geom(C,A,cap=Infinity){
let F=[new Map([[0,{c:0,n:1n,p:[]}]])],B=Array.from({length:C.length+1},()=>new Map());
for(let i=0;i<C.length;i++){
 const M=new Map;for(const [m,v] of F[i])for(const [b,c,L] of C[i]){
  const k=m|b;if(c>cap||(k&A[i+1])!==A[i+1])continue;
  const y=v.c+c,n=v.n*BigInt(L.length),old=M.get(k);
  if(!old||y<old.c)M.set(k,{c:y,n,p:v.p.concat(L[0])});else if(y===old.c)old.n+=n;
 }F.push(M);
}
for(const k of F.at(-1).keys())B.at(-1).set(k,0);
for(let i=C.length-1;i>=0;i--)for(const m of F[i].keys()){
 let best=Infinity;for(const [b,c,L] of C[i])if(c<=cap)best=Math.min(best,c+(B[i+1].get(m|b)??Infinity));
 if(best<Infinity)B[i].set(m,best);
}
const cost=B[0].get(0)??Infinity, O=[...F.at(-1).values()].filter(v=>v.c===cost);
const range=F.map((M,i)=>{const v=[...M].filter(([k])=>B[i].has(k)).map(([k,x])=>[x.c,x.c+B[i].get(k)]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let z=Infinity;return v.filter(x=>x[1]<z&&(z=x[1],true));});
return {cost,count:O.reduce((x,y)=>x+y.n,0n).toString(),path:O[0]?.p,range};
}
const z=geom(C,A), y=geom(C,A,74972);
assert(z.cost===267127&&z.count==="64"&&y.cost===z.cost&&y.count===z.count,"minimum");
assert(geom(C,A,74971).count==="0","bottleneck");
assert(JSON.stringify(z.range[2])==="[[74973,401242],[82967,283117],[120586,267127]]","prefix");
```
