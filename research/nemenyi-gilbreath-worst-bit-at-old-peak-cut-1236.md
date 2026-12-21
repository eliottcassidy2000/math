# Optimizing one indexed digit just at the old peak cut

On the [forced-collar interval](./euclid-gilbreath-peak-entropy-blindness-and-forced-collar.md) [968164,968226] of the 2,909 wheel, examine row 19 after 27 output letters, which is the old 2,359-state cut. Take both answers of every nonconstant digit partition at a single indexed rank, trim dead paths, and apply the same fixed-point structural quotient. There are 26 ambiguous ranks inside the collar and **102 distinct nonconstant partitions** within ranks, up to exchanging the two answers. The original graph has width 2,359 both at this cut and across its whole row 19.

The exact minimax choice for the **designated cut** is bit **5** (weight 32) at rank **968,203**, with resulting cut widths **1,182** and **1,236**. It is unique as a partition at a rank, after ignoring complementary or identical digits. For the different objective **maximum width across all cuts of row 19 in the collar**, the minimax choice is bit **6** (weight 64) at rank **968,194**, at **1,357** and **1,336**. The cut winner may move the bottleneck: its worst whole-row width is 1,581, not 1,236.

| indexed rank | bit | chosen cut, answers 0/1 | whole local row 19, answers 0/1 |
|---:|---:|---:|---:|
|968203|5|1182 / 1236|1182 / 1581|
|968202|3|1264 / 1156|1264 / 1514|
|968207|4|1315 / 1326|1548 / 1372|
|968194|6|1349 / 1336|1357 / 1336|
|968194|2|1490 / 1199|1490 / 1226|

Both figures differ from [Riemann's exact global-over-the-window-and-time scan](https://github.com/eliottcassidy2000/math/blob/19a454145f0405090701723ec673c0553585f302/research/riemann-gilbreath-peak-one-bit-worst-answer-1490.md), where the optimal bit is bit 2 at rank 968,194 and the worst full replay peak is 1,490. A query may be optimal at one seam, across one layer, or across the entire trajectory; those objectives are not interchangeable. These are widths of the specified reduction, not minimax Boolean ranks of the branched boards, and there is no new wheel cutoff.

## Replay (JavaScript function body)

The search considers digits in the binary representation of each actual candidate value, not digits of the half-gap. Digits 0 and 1 are already given, while values below 2^24 have all higher digits constant. The two branches at each digit are both verified by exact folding of the masked candidate graph; no probability weights or true answers enter the minimax. The full scan may take several minutes in a sandboxed JS engine.

```js
const replay = (cut,N=1048576,H=256,limit=200000)=>{
const M=16290089, s=new Uint16Array(M+1); for(let p=2;p*p<=M;p++)if(!s[p])for(let j=p*p;j<=M;j+=p)if(!s[j])s[j]=p;
let P=[];for(let j=3;j<=M;j+=2)if(!s[j])P.push(j);
let C=[];for(let j=3;j<=P[N];j+=2)if(!s[j]||s[j]>cut)C.push(j);
let E=[0],L=Array(N+1);L[N]=C.length-1;for(let i=1;i<=N;i++){let j=E[i-1]+1;while((C[j]^P[i])&2)j++;E.push(j)}for(let i=N-1;i>=0;i--){let j=L[i+1]-1;while((C[j]^P[i])&2)j--;L[i]=j}
let ref=Int16Array.from(E.slice(1),(x,i)=>(C[x]-C[E[i]])/2);
let a=Int32Array.from(P.slice(1,N+1),(v,i)=>(v-P[i])/2); const Z={N,pr:P,C,E,L,first:E.findIndex((x,i)=>x!==L[i])}; 

function setup(P,a){let N=a.length,pr=new Int32Array(N+1);pr[0]=3;for(let i=0;i<N;i++)pr[i+1]=pr[i]+2*a[i];let M=pr[N],s=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!s[q])for(let j=q*q;j<=M;j+=2*q)if(!s[j])s[j]=q;let C=[];for(let j=3;j<=M;j+=2)if(!s[j]||s[j]>P)C.push(j);let E=new Int32Array(N+1),L=new Int32Array(N+1);E[0]=0;L[N]=C.length-1;for(let i=1;i<N;i++){let j=E[i-1]+1;while((C[j]^pr[i])&2)j++;E[i]=j}E[N]=C.length-1;for(let i=N-1;i>0;i--){let j=L[i+1]-1;while((C[j]^pr[i])&2)j--;L[i]=j}L[0]=0;let first=0;while(first<N&&E[first]===L[first])first++;return {N,pr,C,E,L,first}}
function make(z,start,end,rev=false){
 let {C,E,L,pr}=z,G=[[[]]],ids=new Map([[E[rev?end:start],0]]);
 for(let k=0;k<end-start;k++){let i=rev?end-k-1:start+k+1,lev=G.at(-1),next=[],to=new Map();for(let [j,id] of ids){let l=rev?E[i]:Math.max(j+1,E[i]),h=rev?Math.min(j-1,L[i]):L[i];for(let y=l;y<=h;y++)if(!((C[y]^pr[i])&2)){if(!to.has(y)){to.set(y,next.length);next.push([])}lev[id].push([Math.abs(C[y]-C[j])/2,to.get(y)])}}ids=to;G.push(next)}return G
}
function suffix(G){let n=G.length,ids=G[n-1].map(()=>0),out=Array(n);out[n-1]=[[]];for(let i=n-2;i>=0;i--){let at=new Map(),rows=[],newIds=[];for(let row of G[i]){let z=row.map(([v,j])=>[v,ids[j]]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let uniq=[],key="";for(let [v,j] of z){let p=v+","+j;if(uniq.length&&p===key.slice(key.lastIndexOf(";")+1))continue;uniq.push([v,j]);key+=(key?";":"")+p}let k=at.get(key);if(k===undefined){k=rows.length;at.set(key,k);rows.push(uniq)}newIds.push(k)}out[i]=rows;ids=newIds}return out}
function reverse(G){let out=G.map(a=>a.map(()=>[])).reverse(),n=G.length;for(let i=0;i<n-1;i++)for(let j=0;j<G[i].length;j++)for(let [v,k] of G[i][j])out[n-2-i][k].push([v,j]);return out}
function count(G){let nodes=0,width=0,edges=0;for(let a of G){nodes+=a.length;width=Math.max(width,a.length);for(let r of a)edges+=r.length}return {nodes,width,edges}}
function reduce(G,mode){G=suffix(G);if(mode===0)return G;while(true){let n=count(G).nodes;G=reverse(suffix(reverse(G)));G=suffix(G);if(count(G).nodes===n)return G;if(mode===1)return G}}
function foldNFA(G,lim){let H=[[[]]],states=[],at=new Map();
 function intern(b,j,at,states,rows){let key=b+","+j,id=at.get(key);if(id===undefined){id=states.length;at.set(key,id);states.push([b,j]);rows.push([])}return id}
 let lev=H[0][0],root=G[0][0],newrows=[];for(let [a,i] of root)for(let [b,j] of G[1][i])lev.push([Math.abs(a-b),intern(b,j,at,states,newrows)]);H.push(newrows);
 for(let k=2;k<G.length-1;k++){let rows=H.at(-1),next=[],to=new Map(),nr=[];for(let i=0;i<states.length;i++){let [a,j]=states[i];for(let [b,r] of G[k][j])rows[i].push([Math.abs(a-b),intern(b,r,to,next,nr)])}if(next.length>lim)return null;states=next;H.push(nr)}
 return H
}
function singleton(G){for(let i=0;i<G.length-1;i++){let label=-1;for(let row of G[i])for(let [v,j] of row){if(label<0)label=v;else if(label!==v)return false}}return true}
function run(z,start,end,T,lim=20000,mode=1,rev=false){let G=reduce(make(z,start,end,rev),mode),peak={nodes:0,width:0,edges:0},hist=[];for(let t=0;t<=T;t++){let q=count(G);for(let k in peak)peak[k]=Math.max(peak[k],q[k]);if(t%25===0)hist.push([t,q.width,q.nodes]);if(singleton(G))return {t,...peak,hist};if(t===T)break;G=foldNFA(G,lim);if(!G)return {t:-1,stopped:t,...peak,hist};G=reduce(G,mode)}return {t:-1,...peak,hist}}


function makeMarked(z,start,end,filters){
 let rev=false,{C,E,L,pr}=z,G=[[[]]],ids=new Map([[E[rev?end:start],0]]);
 for(let k=0;k<end-start;k++){let i=rev?end-k-1:start+k+1,lev=G.at(-1),next=[],to=new Map();for(let [j,id] of ids){let l=rev?E[i]:Math.max(j+1,E[i]),h=rev?Math.min(j-1,L[i]):L[i];for(let y=l;y<=h;y++)if(!((C[y]^pr[i])&2)&&(!filters.has(i)||filters.get(i).has(y))){if(!to.has(y)){to.set(y,next.length);next.push([])}lev[id].push([Math.abs(C[y]-C[j])/2,to.get(y)])}}ids=to;G.push(next)}return G
}

function trim(G){
 let ok=G.at(-1).map(()=>true),I=G.length-1;
 for(let i=I-1;i>=0;i--){
   for(const row of G[i])for(const v of row)v[2]=ok[v[1]];
   ok=G[i].map(row=>row.some(v=>v[2]));
 }
 if(!ok[0])return null;
 let used=new Set([0]),H=[];
 for(let i=0;i<I;i++){
  let ns=new Map,rows=[];
  for(const j of used){
   rows.push(G[i][j].filter(v=>v[2]).map(([v,q])=>{
    if(!ns.has(q))ns.set(q,ns.size);
    return [v,ns.get(q)];
   }));
  }
  H.push(rows);used=new Set(ns.keys());
 }
 H.push([...used].map(()=>[]));return H;
}
const lo=968164,hi=968226,k=27;
function measure(filter){
 let G=trim(makeMarked(Z,lo,hi,filter));if(!G)return null;
 G=reduce(G,2);
 for(let i=0;i<19;i++)G=reduce(foldNFA(G,60000),2);
 return [G[k].length,count(G).width];
}
const orig=measure(new Map());
if(orig[0]!==2359)throw Error("collar");
const candidates=[],parts=new Map;
for(let r=lo+1;r<hi;r++){
 let a=[];for(let i=E[r];i<=L[r];i++)if(!((C[i]^Z.pr[r])&2))a.push(i);
 if(a.length<2)continue;
 const K=new Set;
 for(let bit=2;bit<24;bit++){
  const s=a.filter(i=>(C[i]>>>bit)&1),t=a.filter(i=>!((C[i]>>>bit)&1));
  if(!s.length||!t.length)continue;
  const key=(s.includes(a[0])?s:t).join();if(K.has(key))continue;K.add(key);
  const V=[new Set(t),new Set(s)];
  candidates.push({r,bit,opts:a.map(i=>C[i]),V});
 }
}
const scores=[];
for(const {r,bit,opts,V} of candidates){
 const ans=V.map(S=>measure(new Map([[r,S]])));
 if(ans.some(y=>!y))throw Error("empty");
 scores.push({r,bit,ans,opts,worst:Math.max(...ans.map(x=>x[0]))});
}
scores.sort((a,b)=>a.worst-b.worst||a.r-b.r||a.bit-b.bit);
return {base:orig,tests:scores.length,scores};
};return replay(2909);
```
