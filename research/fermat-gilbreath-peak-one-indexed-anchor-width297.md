# One indexed prime reduces the local Gilbreath peak from 2,359 to 297

[The untouched window](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) is the 2,909-wheel relaxed language at forced ranks 967754..968226, with complete mod-4 ending word. [Not a single state can safely be deleted at its old row-19 peak](https://github.com/eliottcassidy2000/math/blob/8b84f716ce392f85a38b047dc5a44b031ac5b135/research/fermat-gilbreath-peak-no-single-port-can-be-deleted.md), so here change the arithmetic information rather than try to compress the unchanged board. The supplied extra fact is **p_968185=14,957,633**, with zero-based p_0=3. It drops local peak width to **297**, and all compatible tapes in the window coalesce by row **83**, instead of 139.

## How the anchor is used

Find the specified prime in the sorted wheel candidates. Impose its candidate index on both earliest and latest bounds at its named rank, run the forward constraint to the right and the backward constraint to the left, and retain unchanged bounds from the two original endpoints on the other sides. In each direction the greedy position is exact by monotonicity of the increasing-chain constraint with the separate mod-4 label at each rank. Build the new exact raw word language between the original two window bounds, and fold using the same transducer and stable structural reductions as the baseline. Both candidate membership and the supplied rank are cross-checked by the full finite sieve in the replay. The rank is part of the verifier's data: a primality test alone cannot replace it.

| added rank | prime | ambiguous ranks | peak width | coalescence row |
|---:|---:|---:|---:|---:|
| none | none | 68 | 2359 | 139 |
| 968150 | 14956937 | 68 | 2359 | 139 |
| 968170 | 14957329 | 68 | 2359 | 139 |
| 968185 | 14957633 | 63 | 297 | 83 |
| 968190 | 14957771 | 63 | 631 | 139 |
| 968194 | 14957863 | 57 | 838 | 80 |
| 968198 | 14958017 | 60 | 1396 | 139 |
| 968205 | 14958061 | 67 | 2088 | 139 |
| 968215 | 14958199 | 68 | 2359 | 139 |

Removing eleven ambiguous ranks at 968194 actually leaves a higher peak than removing five at 968185: rank counts don't tell where the surviving dependency is. No optimality over all extra ranks is claimed. This is a local edit of the input price and a replay of the resulting constrained language, not an exact compression of the original, a global width bound, or a lower sieve cutoff. The separate 2,803 two-anchor global certificate is unaffected.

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



const lo=967754,hi=968226,ats=[968150,968170,968185,968190,968194,968198,968205,968215];
function insert(m){
 let j=E[m];while(C[j]<P[m])j++;if(C[j]!==P[m])throw Error(m);
 let ee=E.slice(),ll=L.slice();ee[m]=ll[m]=j;
 for(let i=m+1;i<hi;i++){let t=ee[i-1]+1;while((C[t]^P[i])&2)t++;ee[i]=t;}
 for(let i=m-1;i>lo;i--){let t=ll[i+1]-1;while((C[t]^P[i])&2)t--;ll[i]=t;}
 return {m,prime:P[m],G:{...Z,E:ee,L:ll},amb:E.slice(lo,hi+1).reduce((a,_,k)=>a+Number(ee[lo+k]!==ll[lo+k]),0)};
}
let out=[];for(let m of [null,...ats]){
 let z=m?insert(m):{m,prime:null,G:Z,amb:E.slice(lo,hi+1).reduce((a,x,k)=>a+Number(x!==L[lo+k]),0)};
 let t=run(z.G,lo,hi,168,60000,2);out.push({m:z.m,prime:z.prime,amb:z.amb,...t});
}
return out;};console.log(replay(2909));
```
