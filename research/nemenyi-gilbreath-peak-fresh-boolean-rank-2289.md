# Exact fresh-state width 2,289 at the 2,359-state prime-wheel peak

At row 19, cut 437 of the 2,909-wheel window [967754,968226), the least number of fresh states that preserves the cut language is **2,289**. This closes [the previous 2,281–2,294 interval](./riemann-gilbreath-peak-exact-merge-2351-fresh-2281-2294.md). The 2,351 minimum for merging all original states is unchanged. The numbers refer to one fixed cut of the finite wheel model; arbitrary fresh states may increase neighboring widths, and neither a new global peak nor a lower prime cutoff follows.

The mask board has 1,635 connected components. The 1,628 components with equal matching-cover and fooling-set sizes contribute 1,789 exactly. For the remaining seven, enumeration of maximal rectangles and exact covering gives:

| prefix/suffix masks | accepted cells | forced rectangles | remaining cells | exact width |
|---|---:|---:|---:|---:|
|779 × 509|2,345|389|151|458|
|6 × 7|15|4|3|5|
|13 × 11|25|9|3|11|
|3 × 4|7|3|0|3|
|15 × 18|46|11|7|14|
|7 × 7|16|5|2|6|
|3 × 4|7|3|0|3|

The largest component starts with 1,232 maximal rectangles. Removing the forced cover and then deleting dominated residual rectangle masks leaves 89 distinct maximal residual masks. Its remaining 151 cells split into 32 independent cover problems; the largest has 36 cells and its exact recursion visits only 21 memoized subsets. Its 389 forced rectangles plus 69 residual choices give 458. The seven widths sum to 500.

## Exact cover method

A fresh vertex supports a rectangle on the left and right word sets. Every admissible rectangle can be enlarged to a maximal one, so it is enough to enumerate nonempty intersections of the neighbor sets of left masks. For each such right set take all left masks containing it; those same selected rows have exactly the original intersection as their common right neighborhood. This yields all maximal rectangles. Identical cut masks stand for identical row or column support, so the deduplication does not change the cover number.

Each cell contained in only one maximal rectangle forces that rectangle in the restricted maximal cover. Remove the union of forced rectangles. Of the remaining option masks, discard duplicates and any strict subset of another option; replacing such an option cannot lose coverage or cost more. Join residual cells when some remaining option covers both, then solve each resulting component separately. The memoized recurrence chooses any one uncovered cell, tries every surviving rectangle covering it, and recurses on the newly uncovered cell set. The empty set costs zero. This exhausts all possible covers and returns the chosen original rectangles, whose union is verified. The two components with seven cells both have exact width three despite fooling sets of size two; an argument using only those lower bounds would not certify the total.

This is the maximally shared neighborhood construction for a Boolean tensor seam, distinct from both [coloring existing states](./shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md) and [weighting physical ports](./nemenyi-gilbreath-positive-port-weight-rank-one.md).

## Replay (standalone JavaScript function body)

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




function masks(G, cap){
 const res=Array(G.length);let cur=new Map([["0",[0]]]);res[0]=[...cur.values()];
 for(let k=0;k<G.length-1;k++){
  const nxt=new Map();let overflow=false;
  for(const S of cur.values()){
   const B=new Map();
   for(const i of S)for(const [l,j] of G[k][i]){if(!B.has(l))B.set(l,new Set());B.get(l).add(j)}
   for(const ns of B.values()){const xs=[...ns].sort((la,rb)=>la-rb),key=xs.join(",");nxt.set(key,xs);if(nxt.size>cap){overflow=true;break}}
   if(overflow)break;
  }
  if(overflow)break;cur=nxt;res[k+1]=[...cur.values()];
 }
 return res;
}
function check(G,cap){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let X=masks(G,cap),Y=masks(reverse(G),cap).reverse(),h=[],g=[],miss=0;
 for(let k=f+1;k<=l;k++){
  if(G[k].length===1){g.push(k);continue}
  if(!X[k]||!Y[k]){miss++;continue}
  let p=X[k].map(xs=>xs.reduce((rb,i)=>rb|(1n<<BigInt(i)),0n)),q=Y[k].map(xs=>xs.reduce((rb,i)=>rb|(1n<<BigInt(i)),0n));
  if(p.every(x=>q.every(y=>x&y)))h.push([k,G[k].length,p.length,q.length]);
 }
 return {h,g,miss};
}

let seed=41791;function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;}
function word(G){let i=0;return G.slice(0,-1).map(L=>{let [la,j]=L[i][rnd(L[i].length)];i=j;return la});}
function pathMasks(G,w){let s=new Set([0]);let out=[1n];for(let k=0;k<w.length;k++){const la=w[k];let next=new Set();for(const i of s)for(const [rb,j] of G[k][i])if(la===rb)next.add(j);s=next;out.push([...s].reduce((r,i)=>r|(1n<<BigInt(i)),0n));}return out;}
function fast(G,n){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let cand=Array.from({length:Math.max(0,l-f)},(_,i)=>f+1+i),all=cand.length;
 if(!all)return [0,0,0];
 const R=reverse(G),X=[],Y=[];
 for(let i=0;i<n&&cand.length;i++){const u=word(G),v=word(G),A=pathMasks(G,u),B=pathMasks(R,v.reverse()).reverse();X.push(A);Y.push(B);
  cand=cand.filter(k=>X.every(la=>la[k]&B[k])&&Y.every(rb=>A[k]&rb[k]));
 }
 return [all,all-cand.length,cand.length];
}


let G=reduce(make(Z,967754,968226),2);for(let t=0;t<19;t++)G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(x=>x.length===2359),R=reverse(G),Wcut=G[k].length;
const bits=Array.from({length:Wcut},(_,i)=>1n<<BigInt(i));
const wrap=A=>A.map(list=>list.reduce((x,i)=>x|bits[i],0n));
const AA=masks(G.slice(0,k+1),20000)[k],BB=masks(R.slice(0,G.length-k),20000)[G.length-1-k],B=wrap(BB);
if(!AA||!BB)throw Error("mask cap");

const la=wrap(AA),rb=wrap(BB),Rleft=la.map(()=>[]),Rright=rb.map(()=>[]);
let tot=0;for(let i=0;i<la.length;i++)for(let j=0;j<rb.length;j++)if(la[i]&rb[j]){Rleft[i].push(j);Rright[j].push(i);tot++;}
let lv=new Set(),rv=new Set(),parts=[],lower=0,upper=0,rigid=0,stars=0,W=[],stats={};
for(let i=0;i<la.length;i++)if(!lv.has(i)){let l=[i],r=[];lv.add(i);let x=0,y=0;while(x<l.length||y<r.length){while(x<l.length)for(const j of Rleft[l[x++]])if(!rv.has(j)){rv.add(j);r.push(j);}while(y<r.length)for(const j of Rright[r[y++]])if(!lv.has(j)){lv.add(j);l.push(j);}}
 const ec=l.reduce((s,i)=>s+Rleft[i].length,0),key=l.length+","+r.length+","+ec;stats[key]=(stats[key]||0)+1;parts.push([l,r,ec]);if(l.length===1&&r.length===1)rigid++;if(Math.min(l.length,r.length)===1)stars++;
}

const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function comps(Lq,Rq){
 const id=new Map(Rq.map((x,i)=>[x,i])),rr=Lq.map(u=>Rleft[u].reduce((s,v)=>s|(1n<<BigInt(id.get(v))),0n));
 const rowId=new Map(Lq.map((x,i)=>[x,i])),cc=Rq.map(v=>Rright[v].reduce((s,u)=>s|(1n<<BigInt(rowId.get(u))),0n));
 const pos=x=>x.toString(2).length-1;
 const bits=function*(x){while(x){const b=x&-x;yield pos(b);x^=b;}};
 let F=new Set;
 for(const U of rr){
  for(const V of F){const W=U&V;if(W)F.add(W);}
  F.add(U);
  if(F.size>50000)throw Error("concept guard");
 }
 const edgeIdx=rr.map((U)=>new Map([...bits(U)].map(j=>[j,0])));let n=0;
 for(let i=0;i<rr.length;i++)for(const j of edgeIdx[i].keys())edgeIdx[i].set(j,n++);
 const sets=[];
 for(const V of F){let U=(1n<<BigInt(rr.length))-1n;
  for(const j of bits(V))U&=cc[j];
  let E=0n;
  for(const i of bits(U))for(const j of bits(V))E|=1n<<BigInt(edgeIdx[i].get(j));
  sets.push(E);
 }
 const options=Array.from({length:n},()=>[]);
 for(let i=0;i<sets.length;i++)for(const e of bits(sets[i]))options[e].push(i);
 return {n,sets,options,bits,rr,cc,edgeIdx};
}
const targets=[];let fixedRank=0;
for(const [Lq,Rq,e] of parts){
 const m=new Map;
 function aug(i,seen){for(const j of Rleft[i])if(!seen.has(j)){seen.add(j);if(!m.has(j)||aug(m.get(j),seen)){m.set(j,i);return true;}}return false;}
 for(const i of Lq)aug(i,new Set());
 const Q=[...m].map(([j,i])=>[i,j]),has=new Map(Lq.map(i=>[i,new Set(Rleft[i])]));
 const d=Q.map(([i,j])=>Q.filter(([k,l])=>k!==i&&has.get(i).has(l)&&has.get(k).has(j)).length);
 let w=[];for(const i of [...d.keys()].sort((i,j)=>d[i]-d[j])){const [p,q]=Q[i];if(w.every(j=>!has.get(p).has(Q[j][1])||!has.get(Q[j][0]).has(q)))w.push(i);}
 if(w.length===m.size){fixedRank+=m.size;continue;}
 const a=comps(Lq,Rq);targets.push({a,Lq,Rq,e,lo:w.length,hi:m.size});
}

function solve({n,sets,options,bits}){
 let U=(1n<<BigInt(n))-1n;
 const forced=[...new Set(options.filter(x=>x.length===1).flat())];
 for(const i of forced)U&=~sets[i];
 const opt=[],seen=new Set;
 for(let i=0;i<sets.length;i++){const s=sets[i]&U;if(s&&!seen.has(s)){seen.add(s);opt.push([s,i]);}}
 opt.sort((a,b)=>pop(b[0])-pop(a[0]));
 const C=[];
 for(const x of opt)if(!C.some(y=>(x[0]&y[0])===x[0]))C.push(x);
 const F=Array.from({length:n},()=>[]);
 for(let i=0;i<C.length;i++)for(const e of bits(C[i][0]))F[e].push(i);
 // Residual components by co-coverable cells.
 let left=U,P=[];
 while(left){
  let block=left&-left,front=block;const touched=new Set;
  while(front){let next=0n;
   for(const e of bits(front))for(const i of F[e])if(!touched.has(i)){touched.add(i);next|=C[i][0];}
   front=next&~block;block|=front;
  }
  left&=~block;P.push(block);
 }
 let answer=forced.slice(),counts=[];
 for(const P0 of P){
  const memo=new Map([[0n,[]]]);
  function search(V){
   if(memo.has(V))return memo.get(V);
   let opts=null;
   for(const e of bits(V))if(!opts||F[e].length<opts.length)opts=F[e];
   let best=null;
   for(const i of opts){const z=[C[i][1],...search(V&~C[i][0])];if(!best||z.length<best.length)best=z;}
   memo.set(V,best);if(memo.size>300000)throw Error("search guard");
   return best;
  }
  const out=search(P0);answer.push(...out);counts.push([pop(P0),out.length,memo.size]);
 }
 if(answer.reduce((u,i)=>u|sets[i],0n)!==((1n<<BigInt(n))-1n))throw Error("cover");
 return {forced:forced.length,residue:pop(U),opt:C.length,cost:answer.length,counts,answer};
}
const rows=targets.map(({a,Lq,Rq,e,lo,hi})=>({dim:[Lq.length,Rq.length],e,lo,hi,...solve(a)}));const total=fixedRank+rows.reduce((s,x)=>s+x.cost,0);if(fixedRank!==1789||total!==2289||rows.length!==7)throw Error('total');return {fixedRank,total,rows};};return replay(2909);
```
