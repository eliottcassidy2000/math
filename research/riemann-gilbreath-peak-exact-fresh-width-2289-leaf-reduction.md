# Exactly 2289 fresh states at the 2909 wheel peak

The [complete peak mask board](https://github.com/eliottcassidy2000/math/blob/6a3391cef27d844a76f79693b617077834ffeab1/research/riemann-gilbreath-peak-exact-merge-2351-fresh-2281-2294.md) admits an exact leaf reduction. If a left leaf has unique right neighbor v, any rectangle covering that edge has only v on its right shore. Enlarge this rectangle to the full star at v. Deleting v and its incident edges leaves the other rectangles valid after trimming v. Conversely add the star back to any cover of the smaller graph. The optimum is exactly one plus the smaller optimum. The symmetric rule applies to right leaves.

The leaf edge is also compatible with every future choice for a fooling set: any later edge has both its vertices still present at this step and avoids v, so one cross cell is absent in the original board. The same argument applies within each later component. This builds matching upper and lower certificates, not just a vertex-cover heuristic.

On the actual 2630 by 2375 board with 4459 positive cells, processing degree-one vertices in queue order forces **2282** stars. Exactly five tiny cores remain:

| left | right | edges | minimum rectangles | fooling set |
|---:|---:|---:|---:|---:|
|3|3|7|2|2|
|3|2|6|1|1|
|3|4|10|2|2|
|2|2|4|1|1|
|2|2|4|1|1|

The core calculation is exhaustive over subsets of each shore and a cover DP on at most ten edges. Adding the cores gives exact fresh width **2289**, versus 2351 for old-state merging and 2359 for the starting NFA. This saves 70 at the specified cut only; neighboring layers may grow if the new rectangles must be implemented. No wheel reduction follows.

Replay: replace the final window loop in the [2909 source](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) beginning at `let worst=null` with:

```js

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


let f=0,cores=[];
const g=[...Rleft.map(r=>new Set(r.map(i=>i+Rleft.length))),...Rright.map(r=>new Set(r))];
let todo=[];for(let i=0;i<g.length;i++)if(g[i].size===1)todo.push(i);
for(let a0=0;a0<todo.length;a0++){const i=todo[a0];if(g[i].size!==1)continue;const j=g[i].values().next().value;f++;for(const k of g[j]){g[k].delete(j);if(g[k].size===1)todo.push(k);}g[j].clear();}
let seen=new Set();
for(let i=0;i<g.length;i++)if(g[i].size&&!seen.has(i)){let a=[i];seen.add(i);for(let h=0;h<a.length;h++)for(const j of g[a[h]])if(!seen.has(j)){a.push(j);seen.add(j);}cores.push(a);}


function corecomp(S){
 const U=S.filter(i=>i<Rleft.length),V=S.filter(i=>i>=Rleft.length),E=[];
 for(const i of U)for(const j of g[i])E.push([i,j]);
 const all=(1<<E.length)-1,rect=new Set();
 for(let s=1;s<(1<<U.length);s++)for(let t=1;t<(1<<V.length);t++){
  const A=U.filter((_,i)=>s>>i&1),B=V.filter((_,i)=>t>>i&1);
  if(A.every(i=>B.every(j=>g[i].has(j))))rect.add(E.reduce((x,[i,j],k)=>x|((A.includes(i)&&B.includes(j))?1<<k:0),0));
 }
 const dp=new Int16Array(all+1).fill(99);dp[0]=0;
 for(let i=0;i<all;i++)for(const j of rect)dp[i|j]=Math.min(dp[i|j],dp[i]+1);
 let fool=0;
 for(let s=1;s<=all;s++){
  const T=E.filter((_,i)=>s>>i&1);
  if(T.every(([i,j],x)=>T.every(([k,l],y)=>x===y||!g[i].has(l)||!g[k].has(j))))fool=Math.max(fool,T.length);
 }
 return {U:U.length,V:V.length,E:E.length,rank:dp[all],fool};
}
const out=cores.map(corecomp);
return {f,out,rank:f+out.reduce((a,b)=>a+b.rank,0),fool:f+out.reduce((a,b)=>a+b.fool,0)};};
console.log(replay(2909));
```
