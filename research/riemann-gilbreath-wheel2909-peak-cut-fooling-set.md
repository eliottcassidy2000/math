# What the width-2359 Gilbreath cut remembers

In the [two-anchor 2909 replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), consider the worst-width raw window [967754,968226]. Alternate structural quotients to stability (mode 2) before and after each fold. The peak remains 2359, at row 19; its first width-2359 cut follows 437 letters of that row.

Sampling 256 paths of the reduced row-19 graph gave 205 distinct accepted words. Exact labeled path counts, computed independently of the sampled path:
 
| Paths accepting the same word | distinct sampled words |
|---|---:|
| 1 | 58 |
| 2 | 35 |
| 3 or more | 112 |

The maximum among these samples is 210. This is a path-biased sample, not an estimate for uniform words. But it excludes the universal 1- or 2-ambiguity hypothesis for the graph as presented.

There is also genuine memory: the sampled words contain a 22-element fooling set at cut 437. Split each accepted word into its prefix/suffix pair. For any two selected words at least one cross-concatenation is rejected. If two selected pairs used the same cut vertex in ANY exact layered NFA, both cross-concatenations would be accepted by recombining the paths there. So at least 22 states are necessary, though nothing here proves 2359 necessary or a full copied block. All missing-concatenation tests are exact mask intersections; only the selection of candidate words and greedy clique are heuristic.

As a second check, open all already available single-vertex seams independently at every row before the collapse of this same window. Count a candidate cut only when there are variable letters on both sides of it inside the current factor. At rows 0–19, there were 3011 candidate cuts. Sixteen pairs of accepted words per factor supplied disjoint-mask witnesses to 2895 of them. Across the complete replay there were 11,487 candidates and 11,215 rejected in that pass. A separate 128-mask budget in both directions found no new split in the peak window (2552 cuts not decided by that second test, before intersecting its results with those of the first). At most 116 before/at the peak remain unresolved by both tests; this does not contradict the separately certified split in a different window at row 33. Neither check lowers the wheel cutoff.

## Replay

Use the definition of replay in the linked 2909 note, and replace the run beginning with `let worst=null` and all following code with the body below, followed by `console.log(replay(2909))`. The signed compatibility graph here is a graph on accepted complete words, not a tournament or ordinary algebraic rank computation.

```js

function masks(G, cap){
 const res=Array(G.length);let cur=new Map([["0",[0]]]);res[0]=[...cur.values()];
 for(let k=0;k<G.length-1;k++){
  const nxt=new Map();let overflow=false;
  for(const S of cur.values()){
   const B=new Map();
   for(const i of S)for(const [l,j] of G[k][i]){if(!B.has(l))B.set(l,new Set());B.get(l).add(j)}
   for(const ns of B.values()){const xs=[...ns].sort((a,b)=>a-b),key=xs.join(",");nxt.set(key,xs);if(nxt.size>cap){overflow=true;break}}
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
  let p=X[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n)),q=Y[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n));
  if(p.every(x=>q.every(y=>x&y)))h.push([k,G[k].length,p.length,q.length]);
 }
 return {h,g,miss};
}

let seed=41791;function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;}
function word(G){let i=0;return G.slice(0,-1).map(L=>{let [a,j]=L[i][rnd(L[i].length)];i=j;return a});}
function pathMasks(G,w){let s=new Set([0]);let out=[1n];for(let k=0;k<w.length;k++){const a=w[k];let next=new Set();for(const i of s)for(const [b,j] of G[k][i])if(a===b)next.add(j);s=next;out.push([...s].reduce((r,i)=>r|(1n<<BigInt(i)),0n));}return out;}
function fast(G,n){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let cand=Array.from({length:Math.max(0,l-f)},(_,i)=>f+1+i),all=cand.length;
 if(!all)return [0,0,0];
 const R=reverse(G),X=[],Y=[];
 for(let i=0;i<n&&cand.length;i++){const u=word(G),v=word(G),A=pathMasks(G,u),B=pathMasks(R,v.reverse()).reverse();X.push(A);Y.push(B);
  cand=cand.filter(k=>X.every(a=>a[k]&B[k])&&Y.every(b=>A[k]&b[k]));
 }
 return [all,all-cand.length,cand.length];
}

let G=reduce(make(Z,967754,968226),2);
for(let t=0;t<19;t++)G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(x=>x.length===2359),R=reverse(G);let A=[],B=[],seen=new Set(),hist={one:0,two:0,more:0,max:"0",min:null};
function mult(G,w){let M=new Map([[0,1n]]);for(let k=0;k<w.length;k++){let T=new Map();for(const [i,n] of M)for(const [a,j] of G[k][i])if(a===w[k])T.set(j,(T.get(j)||0n)+n);M=T;}return [...M.values()].reduce((a,b)=>a+b,0n);}
for(let i=0;i<256;i++){const w=word(G),key=w.join();if(seen.has(key))continue;seen.add(key);let n=mult(G,w);hist[n===1n?"one":n===2n?"two":"more"]++;if(n>BigInt(hist.max))hist.max=""+n;if(hist.min===null||n<BigInt(hist.min))hist.min=""+n;A.push(pathMasks(G,w)[k]);B.push(pathMasks(R,w.slice().reverse())[G.length-1-k]);}
const n=A.length;let deg=Array(n).fill(0),D=Array.from({length:n},()=>new Uint8Array(n));for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(A[i]&B[j])||!(A[j]&B[i])){D[i][j]=D[j][i]=1;deg[i]++;deg[j]++;}
let best=[];for(let i=0;i<n;i++){let cand=Array.from({length:n},(_,j)=>j).filter(j=>D[i][j]),q=[i];while(cand.length){let b=-1,bs=-1;for(const j of cand){let s=cand.reduce((s,w)=>s+D[j][w],0);if(s>bs){b=j;bs=s}}q.push(b);cand=cand.filter(j=>D[b][j]);}if(q.length>best.length)best=q;}
const local=fast(G,32);
return {k,n,hist,fooling:best.length,degree:Math.max(...deg),local};};
console.log(replay(2909));
```

The separate across-row rejection census uses this replacement instead:

```js

function masks(G, cap){
 const res=Array(G.length);let cur=new Map([["0",[0]]]);res[0]=[...cur.values()];
 for(let k=0;k<G.length-1;k++){
  const nxt=new Map();let overflow=false;
  for(const S of cur.values()){
   const B=new Map();
   for(const i of S)for(const [l,j] of G[k][i]){if(!B.has(l))B.set(l,new Set());B.get(l).add(j)}
   for(const ns of B.values()){const xs=[...ns].sort((a,b)=>a-b),key=xs.join(",");nxt.set(key,xs);if(nxt.size>cap){overflow=true;break}}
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
  let p=X[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n)),q=Y[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n));
  if(p.every(x=>q.every(y=>x&y)))h.push([k,G[k].length,p.length,q.length]);
 }
 return {h,g,miss};
}

let seed=41791;function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;}
function word(G){let i=0;return G.slice(0,-1).map(L=>{let [a,j]=L[i][rnd(L[i].length)];i=j;return a});}
function pathMasks(G,w){let s=new Set([0]);let out=[1n];for(let k=0;k<w.length;k++){const a=w[k];let next=new Set();for(const i of s)for(const [b,j] of G[k][i])if(a===b)next.add(j);s=next;out.push([...s].reduce((r,i)=>r|(1n<<BigInt(i)),0n));}return out;}
function fast(G,n){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let cand=Array.from({length:Math.max(0,l-f)},(_,i)=>f+1+i),all=cand.length;
 if(!all)return [0,0,0];
 const R=reverse(G),X=[],Y=[];
 for(let i=0;i<n&&cand.length;i++){const u=word(G),v=word(G),A=pathMasks(G,u),B=pathMasks(R,v.reverse()).reverse();X.push(A);Y.push(B);
  cand=cand.filter(k=>X.every(a=>a[k]&B[k])&&Y.every(b=>A[k]&b[k]));
 }
 return [all,all-cand.length,cand.length];
}
let stats=[0,0,0,0,0],early=[0,0,0,0,0],left=[];
let l=967754,h=968226,G=reduce(make(Z,l,h),2),results=[],peaks=[0,0],splits=[],maxLeft=0,other=0;
for(let t=0;!singleton(G);t++){
 const p=count(G).width;if(p>peaks[0])peaks=[p,t];
 let lo=0;
 for(let hi=1;hi<G.length;hi++)if(G[hi].length===1){
   if(hi-lo>1){
     const F=G.slice(lo,hi).concat([[[]]]),a=fast(F,16),r=a[2]?check(F,128):{h:[],miss:0};const row=[a[0],a[1],a[2],r.miss,r.h.length];
     for(let i=0;i<5;i++){stats[i]+=row[i];if(t<=19)early[i]+=row[i];}
     if(r.miss&&left.length<10)left.push([t,lo,hi,...row]);
   }lo=hi;
 }
 G=reduce(foldNFA(G,60000),2);
}
return {peaks,stats,early,left};};
console.log(replay(2909));
```
