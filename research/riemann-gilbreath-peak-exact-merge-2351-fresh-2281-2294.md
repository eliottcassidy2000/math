# Complete peak-cut masks: exact merge 2351, fresh width 2281–2294

At row 19, cut 437 of the [2909 wheel peak window](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), full subset sweeps on the two shores actually fit. There are 2630 distinct reachable prefix masks and 2375 distinct supporting suffix masks. Deduplicating language words with the same mask preserves both the old-state conflict graph and the fresh-state Boolean rank: identical rows and columns can be copied back to inflate any rectangle cover unchanged.

- The old-state conflict graph has 2,781,252 edges. The replay constructs a proper 2351-coloring and a 2351-clique. By the [conflict law](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), **2351 is exact** when all existing states must be retained modulo merging. There are 2344 singleton color classes; the largest class has three states. This does not price deleting or copying old states.
- The mask compatibility board has only 4459 positive cells. It splits into 1635 connected bipartite components, including 1521 isolated edges; any rectangle stays inside one component. In each component maximum matching gives a star-cover upper bound by König's theorem. Filter its matching by incompatibility of two edges sharing a rectangle (equivalently, their cross edges do not both exist). The resulting submatching is an exact fooling set, and these sets can be combined across components. This proves **2281 ≤ fresh width ≤ 2294**, improving the [state-addressed 2215 lower bound](https://github.com/eliottcassidy2000/math/blob/7d20552ce810f111aed4adcae6f3c2de9388c691/research/gauss-gilbreath-peak-cut-state-addressed-fooling-set.md).
- The largest component has 779 prefix masks, 509 suffix masks, 2345 positive cells, and bounds 454–460. The next largest has bounds 13–15. Of all components, 1622 have no four-cycle, so there every biclique is a star and matching is already exact. The direct matching/fooling comparison proves exactness for 1628 components; only seven contribute to the thirteen-state gap.

Thus one cut has substantial unavoidable memory but genuinely benefits from replacing states rather than merely merging them. Rebuilding may enlarge neighboring layers, and the result does not lower the replay's global peak or the wheel cutoff.

## Replay

Replace the body of the linked cutoff replay beginning at `let worst=null` with either block below. Both use the original sieve, make, reverse, fold and reduce definitions. All exact nonempty masks are propagated; the 20,000 guard is not reached at this cut. The color and clique certificates are constructed rather than obtained by optimization software.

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


let G=reduce(make(Z,967754,968226),2);for(let t=0;t<19;t++)G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(x=>x.length===2359),R=reverse(G),Wcut=G[k].length;
const bits=Array.from({length:Wcut},(_,i)=>1n<<BigInt(i));
const wrap=A=>A.map(list=>list.reduce((x,i)=>x|bits[i],0n));
const AA=masks(G.slice(0,k+1),20000)[k],BB=masks(R.slice(0,G.length-k),20000)[G.length-1-k],B=wrap(BB);
if(!AA||!BB)throw Error("mask cap");
const adj=Array(Wcut).fill(0n);let missing=0;
for(let i=0;i<AA.length;i++){let a=wrap([AA[i]])[0],X=0n;for(const b of B)if(!(a&b)){X|=b;missing++;}for(const j of AA[i])adj[j]|=X;}
const A2=adj.map(x=>[...x.toString(2)].reverse().join("")),nb=Array.from({length:Wcut},()=>[]);let edges=0;
for(let i=0;i<Wcut;i++)for(let j=0;j<i;j++)if(A2[i][j]==="1"||A2[j][i]==="1"){nb[i].push(j);nb[j].push(i);edges++;}
const D=nb.map(x=>x.length),conf=nb.map(x=>x.reduce((u,i)=>u|bits[i],0n));
const order=[...D.keys()].sort((a,b)=>D[b]-D[a]);
let classes=[],c=new Int32Array(Wcut).fill(-1),sat=Array.from({length:Wcut},()=>new Set());
for(let u=0;u<Wcut;u++){let i=-1;for(let j=0;j<Wcut;j++)if(c[j]<0&&(i<0||sat[j].size>sat[i].size||sat[j].size===sat[i].size&&D[j]>D[i]))i=j;
 let v=0;while(sat[i].has(v))v++;c[i]=v;classes[v]=(classes[v]??0n)|bits[i];for(const j of nb[i])if(c[j]<0)sat[j].add(v);
}
for(let i=0;i<Wcut;i++)if(conf[i]&classes[c[i]])throw Error("bad coloring");
let clq=[];
for(const i of order.slice(0,24)){let r=[i],avail=conf[i];while(avail){const j=order.find(j=>avail&bits[j]);r.push(j);avail&=conf[j];}if(r.length>clq.length)clq=r;}
const size=classes.map(s=>s.toString(2).replace(/0/g,"").length);
return {k,a:AA.length,b:BB.length,Wcut,missing,edges,colors:classes.length,clique:clq.length,maxClass:Math.max(...size),singletons:size.filter(x=>x===1).length};};
console.log(replay(2909));
```

For the fresh-width interval:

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

let matching=0,lo=0,up=0,noSquare=0,tight=0,detail=[];
for(const [Lq,Rq,e] of parts){
 const m=new Map;
 function aug(i,seen){for(const j of Rleft[i])if(!seen.has(j)){seen.add(j);if(!m.has(j)||aug(m.get(j),seen)){m.set(j,i);return true;}}return false;}
 for(const i of Lq)aug(i,new Set());
 const Q=[...m].map(([j,i])=>[i,j]),has=new Map(Lq.map(i=>[i,new Set(Rleft[i])]));
 const d=Q.map(([i,j])=>Q.filter(([k,l])=>k!==i&&has.get(i).has(l)&&has.get(k).has(j)).length);
 let w=[];for(const i of [...d.keys()].sort((i,j)=>d[i]-d[j])){const [p,q]=Q[i];if(w.every(j=>!has.get(p).has(Q[j][1])||!has.get(Q[j][0]).has(q)))w.push(i);}
 let square=false;
 for(let i=0;i<Lq.length&&!square;i++)for(let j=0;j<i&&!square;j++){let c=0;for(const t of Rleft[Lq[i]])if(has.get(Lq[j]).has(t)&&++c===2){square=true;break;}}
 if(!square)noSquare++;
 lo+=w.length;up+=m.size;matching+=m.size;if(w.length===m.size)tight++;
 if(e>10)detail.push([Lq.length,Rq.length,e,w.length,m.size,square]);
}
return {tot,noSquare,tight,lo,up,detail:detail.sort((x,y)=>y[2]-x[2])};};
console.log(replay(2909));
```
