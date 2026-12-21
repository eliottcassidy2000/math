# 2301 states with the two neighboring layers unchanged

At the [2909-wheel peak cut](https://github.com/eliottcassidy2000/math/blob/4bc9675b5c32ab495f7751b7cc648e104a6cfba8/research/riemann-gilbreath-peak-exact-fresh-width-2289-leaf-reduction.md), the unrestricted fresh cost is 2289, the merge-only cost is 2351, and the original cut has 2359 states. The [single-incidence compiler](https://github.com/eliottcassidy2000/math/blob/60dac25212ef42d306ed89173b5874443db0bd50/research/shannon-gilbreath-single-incidence-rewire-nine-states.md) gives an explicit 2301-state construction fixing both neighboring layers.

An incidence atom is a neighboring state and boundary label. Enumerate predecessor masks and one-letter extensions; group by the resulting cut mask, but retain every available atom profile in that group. To realize a selection of whole cut-mask classes, an atom is safe iff its support is contained in the selection. The selection is realizable iff each of its profiles can use at least one safe atom. Reverse the graph to test the other shore.

Of the 2289 unrestricted star-peel rectangles, 2235 pass on both shores (43 fail left, 12 fail right, one fails both). Their union leaves 168 cells. Fill using original port rectangles or atom-realizable substars centered at realizable singleton classes. Deduplicate and discard dominated footprints on the 168 cells, decompose the cover problem, and minimize. The restricted filler bank needs exactly 66 extra rectangles. The total 2301 is an upper bound for the general incidence-only model, not a lower bound; this is a local cut, not an eventual global peak.

Replay: replace the last window loop of the [2909 source](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) starting at `let worst=null` with:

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
let lv=new Set(),rv=new Set(),parts=[],lower=0,upper=0,rigid=0,starDummy=0,W=[],stats={};
for(let i=0;i<la.length;i++)if(!lv.has(i)){let l=[i],r=[];lv.add(i);let x=0,y=0;while(x<l.length||y<r.length){while(x<l.length)for(const j of Rleft[l[x++]])if(!rv.has(j)){rv.add(j);r.push(j);}while(y<r.length)for(const j of Rright[r[y++]])if(!lv.has(j)){lv.add(j);l.push(j);}}
 const ec=l.reduce((s,i)=>s+Rleft[i].length,0),key=l.length+","+r.length+","+ec;stats[key]=(stats[key]||0)+1;parts.push([l,r,ec]);if(l.length===1&&r.length===1)rigid++;if(Math.min(l.length,r.length)===1)starDummy++;
}


let f=0,cores=[],cover=[];
const g=[...Rleft.map(r=>new Set(r.map(i=>i+Rleft.length))),...Rright.map(r=>new Set(r))];
let todo=[];for(let i=0;i<g.length;i++)if(g[i].size===1)todo.push(i);
for(let a0=0;a0<todo.length;a0++){const i=todo[a0];if(g[i].size!==1)continue;const j=g[i].values().next().value;f++;cover.push(j<Rleft.length?[[j],[...g[j]].map(i=>i-Rleft.length)]:[[...g[j]],[j-Rleft.length]]);for(const k of g[j]){g[k].delete(j);if(g[k].size===1)todo.push(k);}g[j].clear();}
let seen=new Set();
for(let i=0;i<g.length;i++)if(g[i].size&&!seen.has(i)){let a=[i];seen.add(i);for(let h=0;h<a.length;h++)for(const j of g[a[h]])if(!seen.has(j)){a.push(j);seen.add(j);}cores.push(a);}


function corecomp(S){
 const U=S.filter(i=>i<Rleft.length),V=S.filter(i=>i>=Rleft.length),edgesSmall=[];
 for(const i of U)for(const j of g[i])edgesSmall.push([i,j]);
 const all=(1<<edgesSmall.length)-1,rect=new Map();
 for(let s=1;s<(1<<U.length);s++)for(let t=1;t<(1<<V.length);t++){
  const A=U.filter((_,i)=>s>>i&1),B=V.filter((_,i)=>t>>i&1);
  if(A.every(i=>B.every(j=>g[i].has(j))))rect.set(edgesSmall.reduce((x,[i,j],k)=>x|((A.includes(i)&&B.includes(j))?1<<k:0),0),[A,B.map(i=>i-Rleft.length)]);
 }
 const dp=new Int16Array(all+1).fill(99);dp[0]=0;const back=Array(all+1);
 for(let i=0;i<all;i++)for(const j of rect.keys())if(dp[i|j]>dp[i]+1){dp[i|j]=dp[i]+1;back[i|j]=[i,j];}for(let j=all;j;){const [prev,t]=back[j];cover.push(rect.get(t));j=prev;}
 let fool=0;
 for(let s=1;s<=all;s++){
  const T=edgesSmall.filter((_,i)=>s>>i&1);
  if(T.every(([i,j],x)=>T.every(([k,l],y)=>x===y||!g[i].has(l)||!g[k].has(j))))fool=Math.max(fool,T.length);
 }
 return {U:U.length,V:V.length,edgesSmall:edgesSmall.length,rank:dp[all],fool};
}
const out=cores.map(corecomp);

function atomShore(K,c,bank){
 const index=new Map(bank.map((s,i)=>[s.join(","),i]));
 const before=masks(K.slice(0,c),20000)[c-1];
 const atoms=new Map(),prof=bank.map(()=>[]),supp=[];
 for(const S of before){const m0=new Map();
  for(const i of S)for(const [v,j] of K[c-1][i]){
   if(!m0.has(v))m0.set(v,[new Set(),new Set()]);
   const row=m0.get(v),name=i+","+v;
   if(!atoms.has(name)){atoms.set(name,supp.length);supp.push(new Set());}
   row[0].add(j);row[1].add(atoms.get(name));
  }
  for(const [T,I] of m0.values()){
   const j=index.get([...T].sort((a,b)=>a-b).join(","));
   if(j===undefined)throw Error("map");prof[j].push([...I]);for(const i of I)supp[i].add(j);
  }
 }
 function usable(B){let mark=new Set(B);
  return B.every(j=>prof[j].every(I=>I.some(i=>[...supp[i]].every(l=>mark.has(l)))));
 }
 function closed(B){let mark=new Set(B);return B.filter(j=>prof[j].every(I=>I.some(i=>[...supp[i]].every(l=>mark.has(l)))));}
 return {usable,closed,count:atoms.size,solo:prof.filter((_,i)=>usable([i])).length};
}
const A=atomShore(G,k,AA),Bshore=atomShore(R,G.length-1-k,BB),bad=[0,0,0],ex=[];
for(const [L,J] of cover){
 const a=A.usable(L),b=Bshore.usable(J);
 if(!a)bad[0]++;if(!b)bad[1]++;if(!a||!b){bad[2]++;if(ex.length<10)ex.push([L,J,a,b]);}
}

const edgesSmall=[];for(let i=0;i<Rleft.length;i++)for(const j of Rleft[i])edgesSmall.push([i,j]);
const ids=new Map(edgesSmall.map(([i,j],k)=>[i+","+j,k])),bitsE=edgesSmall.map((_,k)=>1n<<BigInt(k)),allE=(1n<<BigInt(edgesSmall.length))-1n;
function rectangle(L,J){let out=0n;for(const i of L)for(const j of J){const k=ids.get(i+","+j);if(k===undefined)throw Error("illegal rectangle");out|=bitsE[k];}return out;}
const newC=cover.filter(([L,J])=>A.usable(L)&&Bshore.usable(J)).map(([L,J])=>rectangle(L,J));
const oldL=Array.from({length:Wcut},()=>[]),oldR=Array.from({length:Wcut},()=>[]);
for(let i=0;i<AA.length;i++)for(const j of AA[i])oldL[j].push(i);
for(let i=0;i<BB.length;i++)for(const j of BB[i])oldR[j].push(i);
const old=oldL.map((L,i)=>rectangle(L,oldR[i]));
const localStars=[];
for(let i=0;i<Rleft.length;i++)if(A.usable([i])){const J=Bshore.closed(Rleft[i]);if(J.length)localStars.push(rectangle([i],J));}
for(let j=0;j<Rright.length;j++)if(Bshore.usable([j])){const L=A.closed(Rright[j]);if(L.length)localStars.push(rectangle(L,[j]));}
const pc=m=>{const s=m.toString(16);let n=0;for(let i=0;i<s.length;i++)n+=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4][parseInt(s[i],16)];return n;};

function extend(start,base){let rem=allE;for(const m of start)rem&=~m;const needed=pc(rem);
 let choices=[...new Set(base.map(m=>m&rem).filter(Boolean))];
 choices=choices.filter((a,i)=>!choices.some((b,j)=>i!==j&&(a&b)===a));
 const Q=bitsE.filter(b=>b&rem),idx=new Map(Q.map((q,i)=>[q,i])),bs=Q.map((_,i)=>1n<<BigInt(i));
 choices=choices.map(m=>Q.reduce((b,u,i)=>b|(m&u?bs[i]:0n),0n));
 let left=(1n<<BigInt(Q.length))-1n,force=0,parts=[];
 while(left){
  const q0=left&-left;let p=q0;
  while(true){let pp=p;for(const c of choices)if(c&p)pp|=c;if(pp===p)break;p=pp;}
  left&=~p;const options=choices.filter(c=>c&p),memo=new Map([[0n,0]]);
  function opt(s){
   if(memo.has(s))return memo.get(s);
   let small=null;
   for(const b of bs)if(b&s){const candidates=options.filter(c=>b&c);if(small===null||candidates.length<small.length)small=candidates;if(small.length===1)break;}
   let best=Infinity;for(const c of small)best=Math.min(best,1+opt(s&~c));
   memo.set(s,best);return best;
  }
  const n=opt(p);force+=n;parts.push([pc(p),options.length,n,memo.size]);
 }
 return {needed,extra:force,total:start.length+force,parts:parts.sort((a,b)=>b[0]-a[0]).slice(0,15)};
}
return {bad,fromGood:extend(newC,old.concat(localStars)),allStars:localStars.length};};
console.log(replay(2909));
```
