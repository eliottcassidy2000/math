# One physical indexed bit guarantees peak width at most 1490

In the [2909 peak window](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) with endpoints at ranks 967754 and 968226, read bit 2 of rank **968194** (the extra bit from modulo 4 to modulo 8). Its four compatible values before the read are 14,957,759; 14,957,771; 14,957,827; 14,957,863. The true value is the last. Both answer branches now improve on the 2359 baseline.

| bit | retained values | peak width | peak row | agreement row |
|---|---|---:|---:|---:|
|0|14,957,771 and 14,957,827|1490|19|139|
|1|14,957,759 and 14,957,863|1253|18|112|

Use the exact filtered arithmetic language, trim backward before folding, and use bidirectional structural mode 2 to stability at every step. This is a worst-answer guarantee, unlike [the different bit giving 297 only on the observed branch](https://github.com/eliottcassidy2000/math/blob/8c2d8b6e36394b41125b0450f5e1b5c0f7ca10aa/research/gilbreath-peak-bit-knowing-both-answers.md). It is not a claim about the minimum width of an arbitrary representation or about the unobserved rest of the million-gap tape.

Replace the final loop of the linked 2909 code starting at `let worst=null` with:

```js

const rank=968194,candidates=[];
for(let j=E[rank];j<=L[rank];j++)if(!((C[j]^P[rank])&2))candidates.push(C[j]);
function measure(bit){
 let G=[[[]]],ids=new Map([[E[967754],0]]);
 for(let i=967755;i<=968226;i++){const rows=G.at(-1),next=[],to=new Map();for(const [j,id] of ids)
  for(let y=Math.max(j+1,E[i]);y<=L[i];y++)if(!((C[y]^P[i])&2)&&(i!==rank||((C[y]>>2)&1)===bit)){if(!to.has(y)){to.set(y,next.length);next.push([]);}rows[id].push([(C[y]-C[j])/2,to.get(y)]);}
  G.push(next);ids=to;
 }
 let idx=G.at(-1).map((_,i)=>i);
 for(let k=G.length-2;k>=0;k--){const nr=[],next=[];for(const r of G[k]){const a=r.filter(([,i])=>idx[i]>=0).map(([v,i])=>[v,idx[i]]);next.push(a.length?nr.length:-1);if(a.length)nr.push(a);}G[k]=nr;idx=next;}
 G=reduce(G,2);let peak=0,row=0,kt=-1;
 while(true){const w=count(G).width;if(w>peak){peak=w;kt=row;}if(singleton(G))return {bit,peak,kt,row};G=reduce(foldNFA(G,60000),2);row++;}
}
return {rank,candidates,branches:[measure(0),measure(1)],actual:P[rank]};};
console.log(replay(2909));
```

## Exhaustive one-bit optimum for this replay

The window has 68 ambiguous ranks and 147 distinct nonconstant one-digit partitions up to exchanging answers (deduplicated within each rank). Bits 0 and 1 are supplied, and bits 24 and above vanish on the entire fixture. The endpoints and forced ranks are constant. Enumerate all 147 partitions and start each branch with the exact trimmed arithmetic graph. A branch whose width reaches the current incumbent already certifies that this bit cannot beat the incumbent, so no later fold is needed for that bit. Both branches of any strict improvement are checked all the way to agreement. The replay runs 182 branch tests and certifies **1490 as the minimum possible maximum over answers**, with bit 2 of rank 968194 attaining it. Ties were not enumerated. This optimum refers to the stated structural reduction algorithm, not the minimum across arbitrary NFAs for every branch.

As an alternative to the short two-branch replay, replace the same portion of the 2909 source with the following exhaustive search:

```js

function measured(l,h,rank,bit,ans){
 let G=[[[]]],ids=new Map([[E[l],0]]);
 for(let i=l+1;i<=h;i++){const rows=G.at(-1),next=[],to=new Map();for(const [j,id] of ids)
  for(let y=Math.max(j+1,E[i]);y<=L[i];y++)if(!((C[y]^P[i])&2)&&(i!==rank||((C[y]>>bit)&1)===ans)){if(!to.has(y)){to.set(y,next.length);next.push([]);}rows[id].push([(C[y]-C[j])/2,to.get(y)]);}
  G.push(next);ids=to;
 }
 let ids2=G.at(-1).map((_,i)=>i);
 for(let k=G.length-2;k>=0;k--){const nr=[],idx=[];for(const r of G[k]){let a=r.filter(([,i])=>ids2[i]>=0).map(([v,i])=>[v,ids2[i]]);idx.push(a.length?nr.length:-1);if(a.length)nr.push(a);}G[k]=nr;ids2=idx;}
 return G;
}
function runBound(rank,bit,ans,bound){let G=reduce(measured(967754,968226,rank,bit,ans),2),best=0;
 for(let t=0;;t++){best=Math.max(best,count(G).width);if(best>=bound)return {over:true,best,t};if(singleton(G))return {best,t};if(t===216)throw Error("horizon");G=reduce(foldNFA(G,60000),2);}
}
let options=[];
for(let i=967755;i<968226;i++){let S=[];for(let j=E[i];j<=L[i];j++)if(!((C[j]^P[i])&2))S.push(C[j]);if(S.length<2)continue;let seen=new Set();
for(let k=2;k<24;k++){const v=S.map(v=>(v>>k)&1).join("");if(!v.includes("0")||!v.includes("1"))continue;const w=v[0]==="0"?v:v.replace(/[01]/g,c=>c==="0"?"1":"0");if(seen.has(w))continue;seen.add(w);options.push([i,k,v, v.replace(/0/g,"").length]);}}
options.sort((a,b)=>Math.abs(a[0]-968194)-Math.abs(b[0]-968194)||Math.abs(a[3]-a[2].length/2)-Math.abs(b[3]-b[2].length/2));
let best=2352, wins=[],done=[],last=null;
for(const [i,k,v,u] of options){const b0=u>=v.length/2?1:0,ans=runBound(i,k,b0,best);done.push([i,k,b0,ans]);if(ans.over)continue;const other=runBound(i,k,1-b0,best);done.push([i,k,1-b0,other]);if(other.over)continue;best=Math.max(ans.best,other.best);wins.push([i,k,v,ans,other,best]);last=[i,k,v];}
return {options:options.length,best,wins,last,branchTests:done.length,done};};
const cert=replay(2909); console.log(cert.options,cert.branchTests,cert.best,cert.wins);
```
