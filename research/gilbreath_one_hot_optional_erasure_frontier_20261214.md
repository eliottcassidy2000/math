# Shared optional-test erasure in the one-hot depth-42 wheel

The [intact prime exchange](https://github.com/eliottcassidy2000/math/commit/76a4ef1447622522ed2f49f3c744c1cb3415c5f9) has the same first binary depth, 42, at normalized gap caps 11 and 12 with at most one hot gap (digit at least 4). Keep the five mandatory prime tests 3,5,7,11,19 fully intact. Among the remaining primes, allow one **shared** cumulative offset to be unavailable for all tests; retain the original gaps for the absolute-difference fold. Offsets are numbered from zero in each window. An optional test may instead be guaranteed to see certain relative slots.

**Unprotected cutoff.** Testing every optional prime, the first depth that guarantees a binary apex changes from 42 to **44 at both caps**. The exact number of bad words passing the five intact tests, and of those that can evade all optional tests with one hidden site, is:

| cap | depth 42 | depth 43 | depth 44 |
|---|---|---|---|
| 11 | 72 / 2 | 100 / 2 | 18 / 0 |
| 12 | 104 / 2 | 142 / 2 | 26 / 0 |

At depth 43 a cap-11 witness is `220212b0101232123222123102132131202210123210`, with only site 25 hidden. Both optional vetoes, 13 and 17, lose their only reading in one class. This is a residue-test witness, not a realization by consecutive primes. The failure propagates to at least one ancestor at each earlier depth; any child keeps the same one erased site or has no erasure if it excludes that site.

**Protection versus the number of optional primes at depth 42.** The Pareto frontiers below use cardinality of the optional test bank and cardinality of the protected relative slots. Banks that already fail without an erasure are excluded.

| cap | optimal optional bank | exactly the slots that must be protected |
|---|---|---|
| 11 | {13} | 18, 25 |
| 12 | {13} | 1, 2, 3, 10, 17, 18, 25, 26, 33, 40, 41, 42 |
| 12 | {13,23} | 2, 18, 25, 41 |
| 12 | {13,17,23} | 18, 25 |

No additional prime can replace either of the two central protected slots: the same word and its reverse evade the entire optional wheel when slot 18 or 25, respectively, is hidden. Conversely these two suffice with the displayed banks. The four new depth-42 words exhausting exactly {13,23} are **not themselves** vulnerable when both primes are read: at 13 their vulnerable singleton is slot 42 (or slot 1 in reverse), and at 23 neither of those respective slots is a singleton. This is why independently charging one erasure at each prime would give a different result.

## Exact decision and replay

For each bad word use the intact five tests to prune the prefix/suffix parent tree, as in the cited replay. The parent rule uses at least one nonbinary parent, choosing left when both parents qualify. Residue admissibility of a word implies that of its subwords under the intact tests. At each recorded depth rebuild the cumulative offsets; a prime cannot veto after a single erasure iff it previously missed a class or the erased slot was alone in its class. Intersect the singleton slot sets across the selected vetoes. The resulting intersection is precisely which slots must be protected for that word. The union across words is therefore both necessary and sufficient. All odd primes through 43 other than the five mandatory tests are considered; there are at most 46 offsets, too few to exhaust a larger prime. The replay uses the intact parent scan from the cited proof with an observation hook at each of the three target depths. It then enumerates all 256 optional banks and compares both resource counts.

This extends the [shared-offset scan for other quotas](https://github.com/eliottcassidy2000/math/commit/f252fe20461cb978b53887aae33335e8ef1627a5), but the five mandatory tests here are protected throughout, unlike that scan. Structurally the compulsory slots play the role of [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): attaching more tests can remove a slot from the shared failure set, but cannot remove a slot from a word on which every available veto has that same witness. The result is limited to this capped one-hot model with an explicit observation protocol.

```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37,41,43].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w>=43)onHit(txt);
 if(w===W)return;
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}

const hard=[3,5,7,11,19], opt=[13,17,23,29,31,37,41,43], res=[];
function extra(w){
 let a=[0];for(let x of w)a.push(a.at(-1)+1+parseInt(x,16));
 return opt.flatMap(p=>{
  let s=Array.from({length:p},()=>[]);
  a.forEach((v,i)=>s[v%p].push(i));return s.every(u=>u.length)?[[p,s.filter(v=>v.length===1).flat()]]:[];
 });
}

const rows=Array.from({length:2},()=>Array.from({length:3},()=>({hits:0,escape:0})));
let U=Array.from({length:2},()=>Array.from({length:256},()=>({miss:0, sites:new Set()})));
scan(12,1,44,hard,w=>{
  let d=w.length-1;
  const X=extra(w);
  for(let h of (w.includes('c')?[1]:[0,1])){
    const row=rows[h][d-42];row.hits++;
    const places=X.length?X[0][1].filter(i=>X.every(([,S])=>S.includes(i))):[0];
    if(places.length)row.escape++;
    if(d!==42)continue;
    for(let b=0;b<256;b++){
      const h0=U[h][b], A=X.filter(([p])=>b>>opt.indexOf(p)&1);
      if(!A.length){h0.miss++;continue;}
      for(let i of A[0][1])if(A.every(([,S])=>S.includes(i)))h0.sites.add(i);
    }
  }
});
const want=[
 [[13,[18,25]]],
 [[13,[1,2,3,10,17,18,25,26,33,40,41,42]],
  [13*256+23,[2,18,25,41]], [13*256*256+17*256+23,[18,25]]]
];
for(let h=0;h<2;h++){
 const A=U[h].flatMap((z,b)=>z.miss?[]:[{S:[...z.sites].sort((a,b)=>a-b),P:opt.filter((_,i)=>b>>i&1)}]);
 const frontier=A.filter(a=>!A.some(b=>b.P.length<=a.P.length&&b.S.length<=a.S.length&&(b.P.length<a.P.length||b.S.length<a.S.length)));
 const f=frontier.map(({P,S})=>[P.reduce((x,y)=>256*x+y,0),S]);
 if(JSON.stringify(f)!==JSON.stringify(want[h]))throw Error(JSON.stringify(f));
}
const wantRows=[[[72,2],[100,2],[18,0]],[[104,2],[142,2],[26,0]]];
if(JSON.stringify(rows.map(x=>x.map(y=>[y.hits,y.escape])))!==JSON.stringify(wantRows))throw Error(JSON.stringify(rows));
console.log(rows);

```
