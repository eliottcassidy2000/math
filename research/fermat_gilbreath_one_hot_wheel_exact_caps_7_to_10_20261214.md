# One hot gap: exact binary cutoffs and indispensable wheel primes for caps 7–10

A normalized raw gap is (p_(i+1)-p_i)/2−1. A hot gap is at least 4. Assume all digits are at most H and at most one digit is hot in the window. The first binary depth under all-prime admissibility, and the exact smallest allowed set of wheel factors (among arbitrary prime sets), are:

| H | Depth | Every sufficient wheel must contain, and can use just |
|---:|---:|:---|
| 7 | 26 | 3,5,7,11,13,17 |
| 8 | 26 | 3,5,7,11,13,17 |
| 9 | 30 | 3,5,7,11,13 |
| 10 | 37 | 3,5,7,11,13,19 |

At H=10, **19 is indispensable but 17 is not**, even if arbitrarily many larger primes are available. The cap-ten sole-19 witness is `22021312310213212223210123210a02120210`, where a=10. Each of the other five primes has its own singleton exhaustion in the replay. The preceding depth is attained by the fully admissible bad word `1223131232213212223210123210a02120212` with apex 2. The corresponding earlier cap predecessors are `32131231313212232221202107` (H=7), `22122022212322132131232108` (H=8), and `223212202221231012321922122322` (H=9); each is fully admissible and has apex 2.

These are residue-compatible words, not claimed actual runs of consecutive primes. The local cooling implication applies to genuine prime windows when the gaps and hot quota hold. The global quota is not necessary: for each H the entire capped strip cools by the displayed depth if every two neighboring hot sites have index distance at least depth+1. Every window of that width then has at most one hot site, and higher cells are differences of binary cells. This is not a general bound on prime gaps or on the prime-3 apex.

## Proof and replay

The exhaustive tree follows [Hadamard's quota search](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) with a separate implementation and explicit exhausted-prime checks. Generate all width-five seeds by appending with only cap/quota/wheel pruning. Every wider bad child has at least one bad endpoint-deletion parent, since a difference of two bits is a bit. Put each child under its left interval when that parent is bad, and under the right interval otherwise. The penultimate entry on a prepend decides this ownership, so each eligible word is visited once. Wheel admissibility passes to all subwords. At the target depth the four listed one-hot wheels have zero bad leaves (13,166; 43,038; 69,897; 164,201 total visited nodes respectively). Necessity is proved by a verified bad word exhausting precisely one tested prime, and no larger prime can veto it by pigeonhole.

The same replay independently verifies [Lagrange's concurrent two-hot wheel classification](https://github.com/eliottcassidy2000/math/commit/9d72eaa268978f26386983ba44af65e6ffd75730). The 5,092 and 5,810 surviving leaves after the mandatory four tests are audited by literal triangle and offset arithmetic. This is not presented as a second priority claim for that part.

```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w===W){onHit(txt);return;}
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
const singleton=[[3,"000301103213114400030330303313022203033"],[5,"202122013132131202212223131013104021802"],[7,"012021012322212021201322212021024322812"],[23,"010132122322212021087012310123222123101"]];
const edges=[[[11,13],"321021232101321312322120210750123212232"],[[13,17],"313210123213123210132122232101202108402"],[[11,17],"212322132120123210132107801321012321021"],[[11,19],"321232120123210132197013212223221232101"]];
function check(w,P,H,K,D){
 const a=actual(w);if(w.length!==D+1||[...w].some(x=>parseInt(x,16)>H)||[...w].filter(x=>parseInt(x,16)>=4).length>K||a[0]<2||String(a[1])!==String(P))throw Error(JSON.stringify([w,a,P]));
}
for(const [p,w] of singleton)check(w,[p],8,2,38);
for(const [e,w] of edges)check(w,e,e.includes(19)?9:8,2,38);
const out=[];
for(const [H,total] of [[8,5092],[9,5810]]){
 const P=[3,5,7,23], req=edges.slice(0,H===8?3:4).map(e=>e[0]), g={};
 const a=scan(H,2,38,P,w=>{
  const [ap,ex]=actual(w);if(ap<2||!req.some(E=>E.every(x=>ex.includes(x))))throw Error(w);
  g[ex]=(g[ex]||0)+1;
 });
 if(a.hist[38]!==total)throw Error('shape count');
 out.push({H,K:2,total,visits:a.visits,g});
}
const singles=[
[7,26,[3,5,7,11,13,17],["340001000333103332202102031","401022120212021222322212223","122040123210123212220210101","202131231313213123221202107","213123101013212232210132107","321312321232122232101202107"]],
[8,26,[3,5,7,11,13,17],["340001000333103332202102031","401022120212021222322212223","122040123210123212220210101","202131231313213123221202107","321312321013212232221202108","321312321232122232101202107"]],
[9,30,[3,5,7,11,13],["1200230003222322340001000122030","2021222324012021022122232221220","3210212021222313120221922132210","2122231021231201321201322191010","1223213123101013212232210132108"]]
];
for(const [H,D,P,W] of singles){P.forEach((p,i)=>check(W[i],[p],H,1,D));const a=scan(H,1,D,P);if(a.hist[D])throw Error("not sufficient");out.push({H,K:1,D,P,visits:a.visits});}
console.log(JSON.stringify(out));
const Q=[3,5,7,11,13,19],a10=["01200212003222322340001000122030032220","1321220210222a013123222212220101310120","1222312220222120212220222a222322120213","101232122232123222a2220212220213123210","312312223221232101321312322123210a0123","22021312310213212223210123210a02120210"];
Q.forEach((p,i)=>check(a10[i],[p],10,1,37));
check("1223131232213212223210123210a02120212",[],10,1,36);
const r10=scan(10,1,37,Q);if(r10.hist[37]||r10.visits!==164201)throw Error('cap ten');
console.log(JSON.stringify({H:10,D:37,Q,visits:r10.visits}));

```
