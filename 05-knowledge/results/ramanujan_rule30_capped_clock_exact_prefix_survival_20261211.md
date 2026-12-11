# Fixed-cap Rule 30 clock survival has an exact dyadic tail

**FINITE-EXACT for P=2,4,8,16,32,64; exact for all n at each cap.**
Take the fixed right seed of the delayed Rule 30 tournament and n
independent fair unknown left bits. Write P_n for the common
chronological spoke period through address n. Then

| P | First n where the coefficient stabilizes | Pr(P_n≤P) from that n onward |
|---:|---:|---:|
| 2 | 2 | 4·2^(−n) |
| 4 | 3 | 8·2^(−n) |
| 8 | 5 | 32·2^(−n) |
| 16 | 6 | 64·2^(−n) |
| 32 | 16 | 2,112·2^(−n) |
| 64 | 105 | 171,776·2^(−n) |

This improves the simple rare-block upper bound at the tested
caps to the exact exponential rate and prefactor. It does not
bound the corresponding prefactors at growing P.

## Count finite paths instead of just pruning them

In the [temporal pair certificate](ramanujan_rule30_end_algebra_no_finite_sizes_through_64_20261211.md),
a path of n edges from (0,1) is uniquely specified by the n input
bits at t=0. It exists exactly when all of their chronological
diagonal words are P-periodic. A shorter pure period dividing P
is allowed, and later unknown bits do not affect this event.
[Hardy’s independent clock replay](https://github.com/eliottcassidy2000/math/commit/ffbdb641fbd2e60ea06ce24241abb3972bf22670)
measures worst-case delay after reaching each ceiling; the read
here counts *all* input words, rather than just longest paths.

The five live states have a simple form. Let A and B be the
two complementary alternating words. The initial state goes to
(1,A) or (1,B); each such state enters the live 2-cycle
(A,B)↔(B,A), or exits to a dead state. The pairs (1,A)
and (B,A) give exactly the same outgoing edges, as do (1,B)
and (A,B): both have the same last word and their OR is the
constant one word. Thus for every exit time from two onward there
are exactly two ways to exit, one into each of two fixed roots.
There are also precisely two words of each positive length that
never exit. This uses phase-aware states: merging the two branches
prematurely would lose a factor of two.

The certificate checks that the two dead-root graphs are disjoint
directed trees and cover all nonlive states. If b_j counts all
their vertices at distance j from their corresponding root,
then for n≥1 the number of surviving input prefixes is exactly

    2 + sum_(0≤j≤n−2) b_j.

Indeed a vertex at distance j is reached by a unique dead suffix
with j+1 labels including the exit; fixing total length n fixes
its exit time, and then there is a unique live prefix leading
to that root. Therefore the stabilized count is the number
of reachable graph vertices minus three. The stabilization
index is max{j:b_j>0}+2. The replay checks the tree property,
the depth and independent direct path-count recurrence through
two steps beyond stabilization. Divide by 2^n for fair left bits.
The no-exit words account for only 2 of the surviving strings:
rare late departures are a quantitative feature that is invisible
to the bare two-atom/infinite classification.

## Archive and next test

[S129’s periodic-point density](../../00-navigation/S129.md)
separates a finite control graph from its realized density, rather
than treating a period census as a probability. Here the analogous
step is a path-count transfer, with actual fair input labels rather
than a uniform distribution over reachable pairs. In
[Wolfram, Computation Theory of Cellular Automata, §2](https://content.wolfram.com/sw-publications/2020/07/computation-theory-cellular-automata.pdf#page=10)
the overlapping spatial neighborhoods give a labeled de Bruijn-type
graph for finite-time image words. Here the states overlap whole
time circles and the input labels count viable *addresses*.
The useful next test is whether the dead-tree property survives
at cap 128, not whether finite tournament peeling follows.

```js
const capTwo = new Set();
function cert(P){
 const M=(1n<<BigInt(P))-1n;
 function split(u){let w=u;for(let j=1;j<P;j*=2)w^=w<<BigInt(j);if(w>>BigInt(P-1)&1n)return [];w=w<<1n&M;return [w,w^M];}
 const nodes=[[0n,M]],pred=[-1],es=[],seen=new Map([[M,0]]);
 const key=(u,v)=>u<<BigInt(P)|v;
 for(let i=0;i<nodes.length;i++){
  const [u,v]=nodes[i];es.push(split(u|v).map(w=>{
   const k=key(v,w);let j=seen.get(k);if(j===undefined){j=nodes.length;nodes.push([v,w]);pred.push(i);seen.set(k,j);}return j;
  }));
 }
 const parents=nodes.map(()=>[]),remain=es.map(e=>e.length),rank=nodes.map(()=>1),Q=[];
 for(let i=0;i<es.length;i++){for(const j of es[i])parents[j].push(i);if(!remain[i])Q.push(i);}
 for(let i=0;i<Q.length;i++){
  const j=Q[i];for(const k of parents[j]){rank[k]=Math.max(rank[k],rank[j]+1);if(--remain[k]===0)Q.push(k);}
 }
 let live=0,entry=0,count=0;const mask2=(1n<<BigInt(P-2))-1n;
 const tw=(u,v)=>(u>>2n)===(u&mask2)&&(v>>2n)===(v&mask2);
 if(P===2)for(const [u,v] of nodes)capTwo.add((u&3n)+","+(v&3n));
 let first4=0,start=-1;
 for(let i=0;i<nodes.length;i++)if(tw(...nodes[i]))for(const j of es[i])if(!tw(...nodes[j])){if(remain[j]||!capTwo.has((nodes[i][0]&3n)+","+(nodes[i][1]&3n)))throw Error('first four');if(rank[j]>first4){first4=rank[j];start=j;}}
 let head='';if(start>=0){let j=pred[start];while(j>=0){head=String(nodes[j][1]&1n)+head;j=pred[j];}}
 let witness='';while(start>=0){witness+=String(nodes[start][1]&1n);let z=es[start].find(j=>!remain[j]&&rank[j]===rank[start]-1);start=z??-1;}
 if(witness.length!==first4)throw Error('witness');
 for(let i=0;i<nodes.length;i++){
  if(remain[i]){
   const [u,v]=nodes[i],S=(1n<<BigInt(P-2))-1n;
   if((u>>2n)!==(u&S)||(v>>2n)!==(v&S))throw Error("live beyond two");
   live++;
   for(const j of es[i])if(!remain[j]){count++;entry=Math.max(entry,rank[j]);}
  }
 }
 const roots=es[0].flatMap(j=>es[j].filter(k=>!remain[k]));
 if(roots.length!==2||roots[0]===roots[1])throw Error("exits");
 let f=roots,dead=new Set(),layers=[];
 while(f.length){
  layers.push(f.length);const g=[];
  for(const i of f){if(remain[i]||dead.has(i))throw Error("not disjoint trees");dead.add(i);g.push(...es[i]);}
  f=g;
 }
 if(dead.size!==nodes.length-5||layers.length!==entry)throw Error("dead coverage");
 let vv=nodes.map(()=>1n);for(let n=1;n<=layers.length+2;n++){
  vv=es.map(e=>e.reduce((s,j)=>s+vv[j],0n));
  if(vv[0]!==BigInt(2+layers.slice(0,n-1).reduce((a,b)=>a+b,0)))throw Error("law");
 }
 return {levels:layers.length,stable:nodes.length-3,P,total:nodes.length,live,entry,count,first4,head,witness};
}
const got=[2,4,8,16,32,64].map(cert);const expected=[[7,0],[11,1],[35,3],[67,4],[2115,14],[171779,103]];
function direct(s){
 let a=0n;for(let i=0;i<s.length;i++)a|=BigInt(s[i])<<BigInt(i);
 const mask=(1n<<BigInt(s.length))-1n;let b=a,p=0;
 do{b=(b^((b<<1n)|(b<<2n)))&mask;p++;if(p>128)throw Error("direct cap");}while(b!==a);
 return p;
}
got.forEach((g,i)=>{
 if(g.total!==expected[i][0]||g.first4!==expected[i][1]||g.live!==5)throw Error("table");
 if(g.first4){
  if(direct(g.head)!==2||direct(g.head+g.witness[0])!==4||
     direct(g.head+g.witness)!==g.P||direct(g.head+g.witness+"0")!==2*g.P||
     direct(g.head+g.witness+"1")!==2*g.P)throw Error("direct witness");
 }
});
console.log(got);
```
