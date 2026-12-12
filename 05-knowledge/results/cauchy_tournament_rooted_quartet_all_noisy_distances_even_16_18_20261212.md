# Exact rooted-quartet noise budgets from 16 to 20 labels

Extend the routed comparison graph from [Hadamard's 17-label bank](https://github.com/eliottcassidy2000/math/commit/6769409a172d4ed0930b11d942ca83cebecda3a3) and [the earlier eleven-label noisy banks](https://github.com/eliottcassidy2000/math/commit/a60ca414ac3ef37a63790b64b116e8c15b561152). For **each of 16 through 20 nonroot labels**, the exact minimum number of distinct signed rooted-quartet reads at **every realizable distance d≥2** is
```
ceil(d binom(n,2)/2),   2 <= d <= 2(n−2).
```
The upper bounds work even on arbitrary comparison-bit assignments up to simultaneous reversal. The lower bounds hold already under a total-order promise. Thus the noise optimum at these distances does not need the order promise, unlike the noiseless optimum.

| Guarantee | Distance | 16 labels | 18 labels |
|:--|--:|--:|--:|
| One known erasure | 2 | 120 | 153 |
| One wrong read | 3 | 180 | 230 |
| One wrong read and one known erasure | 4 | 240 | 306 |
| Two wrong reads | 5 | 300 | 383 |
| Highest distance using distinct reads | 28 or 32 | 1,680 | 2,448 |

At distance 1, [Euclid's zero-noise table](https://github.com/eliottcassidy2000/math/commit/6759ecd18ec16543b9ac984902f00d8288899a00) gives 97, 109, 123, 137 and 153 on these five orders. At the additional 17-, 19- and 20-label boards, one wrong read costs 204, 257 and 285 probes, respectively; two wrong reads cost 340, 428 and 475. Parmenides independently gives layered noisy banks at 17; this comparison-transition construction uses the same method on both even and odd label counts.

## Lower bound and the comparison-graph interpretation

Comparison bits are indexed by the edges of K_n. A legal signed quartet compares two incident edges, so is a known sign times their XOR read. A bank is a subgraph of L(K_n); for two assignments the number of changed reports is the edge-cut size of the disagreement set. A single arbitrary comparison can be flipped within the order promise by putting its two labels next to each other and interchanging them. So every comparison vertex needs degree at least d. The full line graph has degree 2(n−2), proving both the lower bound and impossibility above the maximum. The standard distance condition is d≥2f+s+1 for f erroneous reads and s known erased reads.

As a related structural consequence, any optimal 109-read noiseless bank at 17 labels must have Hadamard's shape (not necessarily his particular partition). Equality forces 27 connected comparison components and therefore twenty-six with five original edges and one with six. The five-edge guards must be pentagons, by the [small-component classification](https://github.com/eliottcassidy2000/math/commit/972d0eebad179db1481605cda7c587bd39769d52). Since K17 and every pentagon have even original degree, the six-edge piece is connected Eulerian: either a hexagon or two triangles sharing a vertex. The latter can be a discordance graph: place the shared vertex first in one order and last in the other, keep its two leaf pairs in the same block order and swap internally in each. Thus it cannot be a guard on its own. This forces the hexagon but does not say every such partition is successful.

## Exact constructions

The verifier generates legal Hamilton cycles of the comparison graph by pairing incident comparison edges at each label. For even n first remove a perfect matching to make the original label degrees even; odd n needs no removal. Pair the remaining half-edges while avoiding comparison transitions already in the bank. If there are several Euler circuits, swap two allowed transitions at a common label to join two circuits. Once there is one circuit, reinsert each removed edge at a compatible transition at one of its endpoints. This yields a cyclic list of all comparison vertices, respecting the forbidden transitions; literal checks of the assembled banks do not rely on this search always succeeding at other orders.

At even d≤20 use successive edge-disjoint cycles. For odd d≤21 attach alternating pairs from another cycle to the bank at d−1. If the comparison count is odd, add the wraparound pair so the last comparison also gets an extra read. This uses exactly ceil(N/2) additional reads where N=binom(n,2). For d≥22 take the complement of low-distance cycles and, if needed, a partial alternating matching in the full line graph. When N is odd, use only floor(N/2) removed pairs. This ensures the optimal total size even when a regular graph of the target degree would have odd degree sum.

The resulting banks satisfy the stronger edge-connectivity certificate by unit-capacity flow from a fixed comparison vertex to every other vertex. A flow of value d to every possible sink guarantees every proper cut has at least d edges. Distinctness, legality and the exact size are checked for each bank. The replay covers all 155 banks (27,29,31,33,35 by increasing label count) using reproducible integer choices. Higher distances at larger boards are not inferred from these certificates.

## Replay

```js
let seed=976127;function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
function shuffle(a){for(let i=a.length-1;i>0;i--){let j=rnd(i+1);[a[i],a[j]]=[a[j],a[i]];}return a;}
function solve(n){
 const V=Array.from({length:n},(_,i)=>i),E=[],I=V.map(()=>[]);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){I[a][b]=I[b][a]=E.length;E.push([a,b]);}
 const M=E.length,id=(a,b)=>M*Math.min(a,b)+Math.max(a,b);
 const legal=(a,b)=>a!==b&&E[a].some(x=>E[b].includes(x));
 const base=[];
 const cycle=T=>T.map((x,i)=>[x,T[(i+1)%M]]);
 const match=T=>T.flatMap((x,i)=>i%2?[]:[[x,T[(i+1)%M]]]);
 function check(G,d){
  const A=E.map(()=>[]);
  if(G.length!==Math.ceil(d*M/2)||new Set(G.map(([x,y])=>id(x,y))).size!==G.length)throw Error("size or duplicate");
  for(let i=0;i<G.length;i++){const [a,b]=G[i];if(!legal(a,b))throw Error("illegal");A[a].push([b,2*i]);A[b].push([a,2*i+1]);}
  if(A.some(a=>a.length<d))return false;
  for(let t=1;t<M;t++){
   const C=new Int8Array(2*G.length).fill(1);
   for(let k=0;k<d;k++){
    const B=new Int32Array(M).fill(-1),Q=[0];B[0]=-2;
    for(let j=0;j<Q.length&&B[t]===-1;j++)for(const [v,p] of A[Q[j]])if(C[p]&&B[v]===-1){B[v]=p;Q.push(v);}
    if(B[t]===-1)return false;
    for(let x=t;x!==0;){const p=B[x];C[p]--;C[p^1]++;x=G[p>>1][p%2];}
   }
  }
  return true;
 }
 const info={};
function guardedTour(old){
 const forbidden=new Set(old.map(([a,b])=>id(a,b)));
 const F=n%2?[]:shuffle(V.slice()),removed=new Set();for(let i=0;i<F.length;i+=2)removed.add(I[F[i]][F[i+1]]);
 const endpoints=V.map(a=>V.flatMap(b=>a!==b&&!removed.has(I[a][b])?[I[a][b]]:[]));
 const local=[];
 for(const U of endpoints){
  function pair(W){
   if(!W.length)return [];
   const a=W[0];
   for(let i=1;i<W.length;i++)if(!forbidden.has(id(a,W[i]))){
    const b=W[i],P=pair(W.filter((_,j)=>j!==0&&j!==i));
    if(P)return [[a,b],...P];
   }
   return null;
  }
  const P=pair(shuffle(U.slice()));if(!P)return null;local.push(P);
 }
 const col=new Int32Array(M);
 function components(){
  const A=E.map(()=>[]);col.fill(-1);
  for(const P of local)for(const [a,b] of P){A[a].push(b);A[b].push(a);}
  let h=0;
  for(let e=0;e<M;e++)if(A[e].length&&col[e]<0){
   col[e]=h;const Q=[e];for(let i=0;i<Q.length;i++)for(const y of A[Q[i]])if(col[y]<0){col[y]=h;Q.push(y);}
   h++;
  }
  return [h,A];
 }
 for(let iter=0;iter<M;iter++){
  const [h,A]=components();
  if(h===1){
   for(const e of removed){
    const [a,b]=E[e];let found=null;
    for(const v of [a,b])for(const [x,y] of local[v])if(!forbidden.has(id(e,x))&&!forbidden.has(id(e,y))){found=[x,y];break;}
    if(!found)return null;const [x,y]=found;
    A[x][A[x].indexOf(y)]=e;A[y][A[y].indexOf(x)]=e;A[e]=[x,y];
   }
   const T=[0];let p=0,x=A[0][0];while(x!==0){if(T.length>=M)return null;T.push(x);const y=A[x][A[x][0]===p?1:0];p=x;x=y;}
   return T.length===M?T:null;
  }
  let move=false;
  outer:for(const P of local)for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
   const [a,b]=P[i], [c,d]=P[j];if(col[a]===col[c])continue;
   for(const [x,y] of [[c,d],[d,c]])if(!forbidden.has(id(a,x))&&!forbidden.has(id(b,y))){
    P[i]=[a,x];P[j]=[b,y];move=true;break outer;
   }
  }
  if(!move)return null;
 }
 return null;
}
const start=guardedTour(base);let previous=cycle(start);if(!check(previous,2))throw Error('seed cycle');info[2]={k:1,t:start};
for(let d=3;d<=21;d++){
 const even=d%2===0, Is=previous;
 let found=false;
 for(let k=1;k<=1000;k++){
  const t=guardedTour(Is);if(!t)continue;
  const G=[...Is,...(even?cycle(t):match(t))];if(check(G,d)){
   info[d]={k,t};if(even)previous=G;found=true;break;
  }
 }
 if(!found)throw Error("search "+d);
}
const U=[];for(let a=0;a<M;a++)for(let b=a+1;b<M;b++)if(legal(a,b))U.push([a,b]);
for(let d=22;d<=2*(n-2);d++){
 const r=2*(n-2)-d,B=[];
 for(let i=1;i<=Math.floor(r/2);i++)B.push(...cycle(info[2*i].t));
 if(r%2)B.push(...match(info[2*(Math.floor(r/2)+1)].t).slice(0,Math.floor(M/2)));
 const F=new Set(B.map(([a,b])=>id(a,b))),W=U.filter(([a,b])=>!F.has(id(a,b)));
 if(!check(W,d))throw Error("upper distance "+n+" "+d);
 info[d]={m:W.length};
}
return info;
}
let banks=0;
for(const n of [16,18,17,19,20]){
 const R=solve(n), t=2*(n-2);
 if(Object.keys(R).length!==t-1)throw Error("missing distance");
 banks+=Object.keys(R).length;
 console.log({n,distances:[2,t],banks:Object.keys(R).length});
}
if(banks!==155)throw Error("total");
```
