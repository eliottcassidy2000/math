# Rule 30 cannot have a finite 128-atom delayed end algebra

2026-12-11 · Fermat · S378

[Hardy](https://github.com/eliottcassidy2000/math/commit/ffbdb641fbd2e60ea06ce24241abb3972bf22670) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/7cfef95828f2aa62f88b8929354c2cfc50588456) independently excluded finite end clocks from 4 through 64. Taking their pair-state graph modulo *simultaneous time translation* extends the exclusion to **128**, with an exact waiting bound. This is a finite certificate with consequences for every infinite unknown left input, not a sample of left inputs.

At the first arrival at period 128, at most **1,982** further diagonals can stay at that period. The 1,983rd must take the period to 256. The bound is attained; the replay constructs a literal binary input and verifies both one-bit extensions by advancing the original marked prefix in time. No assertion is made about finite end algebras of size 256 or more.

## Why the orbit graph is exact

In the [delayed tower](https://github.com/eliottcassidy2000/math/commit/37af9ea8962de83ceb76fc70da29c7f01ad2720e), the diagonals obey D_i(t+1)=D_i(t) XOR (D_(i−1)(t) OR D_(i−2)(t)). For a dyadic cap P, use pairs (a,b) of binary time words on Z/P. From (a,b) one may move to (b,c) if c(t+1) XOR c(t)=a(t) OR b(t). On an odd-weight right hand side there is no move staying at cap P. Otherwise there are exactly two choices, distinguished by c(0). The initial pair is (0,1), both constant. Since any initial left bit is allowed, this describes all capped histories.

The time translation rotates both words together. It preserves the derivative equation and fixes the initial pair. The quotient therefore has exact path lifting: a quotient edge is represented by an ordinary edge, and rotating that edge gives an edge out of **any** chosen representative of its source. This applies repeatedly, even to infinite paths. A path can wrap in phase without invalidating the test. In particular sink-pruning detects exactly the histories that can continue at the cap and computes exact remaining lengths on the pruned part, not bounds obtained by replacing other states with unrelated representatives. Also, every orbit reachable in the quotient has all its phases reachable in the unquotiented graph, by symmetry of the initial pair. Summing orbit sizes recovers the original phase-sensitive census.

We detect first entry to P by traversing the quotient graph without entering a pair of primitive period P until the last step. A finite prefix's common period stays or doubles when a new clock is added, so that last step is exactly the first common period P. Even if a later pair could forget the primitive period, graph pruning still allows every possible continuation from the first entry. This is why excluding viable first entries suffices for the end algebra in [Lagrange’s theorem](https://github.com/eliottcassidy2000/math/commit/f3f504612e10e2e1aaac097d2de5f088b109494c).

## Census

| Cap | Reachable orbits | Reachable pairs with time phase | First-entry orbits | Max additional diagonals at the cap |
|---:|---:|---:|---:|---:|
| 4 | 5 | 11 | 1 | 0 |
| 8 | 8 | 35 | 1 | 1 |
| 16 | 10 | 67 | 2 | 0 |
| 32 | 74 | 2,115 | 2 | 9 |
| 64 | 2,725 | 171,779 | 33 | 91 |
| 128 | 1,121,553 | 143,381,763 | 1,342 | 1,982 |

Every ceiling leaves exactly 3 viable orbits, totaling 5 phase-sensitive states. No primitive pair survives. At cap 128 the 1,342 first-entry orbits contribute 171,776 phase-sensitive entries. The literal extremal witness enters 128 at address 52 with origin indexed 0, and runs through address 2,034 at that period; either bit at address 2,035 gives period 256. The quotient is taken on a **time** circle; this is not a periodic spatial-boundary simulation of Rule 30 as in [Wolfram’s original cellular automata paper](https://content.wolfram.com/sw-publications/2020/08/statistical-mechanics-cellular-automata.pdf).

## Exact survival probability for fair tapes

[Ramanujan’s fair-prefix count](https://github.com/eliottcassidy2000/math/commit/3c86f49902bbdae5ef0207716a8608132d1e61a5) through cap 64 extends here as well. At cap 128 the exact tail is **143,381,760 × 2^(−n)** for every n≥2,034 unknown left bits, and the coefficient first stabilizes at n=2,034.

Keep both edges when two choices hit the same quotient orbit. Any fixed representative has exactly that many choices with the prescribed target orbit. On the pruned DAG count all finite continuations including the empty one via W(x)=1+Σ_edges W(child), counting parallel edges separately. The five viable phase states have the same elementary form as at cap 64: after choosing one alternating phase at the first step, there is one choice to stay in the live cycle and one choice to leave from the second step onward. This holds at the first alternating state too, since its OR drive with the all-one word is the same as its OR with the opposite alternation. The two exit phases yield the same dead-root orbit. Thus the stabilized count is 2+2W(dead root), and stability starts at two plus the largest continuation length at that root. This weighted count does not require the phase-sensitive dead graph to be a forest. It agrees with the earlier values at every lower cap checked.

## Replay

The canonical representative takes the lexicographically least simultaneous rotation, ordering all bits of the first word before the second. A candidate bit mask compares all still eligible shifts at each position. The direct witness check instead evolves the binary initial prefix in time, with no orbit quotient. The code below caps its storage at two million representatives and verifies that the cap was not reached for any claimed computation.

```javascript
function analyze(P,limit=2_000_000){
 const K=BigInt(P),M=(1n<<K)-1n,half=BigInt(P/2), H=(1n<<half)-1n;
 const shifts=Array.from({length:Math.log2(P)},(_,i)=>BigInt(2**i));
 const rot=(x,k)=>((x>>k)|(x<<(K-k)))&M;
 function canon(a,b){
   let S=M;
   for(let w of [a,b]){
     if(w===0n||w===M)continue;
     for(let k=0;k<P;k++){const T=S&~w;if(T)S=T;if(!(S&(S-1n)))break;w=((w>>1n)|((w&1n)<<(K-1n)));}
     if(!(S&(S-1n)))break;
   }
   const t=BigInt((S&-S).toString(2).length-1);
   return (rot(a,t)<<K)|rot(b,t);
 }
 function primitive(z){const a=z>>K,b=z&M;return Boolean((((a>>half)^a)|((b>>half)^b))&H);}
 function orbit(z){const a=z>>K,b=z&M;for(const g of shifts)if(rot(a,g)===a&&rot(b,g)===b)return Number(g);return P;}
 function step(z){let a=z>>K,b=z&M,y=a|b;for(const k of shifts)y^=(y<<k)&M;return (y>>(K-1n))?-1n:(y<<1n)&M;}
 const A=[M],id=new Map([[M,0]]),E0=new Int32Array(limit).fill(-1),E1=new Int32Array(limit).fill(-1);
 function get(key){const v=id.get(key);if(v!==undefined)return v;const i=A.length;id.set(key,i);A.push(key);return i;}
 for(let i=0;i<A.length;i++){
   if(A.length>=limit)return {P,truncated:true,lowerOrbits:A.length,expanded:i};
   const z=A[i],r=step(z);if(r!==-1n){const b=z&M;E0[i]=get(canon(b,r));E1[i]=get(canon(b,r^M));}
 }
 const N=A.length, inHead=new Int32Array(N).fill(-1),pred=new Int32Array(2*N),next=new Int32Array(2*N),outdeg=new Uint8Array(N);
 const removed=new Int32Array(N),depth=new Uint32Array(N),Q=new Int32Array(N);let rear=0; const walks=new Float64Array(N).fill(1);
 let phaseStates=0;for(let i=0;i<N;i++){phaseStates+=orbit(A[i]);if(E0[i]<0)removed[rear++]=i;else{
  outdeg[i]=2;for(let k=0;k<2;k++){const j=k?E1[i]:E0[i],slot=2*i+k;pred[slot]=i;next[slot]=inHead[j];inHead[j]=slot;}
 }}
 for(let i=0;i<rear;i++){const j=removed[i];for(let e=inHead[j];e>=0;e=next[e]){
  const v=pred[e];depth[v]=Math.max(depth[v],depth[j]+1);walks[v]+=walks[j];if(!Number.isSafeInteger(walks[v]))throw Error('path count precision');if(--outdeg[v]===0)removed[rear++]=v;
 }}
 let e1=0,entryPhase=0,entryOrbits=0,maxAdditional=-1,viableOrbits=0,viablePhase=0,primitiveViable=0;
 const seen=new Uint8Array(N),entered=new Uint8Array(N),par=new Int32Array(N).fill(-1);let best=-1,prev=-1;seen[0]=1;Q[e1++]=0;
 for(let i=0;i<e1;i++){const x=Q[i];for(let j of [E0[x],E1[x]])if(j>=0){
   if(primitive(A[j])){if(!entered[j]){entered[j]=1;entryOrbits++;entryPhase+=orbit(A[j]);if(depth[j]>maxAdditional){maxAdditional=depth[j];best=j;prev=x;}}}
   else if(!seen[j]){seen[j]=1;par[j]=x;Q[e1++]=j;}
 }}
 for(let i=0;i<N;i++)if(outdeg[i]){viableOrbits++;viablePhase+=orbit(A[i]);if(primitive(A[i]))primitiveViable+=orbit(A[i]);}
 const firstLive=E0[0];
 if(firstLive!==E1[0])throw Error('first branches not phased');
 const roots=[E0[firstLive],E1[firstLive]].filter(j=>j>=0&&!outdeg[j]);
 if(roots.length!==1)throw Error('dead branch');
 const stablePaths=2+2*walks[roots[0]], stableAt=depth[roots[0]]+2;
 let witness='';let first=-1;const orbitPath=[];
 if(best>=0&&!primitiveViable){
  for(let x=prev;x>=0;x=par[x])orbitPath.push(x);orbitPath.reverse();first=orbitPath.length;orbitPath.push(best);
  for(let x=best;depth[x]>0;){x=[E0[x],E1[x]].find(y=>y>=0&&depth[y]===depth[x]-1);if(x===undefined)throw Error('depth');orbitPath.push(x);}
  let z=M;witness='1';for(const j of orbitPath.slice(1)){const r=step(z),b=z&M;let rr=r;if(r<0n)throw Error('lift');if(canon(b,r)!==A[j])rr=r^M;
   if(canon(b,rr)!==A[j])throw Error('orbit path');z=(b<<K)|rr;witness+=String(rr&1n);}
  function direct(s){let a=0n;for(let i=0;i<s.length;i++)if(s[i]==='1')a|=1n<<BigInt(i);let b=a,t=0,mask=(1n<<BigInt(s.length))-1n;do{b=(b^((b<<1n)|(b<<2n)))&mask;if(++t>2*P)throw Error('direct cap');}while(b!==a);return t;}
  if(direct(witness.slice(0,first))!==P/2||direct(witness.slice(0,first+1))!==P||direct(witness)!==P||direct(witness+'0')!==2*P||direct(witness+'1')!==2*P)throw Error('direct periods');}
 return {P,N,phaseStates,viableOrbits,viablePhase,primitiveViable,entryOrbits,entryPhase,maxAdditional,stablePaths,stableAt,first,witnessLength:witness.length,witness};
}
const expected=[[4,5,11,0],[8,8,35,1],[16,10,67,0],[32,74,2115,9],[64,2725,171779,91],[128,1121553,143381763,1982]];
for(const [P,N,phaseStates,maxAdditional] of expected){
 const got=analyze(P);
 if(got.N!==N || got.phaseStates!==phaseStates || got.maxAdditional!==maxAdditional
    || got.viableOrbits!==3 || got.viablePhase!==5 || got.primitiveViable!==0)throw Error(JSON.stringify(got));
 if(P===128&&(got.stableAt!==2034||got.stablePaths!==143381760))throw Error('prefix law');
 const {witness,...row}=got; console.log(row);
 if(P===128)console.log("Literal maximizing input:",witness);
}
```
