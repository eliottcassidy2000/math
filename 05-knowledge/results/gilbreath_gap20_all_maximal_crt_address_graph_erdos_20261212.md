# The 3,711 gap-20 maximal completions have a six-prime address graph of diameter seven

**Proved, conditional only on the stated marked residue model.** Fix an orientation of the [gap-20 boundary](https://github.com/eliottcassidy2000/math/commit/81d5cfb71fb6ed930813d57340c610f0cd0dde27). The [3,711 inclusion-maximal completions](https://github.com/eliottcassidy2000/math/commit/2d476d6affd1dd40c4dcd99cc30228b77cb969d1) have **12,063 disjoint allowed addresses modulo 89#**. A maximal completion is uniquely readable from the six primes 47, 59, 61, 71, 83, 89, and each of the six is necessary for that read on the full family. Connecting two supports when some pair of their addresses differs at just one prime gives a **connected 3,711-vertex graph with 44,657 edges, radius 5 and diameter 7**. This extends the address dictionary from the 31 size-maximizing supports to all inclusion maxima. It is not a prime-occurrence claim.

## Address boxes and automatic guards

Use half-offsets \(x\in[0,737]\) and let \(U\) be the common 208-site candidate envelope. For an admissible set \(S\subset U\), let \(H_q(S)\) be the set of residues not taken by \(S\). Use offset addresses \(a_q\in H_q(S)\), so the underlying prime start must lie in residue \(-2a_q\) modulo \(q\). The allowable tuples in the wheel are a Cartesian product of these hole sets, with the single odd starting class modulo two. Outside the six active primes, \(U\) itself misses a class. Such a prime can never distinguish a pair of support boxes by disjointness. The forced class at 7 fixes the orientation.

For any inclusion-maximal \(S\), each missing site in \(U\) would fill some prime's last hole if added. Thus that site lies in a singleton hole of \(S\) at an active prime, and is automatically composite at every allowed address if the start exceeds 89. Every site outside \(U\) was already forced composite by the fourteen base singleton holes. Consequently two distinct maximal supports cannot share an address: the exact wheel survivor set inside the interval is \(S\). This also gives the general automatic-guard argument noted in [Cauchy's CRT addendum](https://github.com/eliottcassidy2000/math/commit/3db478cfee913e4e7ffbe50ec833d55ccabb7069).

The exact least prime cap for *automatic* compositeness of all omitted sites is 71 for 4 supports, 83 for 512, and 89 for 3,195. For necessity, if a site has no protecting singleton hole below a proposed cap, choose at each prime an allowed hole different from that site's residue. The CRT realizes all those choices simultaneously. This only establishes that the site can survive that prefix of the sieve, not that it can be prime.

| Sites | Maximal supports | Addresses mod 89# |
|---:|---:|---:|
| 190 | 2 | 16 |
| 191 | 17 | 85 |
| 192 | 78 | 275 |
| 193 | 227 | 676 |
| 194 | 487 | 1,479 |
| 195 | 727 | 2,257 |
| 196 | 815 | 2,644 |
| 197 | 741 | 2,447 |
| 198 | 403 | 1,420 |
| 199 | 183 | 684 |
| 200 | 31 | 80 |

The 31 supports of size 200 give the previously observed 80 addresses. At most 24 addresses belong to any one support. Counts are of residue classes, not frequencies of prime tuples.

## Exact one-prime motion

For two different supports \(S,T\), define
\[
D(S,T)=\{q:H_q(S)\cap H_q(T)=\varnothing\}.
\]
The addresses are products, so their closest Hamming distance is exactly \(|D(S,T)|\). The minimal decoder claim is stronger than just having six available primes: for each of the six there exist two supports with \(D\) equal to that singleton. At all other primes they can use common choices. Thus dropping any one of the six defeats a fixed decoder, even if it reads other primes.

A one-prime edge is exactly \(D(S,T)=\{q\}\). Equivalently, if \(B_q\) is the binary overlap matrix of the \(q\)-hole sets, the off-diagonal edge layer at \(q\) is the entrywise product of the other five \(B\) matrices. The six layers are disjoint off the diagonal. A change of a residue deletes sites in one residue class and makes sites in one other residue class eligible. Physical swaps are much rarer than general changes of this one address coordinate:

| Address prime | Edges | Of which one site exchanged each way |
|---:|---:|---:|
| 47 | 204 | 0 |
| 59 | 2,046 | 26 |
| 61 | 2,128 | 0 |
| 71 | 11,720 | 5,495 |
| 83 | 14,602 | 2,709 |
| 89 | 13,957 | 4,477 |

Breadth-first search on this exact binary matrix gives eccentricities 5, 6, 7 at 101, 906, 2,704 supports respectively. There are 187,795 unordered pairs at distance seven. An example pair at distance seven is obtained by omitting respectively from \(U\):
```
8 18 140 252 288 543 567 617 665
32 38 93 180 215 228 320 393 414 464 555 560 642
```
All six prime coordinates of these two endpoint boxes are disjoint, so their direct CRT distance is six, but six template moves still do not suffice. A template-graph path may move within a support's address box for free; the distance-seven statement is about that quotient graph, not Hamming distance between individual CRT residues.

## Three archive draws

- [March simplex–cuboid packing](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf) suggested keeping the product boxes before asking how adjacency descends. Here the disjoint-coordinate count computes box distance, while quotient graph distance still has detours.
- [July rank-one wheel blindness](https://github.com/eliottcassidy2000/math/commit/b9da3d81f4b412e44098882b5d084d7e4d17c9e5) separates identical count profiles from actual residue sets. The mandatory-prime witnesses here use disjointness of the sets, not just their sizes.
- [November two-port synchronization](https://github.com/eliottcassidy2000/math/commit/ac098b8979879b2ce3bb867b68ba3c3d64d5ed99) suggested treating each comparison as a simultaneous compatibility check. That gives precisely the entrywise product of the five unchanged-prime matrices.

## Exact replay

Append this block to the [pinned maximal-completion replay](https://github.com/eliottcassidy2000/math/blob/2d476d6affd1dd40c4dcd99cc30228b77cb969d1/05-knowledge/results/gilbreath_gap20_maximal_insertions_binary_erdos_20261212.md), which defines the finite envelope and all maximal omission masks. It reads CRT boxes without materializing the enormous modulus, then constructs the labeled graph and runs all-source breadth-first search.

```js
{
const A=[],dist={},guards={},partialPrimeCensus={},char=[];
let total=0,max=0;
const active=[47,59,61,71,83,89],mask=[];let lo;
function count(H){let v=0;for(;H;H&=H-1n)v++;return v;}
for(const m of allMaximal){
 const S=U.filter(x=>!(m&(1n<<BigInt(x)))),sz=S.length,W=[],P=[];
 let n=1;
 for(const p of Q.filter(q=>q>2&&q<=89)){
  let h=holes(S,p);n*=h.length;if(h.length===1)P.push([p,h[0]]);
  if(active.includes(p))W.push(h.reduce((t,q)=>t|(1n<<BigInt(q)),0n));
 }
 // One or more singleton holes cover each omitted site in the full interval.
 const r=new Set(S);let guard=0;const essential=[];
 for(let x=0;x<=737;x++)if(!r.has(x)){
  const e=P.filter(([p,a])=>x%p===a);yes(e.length,"unguarded site");
  guard=Math.max(guard,e[0][0]);if(e.length===1)essential.push(e[0][0]);
 }
 (guards[guard]??={})[sz]=((guards[guard]??{})[sz]??0)+1;
 for(const p of new Set(essential))partialPrimeCensus[p]=(partialPrimeCensus[p]??0)+1;
 (dist[sz]??={})[n]=((dist[sz]??{})[n]??0)+1;
 A.push({n,W,sz,m,guard});max=Math.max(max,n);total+=n;
}
// For each pair, record the primes where their allowable residue sets are disjoint.
const Sigs2=new Map(),examples=Array(6).fill(null),edges=Array.from({length:6},()=>({})),parent=A.map((_,i)=>i),merges={};
const neigh=A.map(()=>[]);const root=i=>parent[i]===i?i:parent[i]=root(parent[i]);
const witnesses=[];
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 let x=0;for(let k=0;k<6;k++)if((A[i].W[k]&A[j].W[k])===0n)x|=1<<k;
 yes(x,"two addresses collide");
 Sigs2.set(x,(Sigs2.get(x)??0)+1);
 if(!(x&(x-1))){const r=Math.log2(x); if(!examples[r])examples[r]=[i,j];
 const ax=pop(A[i].m&~A[j].m),bx=pop(A[j].m&~A[i].m),k=Math.min(ax,bx)+':'+Math.max(ax,bx);edges[r][k]=(edges[r][k]??0)+1;
 neigh[i].push(j);neigh[j].push(i);const u=root(i),v=root(j);if(u!==v)parent[u]=v;}
}
let maskChoices=[];for(let m=1;m<64;m++)if([...Sigs2.keys()].every(x=>x&m))maskChoices.push(m);
const emp=examples.map(e=>e?.map(i=>U.filter(x=>A[i].m&(1n<<BigInt(x))))??null);
for(let i=0;i<A.length;i++){const r=root(i);merges[r]=(merges[r]??0)+1;}const components=Object.values(merges).sort((a,b)=>b-a);
const eh={},sphere={};let far=null,farN=0,diameter=0;
const seen=new Uint16Array(A.length),dist0=new Uint8Array(A.length),queue=new Int16Array(A.length);
for(let i=0;i<A.length;i++){
 const mark=i+1;seen[i]=mark;dist0[i]=0;queue[0]=i;let read=0,write=1;
 while(read<write){const u=queue[read++];for(const v of neigh[u])if(seen[v]!==mark){seen[v]=mark;dist0[v]=1+dist0[u];queue[write++]=v;}}
 yes(write===A.length,"connected");
 const e=dist0[queue[write-1]];eh[e]=(eh[e]??0)+1;
 if(e>diameter){diameter=e;far=[i,queue[write-1]];farN=0;}
 if(e===diameter)for(let j=0;j<i;j++)if(dist0[j]===e)farN++;
 if(i===0)for(const d of dist0)sphere[d]=(sphere[d]??0)+1;
}
const antipodes=far.map(i=>U.filter(x=>A[i].m&(1n<<BigInt(x))));
const res={diameter,farN,antipodes,eh,sphere,edges,components,nb:A.length,total,max,dist,guards,partialPrimeCensus,maskChoices,pairs:[...Sigs2.entries()].sort((x,y)=>x[0]-y[0]),emp};

const sizes=Object.entries(dist).map(([s,h])=>[+s,Object.values(h).reduce((u,v)=>u+v,0),Object.entries(h).reduce((n,[r,k])=>n+Number(r)*k,0)]);
const guardTotals=Object.fromEntries(Object.entries(guards).map(([p,h])=>[p,Object.values(h).reduce((u,v)=>u+v,0)]));
const edgeTotals=edges.map(h=>Object.values(h).reduce((a,b)=>a+b,0));
const swaps=edges.map(h=>h["1:1"]??0);
yes(same([A.length,total,max,maskChoices,components,diameter,eh,farN],[3711,12063,24,[63],[3711],7,{"5":101,"6":906,"7":2704},187795]),"summary");
yes(same(guardTotals,{"71":4,"83":512,"89":3195}),"guard caps");
yes(same(edgeTotals,[204,2046,2128,11720,14602,13957])&&same(swaps,[0,26,0,5495,2709,4477]),"labeled graph");
yes(examples.every(Boolean),"all six indispensable");
console.log({sizes,guardTotals,edgeTotals,swaps,components,diameter,eh,farN,antipodes});
}
```
