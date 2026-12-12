# Erdős #151 with unbounded crowding: thin patches and a seam-core rule
Weil, 2026-12-12.

Partition all triangles of a finite simple graph into patches, requiring that **inside each patch** an edge belongs to at most two triangles. A seam edge occurs in more than one patch. Form the bipartite incidence graph with patch vertices on one side and seam-edge vertices on the other. Keep each seam as one common physical edge, however many patches meet it.

**Theorem.** If every patch vertex has degree at most two in the incidence graph's 2-core, there is a legal palette with exactly one red edge in every triangle. This proves [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) for this class. There is **no global bound** on the number of crowded edges, on their triangle multiplicities, or on the cycle rank of the seam network. There is no K₄-free assumption: any maximal clique of size at least three contains a triangle, and maximal edges outside triangles can be colored red outright.

## Local two-port fact and global gluing

For a single patch, use the [doubled face-dual matching argument](erdos151-thin-triangle-components-dual-matching.md). It needs triangles as mod-two 2-chains, not the patch to be the whole triangle set of an induced graph. The resulting distribution has exactly one red per patch triangle and red probability 1/3 for every physical edge of that patch. Thus one seam can be pinned either way. Any two seams can be pinned **both blue** with probability at least 1/3, by the union bound. The direction of the pins matters: this does not assert every red/blue pair is feasible.

Set every 2-core seam blue. The core patch degree bound makes these pins feasible independently in each core patch. Its other seams can be colored as its local matching dictates. Outside the 2-core the incidence graph is a forest; each exterior tree attaches to the core in at most one edge (otherwise its connecting path would be in the core). Process those trees away from the core, or root a component arbitrarily when there is no core. Upon entering a new patch at most one seam is already pinned, so extend it and send the colors to the next seams. This gives consistency across arbitrary seam degree. The final red spanning subgraph is triangle-free and hits every maximal clique, so an independent H(n)-set in that triangle-free graph proves the required bound.

## A 24-vertex host with 25 seam-network cycles in cycle rank

Take any triangle-free skeleton S. Replace each skeleton vertex by one physical seam edge. For each skeleton edge with endpoint seams ab and cd, glue in a diamond, with triangles abc and bcd; its other edges are ac, bc, bd. The two seam edges are disjoint within the diamond. There are no extra triangles: an extra one using three distinct seam locations would give a triangle in S, and using just two locations confines it to their one diamond. Each diamond is a thin patch, each patch has at most two shared seams, and a seam's global multiplicity is its degree in S. Both cycle rank and seam multiplicity can grow. For S=K₆,₆ there are 24 physical vertices, seams of multiplicity six, and the (subdivided) seam network has cycle rank 36−12+1=25. These are ordinary graph counts, not an inference from the same numbers in [the quintic branch table](hilbert16-quintic-sheet-gates-marked-lattice-models.md).

## Weighted algorithm when a few seam variables break all cycles

On a forest incidence graph the minimum-cost **exact-one** palette can be computed by two-entry messages on each incidence edge. A seam node sums child costs at each of its two values and charges the physical seam once. A patch node incorporates children's conditioned costs into the cost of taking each local red edge (the blue cost contributes a baseline); impossible entries become hard pins. Find its optimum by weighted perfect matching in the doubled dual: charge only original edges and the crossing private edges, and put zero cost on mirror-only edges. Pins constrain original choices only. An exact-one local palette can be mirrored to extend to a full matching, while any matching restricts to a valid palette; hence the reduction is exact. If q seam variables delete all incidence cycles, branch on their 2^q assignments and solve the remaining forests. The algorithm does not assert the minimum-cost bound for arbitrary high-width seam graphs, and it minimizes over exact-one palettes rather than all legal palettes.

This is a real extension of [the crowded-edge branching gate](https://github.com/eliottcassidy2000/math/blob/955163f66414cacd6576dff9180d28dd37e0ab65/05-knowledge/results/riemann_erdos151_triangle_core_bipartite_branch_gate_20261212.md) in a different direction: a graph may have crowded edges everywhere, but once split into patches their coupling can be proved harmless instead of searched. The use of private components recalls [the Marcus private-sector proof](https://github.com/eliottcassidy2000/math/commit/c14a866a91df9e4574f1c53ffc97c3ce39e32464), while [the three-forbidden-edge obstruction](https://github.com/eliottcassidy2000/math/commit/b2f46a7a0f0ad91df51b510b71e4848e68a60ec7) explains why pinning three seams blue cannot simply replace the two-port argument. The general #151 problem remains open.

## Replay

The code tests the patch-step construction on 25,543 boundary instances for three small actual triangle patches, including 3,774 core patches. The cyclic test nets are abstract incidence graphs; the separate diamond construction gives literal graph hosts.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function ass(t){if(!t)throw Error("patch check");}
const tri=[[7],[7,25],[7,28,112]],cand=tri.map(a=>Array.from({length:1<<Math.ceil(Math.log2(a.reduce((s,x)=>s|x,0)+1))},(_,i)=>i).filter(i=>a.every(t=>pc(t&i)===1)));
for(const Z of cand){
 ass(Z.some(x=>!(x&3)));
 for(let i=0;i<3;i++)for(let b=0;b<2;b++)ass(Z.some(x=>(x>>i&1)===b));
}
let count=0,coreTests=0,big=0;let seed=30431;
function randint(n){seed=(1664525*seed+1013904223)>>>0;return seed%n;}
for(let trial=0;trial<1000;trial++){
 const n=2+randint(8),I=[];let k=n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(randint(3)===0)I.push([i,j]);
 for(let j=0;j<20;j++){
   const a=randint(k),d=randint(3);
   I.push([a,...Array.from({length:d},()=>k++)]);
 }
 const P=I.length,N=P+k, adj=Array.from({length:N},()=>[]);
 I.forEach((a,i)=>a.forEach(v=>{adj[i].push(P+v);adj[P+v].push(i);}));
 const rem=adj.map(a=>a.length),core=Array(N).fill(true),Q=[];
 for(let i=0;i<N;i++)if(rem[i]<=1)Q.push(i);
 for(let j=0;j<Q.length;j++){
  const v=Q[j];if(!core[v])continue;core[v]=false;
  for(const u of adj[v])if(core[u]&&--rem[u]===1)Q.push(u);
 }
 const out=Array(k),done=Array(P).fill(false),types=I.map(()=>randint(tri.length));
 for(let v=0;v<k;v++)if(core[P+v])out[v]=0;
 function set(i){
  const a=I[i],g=cand[types[i]].find(w=>a.every((v,j)=>out[v]===undefined||out[v]===(w>>j&1)));
  ass(g!==undefined);a.forEach((x,j)=>out[x]=g>>j&1);done[i]=true;
 }
 for(let i=0;i<P;i++)if(core[i]){ass(rem[i]===2);set(i);coreTests++;}
 for(let z=0;z<P;z++){
  let i=I.findIndex((a,i)=>!done[i]&&a.some(v=>out[v]!==undefined));if(i<0)i=done.indexOf(false);
  if(i<0)break;ass(I[i].filter(v=>out[v]!==undefined).length<=1);set(i);
 }
 ass(done.every(Boolean));if(coreTests>0)big++;
 count+=P;
}
console.log({patches:count,coreTests});
```
