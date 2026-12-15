# An optimal 193-sum erasure bank nested in the named 288-sum bank

Keep **all 27 named right links** in the [exact 288-read one-error cycle](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md). There is a sub-bank of **193** sums correcting one erasure; this is optimal even without nesting or preservation of the right links. In this specific parent bank there are exactly **15,032,385,536** optimal labeled nested sub-banks containing all right links.

## Graph criterion and a concrete nested bank

Over a field of odd characteristic, the signless sum map of a query graph has trivial kernel iff each connected component contains an odd cycle: a vanishing sum propagates the opposite sign across an edge. Thus one-erasure recovery means that deleting any edge leaves no bipartite component. Also, with 192 coordinates, at least 193 sums are necessary by rank after one erasure.

In the parent bank, every left gadget admits a spanning path between its two ports. The following choices use the parent's local labeling and edge lists (two digits per meeting):
```
3 meetings, same: 04 13 24 25 35
3 meetings, diff: 04 13 15 25 34
4 meetings, same: 02 14 25 36 37 47 56
4 meetings, diff: 03 12 16 35 46 47 57
```
Take those paths except in left group **0**. It has four meetings with distinct port labels (right 3 incoming and right 8 outgoing). There retain instead
```
03 12 14 16 35 37 46 57
```
with ports 0 and 2. The full exterior is a single path between those ports, of odd length, because there are an even number of exterior digits. Internally this exceptional gadget has the disjoint triangles 1–4–6 and 3–5–7. The entire graph is exactly two vertex-disjoint triangles joined by a path: its deletion of a bridge leaves one triangle on each side, and its deletion of a triangle edge leaves a connected graph with the other triangle intact. Thus it corrects one erasure. All 27 right links are bridges in this sub-bank; no new query or relabeling of meeting ports is needed.

## Counting exactly

Each group of n digits has just two exterior links. On words supported only inside that group, a one-erasure bank must have at least n+1 available local observations (including the two links). Thus it must have at least n−1 internal edges. At the global 193 bound, exactly one group can have n internal edges and all others must have n−1.

If a group has n−1 edges it must be a spanning port-to-port path. Indeed, for each connected internal component of v vertices and e edges with t ports, the local support rank bound after removing an observation gives e+t≥v+1. Summing gives at most one component. The resulting tree must have a port on each side of every edge (else erasing that edge leaves a component supporting an alternating kernel vector); equivalently the tree is the path between the two ports.

The remaining group is eligible precisely when its chosen n edges plus one artificial edge between the ports correct one erasure locally. Replacing the artificial edge by the odd exterior path preserves bipartiteness for deletion anywhere inside the group. Deleting an exterior path edge instead replaces the path by two pendant paths, which do not change the bipartiteness of the components they attach to. Thus this equivalence is exact. Here is the local subgraph census, in the order (six same, six different, eight same, eight different):
```
number of groups:       3   9   4  11
spanning paths:         2   2   4   2
eligible extra banks:   1   0   0   1
```
All-path choices total 2^31. Any one of the fourteen eligible groups replaces its two possible paths by its single extra bank, giving 14·2^30. Labeled choices on different groups are disjoint.

The interpretation as a blockwise robustness upgrade is close to the [Gordian ownership](https://github.com/eliottcassidy2000/math/commit/f906faf3595b865ff890fd320c32d9df7556e8ba) idea: keep the owner ports, change the internal routing. The [odd-ear count](https://github.com/eliottcassidy2000/math/commit/48f2aecf636505803b314e77fe5d33896109fc87) supplies the right question, namely where a local odd obstruction must live rather than just how many edges exist. [Marked Moore ports](https://github.com/eliottcassidy2000/math/commit/424da893bad13e2c726ea8f31bd234e173bf74f0) and the [integral Smith-cycle distinction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4477e0e63053c7c0336a6e8e7709367fe5cfedc8/notes/project11-cycle-integral-smith-repair-all-precisions.md) distinguish survival on named ports from aggregate rank. This is an exact routing fixture, not an integral global lifting theorem.

## Both nested levels: exact count of clean sub-banks

[Cauchy independently nested the erasure bank using the six-digit same-port group 23](https://github.com/eliottcassidy2000/math/blob/e6f9d0b127c50b89a28798ae38b71803f073a7a6/research/project11-pencil-nested-erasure-bank-same-27-links.md); this enumeration also gives the distinct eight-digit exceptional group above. [The subsequent three-level observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797327388110019) follows for every counted erasure bank: delete any one of its 166 left sums to get an optimal 192-sum clean sub-bank keeping the right links.

No clean sub-bank obtained this way is counted twice. Both types of exceptional local bank have exactly the two triangles shown by the examples (in the six-digit case the local graph has the two triangles at the ports). Any single deletion leaves at least one triangle, identifying the exceptional group: every other group was a path. If the deletion was in that group, its unique eligible extra bank specifies the missing edge. Otherwise the depleted ordinary group is located by its edge count and the two degrees that fell below the fixed port-path degree sequence specify the unique missing edge. Thus there are exactly **2,495,375,998,976 distinct clean banks extendible to such an optimal erasure bank**, with both levels inside the original 288 and all 27 links retained. The count does not assert that every optimal clean bank extends.

## Replay of the optimal-family census
```js
const B=[[26,3,4,8],[10,19,7,20],[1,22,16],[6,7,26,1],[8,3,6,23],[8,21,10],[10,26,13,5],[23,6,1,18],[7,17,9,15],[13,16,8,20],[15,9,12],[19,24,23],[18,13,24,0],[12,5,22],[24,0,12],[4,18,17],[2,22,11,5],[13,4,17,21],[0,11,19],[2,14,18,16],[21,20,25],[15,9,12],[2,14,24,5],[25,17,6],[3,11,2,4],[3,14,22],[0,25,23,11]];
const cycle=[0,5,20,1,3,8,10,21,13,2,9,6,17,23,15,7,4,25,19,16,22,11,12,14,18,26,24];
const rim=[8,21,20,7,7,9,15,12,22,16,13,13,17,17,18,23,3,14,2,2,24,24,24,0,0,11,3];

const boxes=[[6,1,"02 04 13 15 24 25 34 35"],[6,2,"02 04 13 14 15 25 34 35"],
 [8,1,"02 03 12 14 25 36 37 46 47 56 57"],[8,2,"02 03 12 14 16 35 37 46 47 56 57"]];
const profile=[0,0,0,0];
for(let i=0;i<27;i++){
 const l=cycle[i],prev=rim[(i+26)%27];
 if(!B[l].includes(prev)||!B[l].includes(rim[i]))throw Error("port");
 profile[2*(B[l].length-3)+ +(prev!==rim[i])]++;
}
if(String(profile)!=="3,9,4,11"||!B[0].includes(3)||!B[0].includes(8))throw Error("chart");
function components(n,E){
 const color=Array(n).fill(-1), out=[];
 for(let i=0;i<n;i++)if(color[i]<0){
  const seen=[i];color[i]=0;let odd=false;
  for(let j=0;j<seen.length;j++){
   const q=seen[j];
   for(const [a,b] of E){const v=q===a?b:q===b?a:-1;if(v<0)continue;
    if(color[v]<0){color[v]=color[q]^1;seen.push(v);}
    else if(color[v]===color[q])odd=true;}
  }
  out.push(odd);
 }
 return out;
}
const out=boxes.map(([n,p,s])=>{
 const E=s.split(" ").map(w=>Array.from(w,Number));let path=0,special=0;
 for(let m=0;m<1<<E.length;m++){
  const A=E.filter((_,i)=>m>>i&1);
  if(A.length===n-1){
   const D=Array(n).fill(0);for(const [a,b] of A){D[a]++;D[b]++;}
   if(D.every((d,u)=>d===(u===0||u===p?1:2))&&components(n,A).length===1)path++;
  }
  if(A.length===n){
   const F=[...A,[0,p]];
   if(F.every((_,i)=>components(n,F.filter((_,j)=>j!==i)).every(Boolean)))special++;
  }
 }
 return [path,special];
});
if(JSON.stringify(out)!=="[[2,1],[2,0],[4,0],[2,1]]")throw Error(out);
if(14n*2n**30n!==15032385536n)throw Error("count");
```
