# A voltage on two sides of one triangle makes the two-match bound sharp

[Hadamard's single remaining ternary moment template](https://github.com/eliottcassidy2000/each-problem/blob/d07a2431c9bdb071e4e2f5bd5928215a8c8bf757/erdos-600/ternary-third-match-one-moment-template.md) **does have a physical lift**. The lift is simpler than its first-moment coordinates: mark just two sides of one old triangle. Moreover it obstructs three simultaneous old-wedge matchings even under the exact lifted compatibility test. In fact **at most 2N/81 additions can close an old wedge**, whether or not they form a matching. This bound does not count additions with zero old witnesses.

## Triangle seed, any cyclic deck

In the 81-point affine-polar graph (nonzero singular differences for Q=ab+c²+d²), choose the old triangle with vertices a=1,b=4,c=7, in little-endian ternary coordinates. For a cyclic deck Z/m, m≥2, give a→b and a→c voltage +1, their reversals −1, and every other old edge voltage zero. The triangle sums to zero, and no other triangle contains a marked edge because each old edge is in exactly one base triangle. The cover is triangle-preserving. The path 1→0→3→4 has voltage zero and closes through 4→1, giving total voltage −1. Since that generates the deck and the base is connected, the cover is connected.

Any vertex outside the chosen triangle is adjacent to at most one of its vertices: adjacency to two would give a second common neighbor for their old edge. Across a base nonedge there are six old routes. A route with nonzero voltage must use a marked old edge, so one of its endpoints is in the marked triangle, and its outside endpoint is a neighbor of the other end of the marked edge. There is exactly one such route. All other routes give zero. A base nonedge not of this type has all six returns zero. Thus the only eligible base pairs are obtained by walking from a triangle vertex along a marked edge and then to an outside neighbor. There are 18 outside neighbors per triangle vertex, so these four directed marked edges give **72 base pairs**, each with return multiplicities 5 and 1. The unique eligible fiber matching uses the single shifted return. Every individual eligible edge has exactly one old two-step witness.

## Why no collection of old-wedge insertions can exceed 2m

Every old-wedge added edge in any cap-two no-deletion augmentation must have one or two old witnesses (existing triangles cannot be removed). Therefore all its old-wedge additions must be among the individual eligible edges above. Its unique old two-path charges one lifted old edge lying over {1,4} or {1,7}. There are exactly 2m such lifted old edges. Each already has one page and can receive at most one more. Distinct selected new edges meeting the same old edge in this way give distinct added pages; they cannot make the same triangle because each witness triangle uses just one new edge. Hence at most 2m old-wedge insertions, with no disjointness assumption on the proposed insertion set.

The upper bound is attained: use the full eligible matchings at gaps {0,4} and {2,7}. Both have unique witness at 1. The endpoint pairs are disjoint. Their charged old base edge sets are {01,14} and {12,17}, also disjoint. Hence their union is a matching of size 2m and no old edge receives two additional pages. Since N=81m, the exact old-wedge optimum is **2N/81**, simultaneously for every m≥2.

In particular the result is sharp for arbitrary connected ternary covers and the general regular-deck escape theorem. It does not give an extremal Erdős #600 example outside this fixed-base framework, and makes no claim about insertions that also delete old edges. Without the old-witness restriction there are many more permissible edges: two distinct vertices in the same fiber have no old common neighbor, because each old base edge lifts to a matching. An arbitrary matching in each fiber therefore adds 81⌊m/2⌋ edges with no new triangles.

## Why this is the remaining first-moment template

For m=3, the nonzero route in each of the 72 gaps is the first moment, in multipliers ±1 with the orientation chosen from the elementary voltage. This matches the signed direction printed by Hadamard's replay. Solving that direction in the spanning-tree gauge gave a 36-edge representative: the outward edges from 4 and 7 to all 18 neighbors outside the marked triangle have voltage +1. Subtracting the coboundary of the potential equal to −1 at 4 and 7 and zero elsewhere leaves just the two marked old edges above. The replay checks the complete signed template and the charged-edge bottleneck directly.

```js
const V=Array.from({length:81},(_,i)=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3));
const mod=x=>(x%3+3)%3,Q=([a,b,c,d])=>mod(a*b+c*c+d*d),D=(i,j)=>Q(V[i].map((x,k)=>x-V[j][k])),G=V.map((_,i)=>V.map((_,j)=>i!==j&&D(i,j)===0));
const pairs=V.flatMap((_,i)=>V.map((_,j)=>[i,j]).filter(([i,j])=>i<j&&!G[i][j]));
function compat(e,f){if(new Set([...e,...f]).size<4)return false;for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]])return false;return true}

const marked=new Set(["1,4","1,7"]),W=V.map(()=>new Uint8Array(81));
for(const [x,y] of [[1,4],[1,7]]){W[x][y]=1;W[y][x]=2;}
let Ts=0;
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(G[x][y])for(let z=y+1;z<81;z++)if(G[x][z]&&G[y][z]){
 if((W[x][y]+W[y][z]+W[z][x])%3)throw Error("triangle");Ts++;
}
const charges=new Map(),F=[];
for(const [x,y] of pairs){const w=[[],[],[]];for(let z=0;z<81;z++)if(G[x][z]&&G[z][y])w[(W[x][z]+W[z][y])%3].push(z);
 const m=(w[1].length+2*w[2].length)%3;if(m)F.push([x,y,m]);
 if(w[0].length===6)continue;
 const i=w.findIndex(r=>r.length===1);
 if(i<=0||w[0].length!==5)throw Error("eligible profile");
 const z=w[i][0],E=[[x,z],[y,z]].map(t=>t.sort((a,b)=>a-b).join(","));
 if(E.filter(a=>marked.has(a)).length!==1)throw Error("charge");
 charges.set([x,y].join(","),E);
}
if(Ts!==270||charges.size!==72||JSON.stringify(F)!==JSON.stringify([[0,4,1],[0,7,1],[1,3,1],[1,5,1],[1,6,1],[1,8,1],[1,9,1],[1,11,1],[1,14,1],[1,15,1],[1,18,1],[1,20,1],[1,23,1],[1,24,1],[1,27,1],[1,29,1],[1,32,1],[1,33,1],[1,36,1],[1,38,1],[1,39,1],[1,44,1],[1,45,1],[1,47,1],[1,48,1],[1,53,1],[1,54,1],[1,56,1],[1,59,1],[1,60,1],[1,63,1],[1,65,1],[1,66,1],[1,71,1],[1,72,1],[1,74,1],[1,75,1],[1,80,1],[2,4,1],[2,7,1],[4,12,2],[4,17,2],[4,21,2],[4,26,2],[4,30,2],[4,35,2],[4,41,2],[4,42,2],[4,50,2],[4,51,2],[4,57,2],[4,62,2],[4,68,2],[4,69,2],[4,77,2],[4,78,2],[7,12,2],[7,17,2],[7,21,2],[7,26,2],[7,30,2],[7,35,2],[7,41,2],[7,42,2],[7,50,2],[7,51,2],[7,57,2],[7,62,2],[7,68,2],[7,69,2],[7,77,2],[7,78,2]]))throw Error("template");
const G1=charges.get("0,4"),G2=charges.get("2,7");
if(G1.some(e=>G2.includes(e)))throw Error("two matchings");
console.log({triangles:Ts,eligible:charges.size,chargeBudgetPerSheet:marked.size});
```
