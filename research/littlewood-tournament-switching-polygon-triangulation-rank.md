# Tournament switching is the diagonal-cover problem for polygon triangulations

Label the vertices of a convex n-gon in order. An oriented edge is encoded by its reversal bit relative to the increasing orientation. A triangle read is the XOR of its three reversal bits (not the indicator for a directed cycle). A switch adds a vertex cut to the edge vector, preserving the reads. Triangle reads from the fan at 0 recover every edge among 1,…,n−1 after switching the star at 0 to zero. Thus a full read determines a labeled switching class with dimension binom(n−1,2), not an unlabeled isomorphism class.

**Exact rank.** For any nonempty bank of triangulations, its triangle reads have rank **1 + the number of distinct diagonals used**. In the edge-cycle space let P be the boundary polygon and, for each diagonal e, let C_e be e plus the clockwise boundary arc from its smaller to its larger label. Their independence is immediate from the unique diagonal coordinate of C_e, followed by the nonzero boundary P. In a triangulation, P is the XOR of all triangular boundaries. Each C_e for an included diagonal is the XOR of the faces on one side of that diagonal. Conversely every read belongs to the cycle space of the graph made of the polygon and the selected diagonals. That graph is connected with n+d edges, so its cycle rank is d+1. This gives both inequalities and shows that missing diagonals are the *entire* kernel, one free bit per missing diagonal.

**Minimum number of triangulations.** For n≥4 it is ceil(n/2). There are n(n−3)/2 diagonals and each triangulation sees n−3. For attainment, assign each chord (a,c) to the class a+c mod n. Pair consecutive residue classes, leaving one singleton when n is odd. Chords with alternating endpoints a<b<c<d have sum difference (b−a)+(d−c), which lies in [2,n−2]. Thus no two in one paired class cross. Extend each page to a triangulation. This is the convex-book construction behind the [Bernhart–Kainen complete-graph book-thickness result](https://www.sciencedirect.com/science/article/pii/0095895679900212), with a different readout: polygon faces recover switching data exactly when the pages cover all diagonals. The triangle n=3 needs one triangulation.

**The number 42.** A heptagon has Catalan(5)=42 triangulations and a 15-bit switching class. No three triangulations recover it (rank at most 13; the replay reaches 13). Exactly **238** unordered four-triangulation banks recover all 15 bits. For example, label vertices 0…6:
```
456 346 236 126 016
234 245 125 156 016
012 023 345 356 036
123 134 014 045 056
```
The planar triangulation structure gives a proof, not a numerical inference from the [independent tetrahedron/frieze overlap dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/71e5868eefe18a295c41ccb894cf9ab337966043/abstract-concepts/tournament-tetrahedron-frieze-mc3-overlap-coordinate.md). In particular no anonymous triangle-count data are assumed adequate. The same cycle-basis argument works for additive oriented edge readings over any field by respecting boundary signs, but arbitrary nonlinear tournament reads need not have this rank.

```js

const N=7;
function tris(a,b){
 if(b-a<2)return [[]];
 let out=[];for(let c=a+1;c<b;c++)for(const L of tris(a,c))for(const R of tris(c,b))out.push([...L,...R,[a,c,b]]);
 return out;
}
const T=tris(0,N-1), E=[];for(let i=1;i<N;i++)for(let j=i+1;j<N;j++)E.push([i,j].join());
const m=t=>t.reduce((r,i,k)=>r|t.slice(k+1).reduce((u,j)=>i?u|1<<E.indexOf([i,j].join()):u,0),0);
const rank=A=>{const B=[];for(let x of A){while(x){let k=31-Math.clz32(x);if(B[k])x^=B[k];else{B[k]=x;break;}}}return B.filter(Boolean).length;};
const A=T.map(t=>t.map(m)), H=[{},{}];
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)for(let k=j+1;k<T.length;k++){
 const x=rank([...A[i],...A[j],...A[k]]);H[0][x]=(H[0][x]??0)+1;
 for(let l=k+1;l<T.length;l++){const x=rank([...A[i],...A[j],...A[k],...A[l]]);H[1][x]=(H[1][x]??0)+1;}
}
if(T.length!==42||H[1][15]!==238||Math.max(...Object.keys(H[0]).map(Number))!==13)throw Error("heptagon");

```
