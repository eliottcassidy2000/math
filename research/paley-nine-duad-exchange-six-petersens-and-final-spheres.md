# The nine-clock exchange graph has six intrinsic Petersen deletions

The [prime-subline calculation](https://github.com/eliottcassidy2000/math/blob/5adcb32a74414770c9b6d2233157c1d92d5acdfc/research/paley-prime-power-face-gluing-prime-sublines-and-components.md) gives 15 tetrahedral components for the positive F₉ structure. The [final-gluing criterion](https://github.com/eliottcassidy2000/math/blob/daab41b27fa31095e90e3d9663142353882d4adb/research/paley-minimal-final-gluing-hypertrees-and-exact-history-fibers.md) is especially simple here: every named direction pair supplies exactly two physical edge copies in total. Thus it can either remain fixed or be switched once, and a minimal connected final gluing is a spanning tree of the component exchange graph. This is a count of distinct marked pairing specifications, not of switch orderings, and not of unmarked spheres.

The exchange graph is precisely KG(6,2): its vertices are the 15 pairs of six symbols, adjacent when disjoint. Here is a reproducible intrinsic identification. Each component is a four-point prime subline. Two different components are adjacent iff their sublines intersect in a pair. The short F₉ replay below recovers the six independent sets of size five in this graph. Every component lies in two such sets, the resulting pairs are all distinct, and exchange adjacency is precisely disjointness of those pairs. No particular naming of the six sets is needed.

This gives **exactly six induced Petersen graphs**. Remove one of the six independent sets: its complement comprises pairs avoiding the corresponding symbol, with adjacency KG(5,2). Conversely in any induced cubic subgraph on ten vertices, the ten vertices have three neighbors each outside. That exhausts the degree sum 6·5 of the five removed vertices, so they must form one of the six independent sets. For the complementary local split, the six neighbors of a marked pair induce three disjoint edges; its eight nonneighbors induce K_(4,4) minus the matching, the cube. Thus Petersen, tetrahedral components, and a cube occur here in distinct explicit roles. Compare the [oriented triple level-five cover](https://github.com/eliottcassidy2000/math/blob/b496cb57032a9b09af8ad10373cc5f5dbffa58a5/research/level-five-oriented-triples-dodecahedral-petersen-cover.md) and the [Petersen orientation ledger](https://github.com/eliottcassidy2000/math/blob/5c76c526eca1abbfc371eb6425e117a6e0f733dd/research/petersen-six-face-returns-orientation-cover.md).

For the count, let H be the six-symbol versus 15-pair incidence matrix. The exchange adjacency is J−H^T H+I. Since HH^T=4I+J, its adjacency eigenvalues are 6 once, −3 five times, and 1 nine times. Thus the number of **orientation-preserving final marked spheres** achieved in the minimum 14 switches is (9^5·5^9)/15 = **3^9·5^8**. The number of histories is exactly 14! times that number (all permutation cycles here have length two), unlike the general 27-clock case. Maintaining a fixed orientation on each original tetrahedron chooses one crossed assignment per paired edge.

```js
function add(x,y){return (x%3+y%3)%3+3*((x/3|0)+(y/3|0))%9;}
function neg(x){return add(x,x);}
function mul(x,y){let a=x%3,b=x/3|0,c=y%3,d=y/3|0;return ((a*c-b*d)%3+3)%3+3*((a*d+b*c)%3);}
const pp=Array.from({length:10},(_,i)=>i===9?[1,0]:[i,1]), sq=new Set(Array.from({length:8},(_,i)=>mul(i+1,i+1)));
const inv=Array(9);for(let i=1;i<9;i++)for(let j=1;j<9;j++)if(mul(i,j)===1)inv[i]=j;
const det=(u,v)=>add(mul(u[0],v[1]),neg(mul(u[1],v[0])));
const bl=new Map;
for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++){
 const A=pp[a],B=pp[b],C=pp[c];if(!sq.has(mul(mul(det(A,B),det(B,C)),det(C,A))))continue;
 const D=A.map((u,i)=>add(mul(det(C,B),u),neg(mul(det(A,C),B[i]))));const d=D[1]?mul(D[0],inv[D[1]]):9, L=[a,b,c,d].sort((a,b)=>a-b);bl.set(L.join(),L);
}
const blocks=[...bl.values()].sort((a,b)=>a.join().localeCompare(b.join()));
const adj=blocks.map(a=>blocks.map(b=>a.filter(x=>b.includes(x)).length===2));
const ind=[];
for(let m=0;m<1<<15;m++){let s=Array.from({length:15},(_,i)=>i).filter(i=>m>>i&1);if(s.length===5&&s.every(i=>s.every(j=>!adj[i][j])))ind.push(s);}
const duads=blocks.map((b,i)=>ind.map((s,j)=>s.includes(i)?j:-1).filter(k=>k!==-1));
if(blocks.length!==15||ind.length!==6||duads.some(a=>a.length!==2)||new Set(duads.map(a=>a.join())).size!==15||adj.some((row,i)=>row.some((e,j)=>e!==(i!==j&&duads[i].every(x=>!duads[j].includes(x))))))throw Error("no duads");

console.log({blocks,ind,duads});
```
