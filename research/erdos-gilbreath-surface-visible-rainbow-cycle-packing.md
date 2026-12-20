# On triangulated surfaces, the visible-color maximum is a dual cycle packing

Use the [column-visible rainbow criterion](https://github.com/eliottcassidy2000/math/blob/780c4193f6f68940d4e22579f1670a352569e82f/research/erdos-gilbreath-contingency-visible-rainbow-gate.md) on the incidence table of a finite connected closed simplicial triangulated surface: one row per surface vertex, one column per triangular face, and entry 1 when they meet. A pair of rows can swap across a column exactly when they form a surface edge. Set internal row colors to one fixed color so that only the surface triangles constrain the active cross-row palette.

Let E,F be the edge and face counts, let G* be the cubic dual graph, and let ν(G*) be the maximum number of vertex-disjoint cycles in G*. Then the maximum number of distinct **active cross colors** that still allow an independent categorical tree law is exactly

    E − F + ν(G*) = V − χ(surface) + ν(G*).

This count ignores color names attached to inactive pairs of rows. It is about an abstract repair chart, not a geometrical obstruction to prime runs.

## Proof

At each face choose a pair of equally colored sides. Regard each surface edge as a vertex of an equality graph; the choice at a face contributes one equality edge. No two faces select the same pair of sides in a simplicial triangulation. Each surface edge has two faces, so the equality graph has maximum degree two. With F chosen equality edges, its component count is E−F plus the number of cycle components. Each equality cycle is a dual cycle: its surface edges are the dual edges and its successive equality steps are the dual vertices. Distinct equality cycles use distinct faces. Thus every valid coloring uses at most E−F+ν colors.

Conversely, take a maximum vertex-disjoint dual cycle packing and for each of its faces select the two sides whose dual edges lie on that cycle. At any remaining face select any two sides. A selected cycle cannot be merged by the later choices: both incidences of each of its surface edges are already in its cycle faces. Give distinct colors to the components of the equality graph. Each face then has a repeated color, and the maximum is reached.

## Three Platonic cases

| triangulated sphere | dual cycle packing | maximum cross colors |
|---|---:|---:|
| tetrahedron | 1 | 3 |
| octahedron | 2 | 6 |
| icosahedron | 3 | 13 |

For the tetrahedron the dual K4 has at most one cycle; for the octahedron its dual cube has girth four and two disjoint facial squares. In the icosahedron the dual has 20 vertices and girth five, so packing four cycles would require four disjoint pentagons. The following complete small replay finds all twelve pentagons, a packing of three, and no packing of four. This is a column-incidence mechanism for the tetrahedron-to-icosahedron comparison, rather than an equality of the underlying permutation charts.

```js
const F=[];for(let i=0;i<5;i++){let j=(i+1)%5;F.push([10,i,j],[11,i+5,j+5],[i,j,i+5],[j,i+5,j+5]);}
const A=F.map((f,i)=>F.flatMap((g,j)=>i!==j&&f.filter(x=>g.includes(x)).length===2?[j]:[]));
const C=new Set();let short=20;
function walk(q){for(let b of A[q.at(-1)]){if(b===q[0]&&q.length>=3){short=Math.min(short,q.length);if(q.length===5)C.add(q.reduce((s,x)=>s|(1<<x),0));}if(q.length<5&&b>q[0]&&!q.includes(b))walk([...q,b]);}}
for(let i=0;i<A.length;i++)walk([i]);
let max=[];function pack(i,u,q){if(q.length>max.length)max=q;for(let j=i;j<C.size;j++){let x=[...C][j];if(!(u&x))pack(j+1,u|x,[...q,x]);}}
pack(0,0,[]);
if(short!==5||C.size!==12||max.length!==3)throw Error("dual packing");
console.log(max.map(x=>A.flatMap((_,i)=>(x&(1<<i))?[i]:[])));
```
