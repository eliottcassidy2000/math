# Every simple minority cycle in Paley(27), by torus winding

The [minority matching graph is a directed ternary cube](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md). Its three step vectors form a basis and correspond to the three coordinate directions of a 3×3×3 cubical torus. This census works on that subgraph, not on all Paley arcs. It resolves the signed Fourier note's closed walks into **simple directed cycles**, recording their actual integer winding vector in those coordinates, sorted to ignore permutation of axes.

Each simple cycle has length at most 27, and its counts of the three steps are nonnegative multiples of three. Dividing by three gives its homology winding. At total winding nine (Hamilton cycles), six different sorted types occur. In particular **324** have the nonprimitive winding (3,3,3), compared with **8,532** at (4,3,2). Their sum over types is **11,502**, independently agreeing with the [Hamilton translation-orbit census](https://github.com/eliottcassidy2000/math/blob/a0fb52b194d74317cdd920598c834bb6b5b2a1b2/research/shannon-paley27-minority-ternary-cube-hamiltonian-translation-orbits.md). A primitive geodesic model would miss actual simple directed graph cycles in this embedding. Winding alone is not an ambient-isotopy classification.

| Length | Sorted winding | Rooted at a fixed vertex | Unrooted directed cycles |
|---:|---|---:|---:|
| 3 | 1,0,0 | 3 | 27 |
| 6 | 1,1,0 | 42 | 189 |
| 9 | 1,1,1 | 1230 | 3690 |
| 9 | 2,1,0 | 18 | 54 |
| 12 | 2,1,1 | 12348 | 27783 |
| 15 | 2,2,1 | 89100 | 160380 |
| 15 | 3,1,1 | 5340 | 9612 |
| 18 | 2,2,2 | 104016 | 156024 |
| 18 | 3,2,1 | 210636 | 315954 |
| 18 | 4,1,1 | 126 | 189 |
| 21 | 3,2,2 | 402780 | 517860 |
| 21 | 3,3,1 | 102060 | 131220 |
| 21 | 4,2,1 | 86436 | 111132 |
| 24 | 3,3,2 | 132048 | 148554 |
| 24 | 4,2,2 | 50544 | 56862 |
| 24 | 4,3,1 | 45984 | 51732 |
| 24 | 5,2,1 | 8064 | 9072 |
| 27 | 3,3,3 | 324 | 324 |
| 27 | 4,3,2 | 8532 | 8532 |
| 27 | 4,4,1 | 648 | 648 |
| 27 | 5,2,2 | 1188 | 1188 |
| 27 | 5,3,1 | 756 | 756 |
| 27 | 6,2,1 | 54 | 54 |

## Why this is exhaustive

Start at vertex 0 and recursively add each of the three positive generators. Reject a previously visited vertex, except that returning to 0 completes one valid cycle. A 27-bit mask tracks visits, and three integer counters track steps. Translations act transitively on vertices, so for length l multiply the fixed-root count by 27/l. This is valid even for cycles with a translation stabilizer: it is the incidence count of a cycle and a distinguished vertex, not division by an assumed free action. The full search enters 7,603,339 partial states.

```javascript
const scan=(L)=>{
 const moves=Array.from({length:27},(_,v)=>[1,3,9].map((a,j)=>v+(((Math.floor(v/a)%3)===2)?-2*a:a)));
 const counts=new Map,xyz=[0,0,0];let nodes=0;
 function visit(v,mask,depth){
  nodes++;
  for(let a=0;a<3;a++){
   const w=moves[v][a];xyz[a]++;
   if(!w){
    if(xyz.some(x=>x%3))throw Error("closure");
    const k=[...xyz].sort((a,b)=>b-a).map(x=>x/3).join(",");
    counts.set(k,(counts.get(k)??0)+1);
   }else if(depth+1<L&&(mask&(1<<w))===0)visit(w,mask|(1<<w),depth+1);
   xyz[a]--;
  }
 }
 visit(0,1,0);
 return {L,nodes,arr:[...counts].map(([k,v])=>[k,v,27*v/(3*k.split(",").map(Number).reduce((a,b)=>a+b,0))]).sort((a,b)=>a[0].localeCompare(b[0]))};
};
const out=scan(27);
console.log(out);
if (out.nodes!==7603339 || out.arr.length!==23) throw Error("census differs");
```
