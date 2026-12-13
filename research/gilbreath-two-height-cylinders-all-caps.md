# Beyond the first pair of pants: two-height walk graphs at every cap

**Exact graph and topological result.** Extend [Shannon's first theta transition](https://github.com/eliottcassidy2000/math/commit/367523cd9d07a220d2643b249b357ba349dbabd3), following the marked-carrier approach in the [cross-session atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). No claim that prime gaps realize all such walks.

Let G_C have heights 0 through C and edges when the difference is a or b, with integers 0<a<b. Put g=gcd(a,b), m=a+b, A=a/g, B=b/g and q=A+B. At C=m−1 there are g base cycles of length q. For C≥m−1:

- **An integral cycle basis:** one base winding circuit for each residue mod g, and one square for every integer 0≤h≤C−m: h→h+a→h+m→h+b→h. The cycle rank is g+C−m+1. When the cap raises from v−1 to v≥m, the two newly incident edges are to v−a and v−b; the square based at v−m joins their endpoints along old edges. Eliminating a circulation's coefficient on the newest edges therefore proves the assertion over Z, not just on rational rank. Filling all squares leaves precisely the g winding classes, with no torsion. In fact each new square and its top vertex deform-retract onto the old two-edge arc, so the filled complexes retract to the base circuits.
- **Cylinder embedding at all caps:** on the component of residue r, write h=r+g(Ax+By). The lifts (x,y) in the unit square lattice differ by the primitive vector (B,−A). Quotient the plane grid by that translation. The result is a square-tiled cylinder with a height function; G_C is its finite height band. This is a planar embedding for each component. Its regular neighborhood has genus zero and, across all components, exactly 2g+C−m+1 boundary circles, by Euler characteristic (for C≥m−1). Each cap increment adds a boundary circle in one component, not a handle. This excludes a Petersen subgraph at **every** cap by planarity, rather than only for the first theta shape.
- **Odd girth is a winding property:** a closed walk with signed a- and b-step counts (u,v) has Au+Bv=0, so (u,v)=(B,−A)w. Its length parity equals qw mod 2 and length is at least q|w|. If q is odd, the odd girth is exactly q, realized by the base cycle; if q is even the graph is bipartite. Reduction modulo q followed by multiplication by A^{-1} maps each height component to the q-cycle, so the chromatic number is exactly 3 or 2 accordingly. Adding small contractible squares never buys a shorter odd cycle.

## Which marks are not homological

A closed walk has long-step count Aw mod 2, as in the first-theta voltage. Every square has zero winding and two marked long steps. Thus when the whole mark word is read by a Lucas row with all coefficients odd (depth 2^k−1), the resulting parity on that closed walk is Aw mod 2. A general sparse Lucas row is not a homology read.

There is a sharper arithmetic distinction. **Only when the walk gives raw normalized gap heights**, the corresponding running prime-label residue is updated by 2(h+1) before taking the edge from h. The square based at h causes raw displacement 8(h+1)+4m even though it has zero winding. The sum is the same upon reversing traversal, not its negative. Even an edge followed by its reversal advances the raw label by 2(h+k+2) on edge {h,k}. For C≥m−1 every odd prime sees some such nonzero backtrack displacement: the a-edges based at 0 and 1 both exist, and their displacements differ by 4. Thus the raw wheel cannot factor through graph homotopy or the square-filled winding group. It must retain the ordered height walk or running residue. At deeper difference rows there is no direct raw-label update from the heights alone.

For example a=1,b=4,C=9 has one winding circuit, five square generators, and seven boundary circles in its thickening, still with odd girth five. The square at height 0 has raw displacement 28 despite its winding being zero. This provides a direct planar geometry dictionary without a Petersen or prime-realizability inference.

Replay: 6,318 cap graphs and 78,975 oriented square-displacement checks.
```js
function replay(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0, cycles=0;
for(let a=1;a<=18;a++)for(let b=a+1;b<=23;b++)for(let C=a+b-1;C<=a+b+24;C++){
 const g=gcd(a,b),m=a+b;
 const adj=Array.from({length:C+1},(_,h)=>[h-a,h+a,h-b,h+b].filter(j=>0<=j&&j<=C));
 const seen=new Set();let comp=0;
 for(let h=0;h<=C;h++)if(!seen.has(h)){comp++;seen.add(h);let q=[h];for(let i=0;i<q.length;i++)for(const j of adj[q[i]])if(!seen.has(j)){seen.add(j);q.push(j);}}
 const e=adj.reduce((s,v)=>s+v.length,0)/2;
 if(comp!==g||e-(C+1)+comp!==g+C-m+1)throw Error([a,b,C]);
 for(let h=m;h<=C;h++){const q=[h-m,h-b,h,h-a];if(q.some((j,i)=>!adj[j].includes(q[(i+1)%4])))throw Error("square");let d=q.reduce((s,v)=>s+2*(v+1),0);if(d!==8*(h-m+1)+4*m)throw Error("voltage");cycles++;}
 const q=m/g;for(let h=0;h<=C;h++)for(const j of adj[h])if(![1,q-1].includes((((j-h)/g*(function(){let v=1;while((v*a/g)%q!==1)v++;return v;})())%q+q)%q))throw Error("cycle map");
 checks++;
}
return {checks,cycles};
}
console.log(replay());
```
