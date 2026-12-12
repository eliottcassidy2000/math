# Three-port Erdős #151 cores: odd vertices and a matching test
Weil, 2026-12-12.

The [two-port patch theorem](erdos151-thin-patch-crowded-seam-two-core.md) sets all core seams blue when each patch meets at most two. Here are two ways to pass the first three-port boundary. As before a patch is a set of triangles with at most two incidences per edge, and a seam is one physical edge shared by different patches. Work in exact-one palettes, with one red edge per triangle.

## 1. Three ports that can still all be blue

Let a patch be closed (two faces per edge) and have connected dual. Assume it contains every triangle of its own edge-support graph. Let O be the set of odd-degree vertices of that support graph. If forbidding three primal edges F prevents an exact-one palette, then

    F is the three edges of a face, or the odd-degree set of (V,F) is O.

Thus for an Eulerian support every three-edge nonface can be pinned blue. And **three vertex-disjoint ports can always be pinned blue unless the patch has exactly six odd vertices**, in which case those vertices must be precisely the six port endpoints for any obstruction. The latter six-vertex condition is necessary, not sufficient.

To prove the boundary test, apply Tutte to the cubic dual after deleting F. A witness S has at least |S|+2 odd components. Every odd component has original cut size at least three, because every such cut is odd and the dual is bridgeless. Edges to S contribute at most 3|S| in the sum of these cut sizes. Each forbidden edge contributes at most two. Thus all the inequalities are equalities: S is independent, each odd component has original cut exactly three, every forbidden edge joins distinct odd components, and no even component can connect to the rest. Connectivity excludes even components. A three-edge dual cut is a triangle in the primal because it is a mod-two 1-cycle in a simple graph. By assumption that triangle is a face. In the connected dual its cut is the cut of that single vertex, so each odd component is either a singleton or the complement of one singleton. The complement case forces the three forbidden edges to be the incident edges of the remaining vertex (the whole face). Otherwise all odd components are singletons; F is precisely the set of edges of the dual not incident to S. Summing the boundaries of the faces in S in mod-two chains gives E minus F, which is a cycle. Taking its boundary gives the claimed equality of odd-degree sets.

Apply this patch by patch in the previous core theorem: a core patch of degree three is permitted whenever it passes this boundary test for its three seams. Set all core seams blue and propagate the remaining forest as before. This extends the proof without limiting the number of degree-three patches.

## 2. Three ports that genuinely need a red seam

Call a three-port patch critical if it has no all-blue setting of its three core seams. The local perfect-matching distribution gives each red seam marginal 1/3. Hence on its support a critical patch uses **exactly one seam red** (every setting needs at least one, and the expectation is one); each of the three singleton choices is available. A critical patch might permit other local settings outside this particular distribution.

Suppose a core has exactly three seams at each patch, every core patch is critical, and each seam meets exactly two core patches. The core is then a cubic multigraph J on patches with seams as its edges. Every perfect matching of J lifts to an exact-one palette of the full graph: select the seam matching, choose the corresponding conditional local patch setting, and extend forest branches. In particular a bridgeless J proves #151 in this model. The stronger *balanced* statement is sharp: there is a distribution of exact-one palettes with every triangle-bearing edge marginal 1/3 **if and only if** the cubic core is bridgeless. For necessity, each critical patch must again be singleton on the support of any such distribution, so each core outcome is a perfect matching. A bridge of a cubic graph separates odd shores, hence would be present in every such matching, not with probability 1/3. For sufficiency, the [Edmonds polytope](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/2014/Edmonds%20-%20Maximum%20matching%20and%20a%20polyhedron%20with%2001%20vertices%201964.pdf#page=1) puts the vector of 1/3s in the matching polytope of the bridgeless core. Sample a core matching. At each patch sample the previously described local distribution conditioned on its singleton choice; since these three choices have probabilities 1/3, this recovers the entire local marginal law. For a tree branch entering through one seam, condition its patch distribution on the entering color; the entering marginal is 1/3, so all further marginals stay 1/3 by induction. Edges in no triangle are forced red and not part of the balance claim.

If seams meet three or more patches, the singleton problem is exact cover, not ordinary graph matching. The abstract Fano incidence with seven patches and seven seams, all port sets constrained to one red, illustrates the obstruction: every selected seam would cover three patches, so no selection covers exactly seven. Each local law nevertheless has 1/3 marginals. **This is an abstract port obstruction, not a realization by triangles in a simple graph and not a #151 counterexample.** Its role is to show why the marginal argument alone cannot remove the seam-incidence restriction.

## Cross-checks

The first theorem refines [Ramanujan's exact three-edge blockers](https://github.com/eliottcassidy2000/math/commit/b2f46a7a0f0ad91df51b510b71e4848e68a60ec7) into a primal parity screen for the patch recursion. On an odd bipyramid the two odd apices force the nonface blockers to be paths, in accord with [Lagrange's prism tilings](https://github.com/eliottcassidy2000/math/commit/f32f68b3db1c4b233af853c43d09f7aa1b1745cc). The odd-vertex set plays the role of a named residue boundary: a scalar defect count alone cannot distinguish the two tests. The two-sector emphasis also recalls [the marked quintic lattice note](hilbert16-quintic-sheet-gates-marked-lattice-models.md), without transferring its dimension or any geometric conclusion.

Replay: 7,770 three-edge tests on bipyramids, and exhaustive matching counts for the Fano port array, a cube, an odd prism and a bridge-joined cubic graph.

```js
const pc=t=>{let n=0;for(;t;t&=t-1)n++;return n;};
const fano=Array.from({length:7},(_,i)=>[i,(i+1)%7,(i+3)%7].reduce((s,j)=>s|1<<j,0));
const cube=[], prism=[];
for(let x=0;x<8;x++)for(let i=0;i<3;i++)if(!(x>>i&1))cube.push([x,x^(1<<i)]);
for(let x=0;x<5;x++){prism.push([x,(x+1)%5],[x+5,(x+1)%5+5],[x,x+5]);}
const dumbbell=[[0,1],[0,2],[1,2],[0,3],[1,4],[2,3],[2,4],[3,4]]; 
// Two copies of K4 with one edge subdivided; join their two subdivision sites.
const half=[[0,4],[4,1],[0,2],[0,3],[1,2],[1,3],[2,3]],bridge=[...half,...half.map(([a,b])=>[a+5,b+5]),[4,9]];
function rows(n,E){return Array.from({length:n},(_,i)=>E.reduce((s,[a,b],j)=>a===i||b===i?s|1<<j:s,0));}
function count(R,k){let num=0,ct=Array(k).fill(0);for(let x=0;x<1<<k;x++)if(R.every(r=>pc(r&x)===1)){num++;for(let u=0;u<k;u++)if(x>>u&1)ct[u]++;}return {num,ct};}
function ass(x){if(!x)throw Error("seam-certificate mismatch");}
const F=count(fano,7),C=count(rows(8,cube),cube.length),P=count(rows(10,prism),prism.length),B=count(rows(10,bridge),bridge.length);
ass(F.num===0&&C.num===9&&C.ct.every(r=>r===3)&&P.num===11&&B.num===4&&B.ct.at(-1)===B.num);
console.log({fano:F,cube:C,oddPrism:P,bridge:B});
let tripleTests=0;
for(let n=4;n<=9;n++){
 const E=[],F=[];
 for(let i=0;i<n;i++)E.push([i,(i+1)%n]);
 for(let i=0;i<n;i++)E.push([n,i]);
 for(let i=0;i<n;i++)E.push([n+1,i]);
 for(let i=0;i<n;i++)for(let b=1;b<=2;b++)F.push((1<<i)|(1<<(b*n+i))|(1<<(b*n+(i+1)%n)));
 let all=[];
 function emit(x){if(F.some(t=>pc(t&x)>1))return;let t=F.find(t=>!(x&t));if(!t){all.push(x);return;}
  for(let y=t;y;y&=y-1)emit(x|(y&-y));}
 emit(0);
 const odd=(s)=>E.reduce((z,[u,v],j)=>(s>>j)&1?z^(1<<u)^(1<<v):z,0);
 const fullOdd=odd((1<<E.length)-1);
 let blockers=0,notFace=0;
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
  const b=(1<<i)|(1<<j)|(1<<k);if(all.every(m=>m&b)){blockers++;if(!F.includes(b)){notFace++;ass(odd(b)===fullOdd);}}tripleTests++;
 }
 console.log({bipyramid:n,blockers,notFace});
}
console.log({tripleTests});
```
