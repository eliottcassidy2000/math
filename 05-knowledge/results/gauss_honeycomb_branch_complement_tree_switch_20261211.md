# A branch switch reads a second honeycomb from the empty tree

Use a triangular-lattice, standard one-face torus quotient of a subdivided honeycomb. At the sharp [lattice area bound](https://github.com/eliottcassidy2000/math/commit/55166e6157e383ff004051a051edf4e4dd6f3d2b) every elementary triangle is mixed. The seminar noted the resulting perfect dual lozenge matching and that the unoccupied sites induce a tree. This note turns that tree into an exact second honeycomb construction by one branch operation.

## The complementary-tree switch

Start with an occupied theta graph in the torus quotient, with branch vertices A,B, path lengths (r,s,t), and one disk face in its toroidal embedding. Let T be the empty-site tree, and let p1,p2,p3 be the three empty lattice neighbors of A (record the incidences if some coincide in the quotient). Recolor the A orbit and then exchange the two colors. The new occupied graph in the same lattice cell is T plus A joined to the three ports. Its theta core has stretch lengths
```
li = 1 + [d_T(pi,pj)+d_T(pi,pk)−d_T(pj,pk)]/2,
  {i,j,k}={1,2,3}.
```
In other words its second branch is the tree median of the three ports. All other edges are trees attached to that theta. In the plane the core is a faithful lifted honeycomb subdivision at maximal clearance, with the two period generators unchanged as a lattice. Individual winding coordinates of the arms are not needed to read their lengths.

**Proof.** A has three occupied neighbors, no two consecutive around its six-direction triangular fan (the full graph has no occupied triangle). Thus its neighbor colors alternate. At every triangle incident to that orbit the other two sites have opposite colors, so the switch preserves exact mixedness. No triangle touches two occurrences of A because the A copies have no unit bonds. The empty induced subcomplex of the original chart is T: the complement of the occupied graph consists of open disks, and on each it retracts to the full empty subcomplex by dropping and renormalizing the occupied barycentric coordinates. At equality there are no empty triangles, so this subcomplex is a tree, including on the torus quotient, which has one disk face. Exchange colors after switching A; the adjacent empty incidences are exactly the three new occupied edges. Within a tree the three port paths have a unique median (allow it to coincide with a port), and adjoining the three edges makes the three internally disjoint A-to-median paths in the formula.

The new empty graph is the old occupied theta minus A, a tree. A closed regular neighborhood of a tree is a disk. Applying the complement retraction in the new coloring shows that the new occupied graph carries both primitive toroidal periods: equivalently take a small complementary disk about that empty tree, and retract the punctured torus onto the new occupied graph. Removing attached occupied trees preserves this property. Consequently the three-path core lifts to the ordinary periodic honeycomb topology, not just an abstract theta whose periods might generate a proper sublattice. Deleting attached trees cannot create extra unit contacts. The remaining lattice graph still has all noncontact distances at least √3.

## What the two branch choices can and cannot preserve

Let S be the smallest subtree of T spanning the three chosen ports. Then the sum of the new stretches is |S|+2, where |S| counts vertices. The area lower bound is still attained by the cleaned core if and only if S=T. Indeed the original T has r+s+t−2 vertices; each trimmed leaf lowers the occupied count and edge count by one, increasing the lattice-site excess over the lower bound by exactly two. Thus the loss is exactly 2(|T|−|S|) lattice sites for the unchanged cell. Equivalently, no loss occurs if and only if the ports include every leaf of T (with the single-vertex case naturally allowed).

If both original branches give no loss and T has three leaves, the two switched cores have the same stretch multiset: each full port triple must be exactly the three leaves. For a path, each full triple contains the two endpoints, but the third port can vary; in that case the multiset consists of 1 and two lengths whose sum is fixed, and need not coincide. These alternatives show why the branch mark cannot in general be discarded.

When S=T, switching at A in the new coloring is the inverse move: A is again a degree-three branch, and applying exchange-plus-switch a second time recovers the coloring. This is an involution on the marked exact-area charts for which no pruning is needed.

## Exact small controls

For the universal lattice words below, the two switch outputs respectively use the A and B endpoint orbits. Each is the resulting stretch multiset after pruning. E.g. the seven-link motif has a full (7,7,7) dual core at one branch and a (4,4,4) core with nine trimmed sites at the other. The four-link and eleven-link motifs have the same marked distinction. These are *the same periods* as their parent motifs, so the shorter core outputs are not claims of exact minimum area for those shorter lengths.

```js
const Dirs=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
const plus=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c+b*d];
const det=([a,b],[c,d])=>a*d-b*c;
const tested=[];
for(const [word,expected] of [
 ["01",[[2,2,2],[2,2,2]]],
 ["0012",[[3,3,3],[4,4,4]]],
 ["0001123",[[4,4,4],[7,7,7]]],
 ["00001112234",[[5,5,5],[11,11,11]]]
]){
 let w=[0,0], path=[w];
 for(const u of word){ w=plus(w,Dirs[+u]); path.push(w); }
 const L=mul(w,[-2,1]), M=mul(w,[-1,-1]), n=Math.abs(det(L,M));
 const mod=x=>(x%n+n)%n, key=v=>[mod(det(v,M)),mod(det(L,v))].join(".");
 const reps=new Map();
 for(let x=0;x<n&&reps.size<n;x++)for(let y=0;y<n&&reps.size<n;y++)reps.set(key([x,y]),[x,y]);
 const A=new Set();
 for(const u of [0,2,4])for(const v of path)A.add(key(mul(v,Dirs[u])));
 const T=new Map([...reps.keys()].filter(v=>!A.has(v)).map(v=>[v,[]]));
 for(const [v,a] of reps)if(T.has(v))for(const u of Dirs){
  const y=key(plus(a,u));if(T.has(y))T.get(v).push(y);
 }
 function dist(v,t){
  const q=[v], d=new Map([[v,0]]);
  for(const a of q)for(const b of T.get(a))if(!d.has(b)){d.set(b,d.get(a)+1);q.push(b);}
  if(q.length!==T.size)throw Error("disconnected empty tree");
  return d.get(t);
 }
 if([...T.values()].reduce((n,a)=>n+a.length,0)!==2*(T.size-1))throw Error("not a tree");
 const profiles=[];
 for(const branch of [[0,0],w]){
  const p=Dirs.map(u=>key(plus(branch,u))).filter(v=>T.has(v));
  if(p.length!==3)throw Error("ports");
  const ds=[dist(p[0],p[1]),dist(p[0],p[2]),dist(p[1],p[2])];
  const ell=ds.map(x=>1+(ds.reduce((a,b)=>a+b,0)-2*x)/2).sort((a,b)=>a-b);
  profiles.push(ell);
 }
 tested.push({word,n,profiles});
 if(JSON.stringify(profiles)!==JSON.stringify(expected))throw Error("opposite stretches");
}
console.log(tested);
```
