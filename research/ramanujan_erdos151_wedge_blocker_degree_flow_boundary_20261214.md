# Exact mate-degree boundary for simple-support wedge blockers

The [uncapped degree-nine no-touch theorem](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce) uses a six-cell wedge contradiction. The [independent exact local converse](https://github.com/eliottcassidy2000/math/blob/169c0b6411a286b160f30c33fbbac641f666cc76/research/erdos151_wedge_blocker_exact_k23_boundary_20261214.md) agrees with our construction below: without degree caps, a triangle-free simple support blocks all wedges and marked squares iff it is K₂,₃-free. **The new result here is the exact flow criterion with mate capacities on a C₄-free support, and an explicit sharp ambient-degree threshold on regular supports.** This is a blocker model, not a graph realizing an Erdős counterexample.

## The square compatibility register

A support ab has a representative R_ab, and each simple parent a has a mate M_a. A failed wedge a–b–c must choose R_ab–M_c or R_bc–M_a. The alternative mate edge M_aM_c cannot be free because M_b is its common neighbor in the mandatory mate graph H. Each possible chosen blocker belongs to exactly one wedge since H is triangle-free. Thus at least W=Σ_b binom(deg_H(b),2) optional blockers are needed.

If H has no K₂,₃, no two squares share a wedge. Orient each square cyclically, choosing R_ab–M_c on its wedge a→b→c, and choose arbitrarily outside squares. Each square's four choices cover its four mate variants. Two chosen blockers could form a triangle with a mate edge only by sharing R_ab and touching mates M_c,M_d whose parents are adjacent. Those parents attach to opposite endpoints of ab (otherwise H has a triangle), so their four supports constitute a square; the cyclic choice on that square prohibits the conflict. Other triangles are excluded by the prescribed parent contacts and triangle-free H. Conversely, K₂,₃ asks for at least three representatives paying one side and four paying the other in six cells, with both roles incompatible in any one cell. Thus exactly W optional edges are necessary and sufficient when degrees are ignored.

A three- or four-support path swap using alternating mates does not add a new obstruction in this model: the set of its candidate blockers contains both blockers of the wedge whose two outer parents are the chosen mates. This explains why merely adding those path variants to a wedge lower-bound computation does not defeat a K₂,₃-free assignment.

## Exact capacity criterion on a C₄-free support

Let d be the ambient maximum degree under no-touch, so every endpoint of an intended free edge has degree at most d−1. In the local model mate a already spends one edge on its parent and deg_H(a) on mandatory mate edges. Its capacity for additional blockers is c_a=d−2−deg_H(a). Representative ab already spends two parent contacts and has residual capacity d−3.

Assume H is triangle-free and C₄-free. Form a graph J on parents, joining a,c when they are the endpoints of a wedge in H. The center is unique by C₄-freeness. Orient an edge of J toward the mate chosen to pay. Since no square can create a blocker conflict, the capacity conditions on the mates alone are **exactly**
```
all c_a >= 0, and |E(J[X])| <= sum_(a in X) c_a for every X ⊆ V(H).
```
This is a matching test: make a job for each J-edge, with the two endpoints as possible receivers and c_a available copies at receiver a. Necessity is internal jobs at X. For sufficiency, an arbitrary subset of jobs has both endpoints in its union X and size at most |E(J[X])|, so Hall applies. Respective degrees can be checked after assigning jobs; they are automatic whenever deg_H(a)+deg_H(b)−2<=d−3 for all supports ab, since that bounds all wedge jobs that might choose R_ab.

**Sharp uniform case.** If H is nonempty, r-regular, triangle-free and C₄-free, the local degree-bounded model is feasible iff
```
d >= 2 + r(r+1)/2 .
```
There are |V(H)|·r(r−1)/2 jobs, so the mate capacities d−2−r force the bound. Conversely J is r(r−1)-regular, of even degree. Orient Euler circuits, so each mate takes exactly r(r−1)/2 jobs. Every representative takes at most 2(r−1), which is ≤d−3 at the claimed threshold (for r=0 handle the vacuous representative side, and for r=1 it is zero). All capacities then hold. Thus at d=9 a cubic C₄-free support, such as Petersen, can block this local model, whereas a 4-regular triangle-free C₄-free support cannot. The distinction is invisible to the six-cell test. This gives an exact version, for this family, of the [mate-degree argument](https://github.com/eliottcassidy2000/math/commit/685c361f45e57de1dc18e95d5d90e36503ac063f).

The finite replay verifies the uncapped construction on all 5,740 labeled triangle-free K₂,₃-free graphs on three through six vertices. It is not a host-graph census.
```js
function chart(n,E){
 const H=Array.from({length:n},()=>new Set),pos=new Map;
 const edge=(a,b)=>[Math.min(a,b),Math.max(a,b)].join();
 E.forEach(([a,b],i)=>{H[a].add(b);H[b].add(a);pos.set(edge(a,b),i);});
 const wedge=(a,b,c)=>[Math.min(a,c),b,Math.max(a,c)].join();
 const pick=new Map;let sq=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  const C=[...H[a]].filter(x=>H[b].has(x));
  if(C.length>=3)return [-1,0,0];}
 for(let a=0;a<n;a++)for(const b of H[a])if(b>a)for(const c of H[b])if(c>a&&c!==b)for(const d of H[c])if(d>a&&d>b&&H[d].has(a)){
  sq++;const w=[a,b,c,d];for(let i=0;i<4;i++){const x=w[i],y=w[(i+1)%4],z=w[(i+2)%4];const k=wedge(x,y,z);if(pick.has(k))throw Error("not disjoint");pick.set(k,[pos.get(edge(x,y)),z]);}
 }
 for(let b=0;b<n;b++){const A=[...H[b]];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const a=A[i],c=A[j],k=wedge(a,b,c);if(!pick.has(k))pick.set(k,[pos.get(edge(a,b)),c]);
 }}
 const A=Array.from({length:E.length},()=>[]);
 for(const [i,r] of pick.values()){
  if(A[i].some(t=>H[r].has(t)))throw Error("blocker triangle");
  A[i].push(r);
 }
 for(let a=0;a<n;a++)for(const b of H[a])if(b>a)for(const c of H[b])if(c>a&&c!==b)for(const d of H[c])if(d>a&&d>b&&H[d].has(a)){
  const ids=[pos.get(edge(a,b)),pos.get(edge(b,c)),pos.get(edge(c,d)),pos.get(edge(d,a))];
  if(![a,b,c,d].every(x=>ids.some(i=>A[i].includes(x))))throw Error("square uncovered");
 }
 return [pick.size,sq,Math.max(0,...A.map(x=>x.length))];
}
const stats=[];
for(let n=3;n<=6;n++){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);let n1=0,n2=0;
 for(let s=0;s<1<<P.length;s++){
  const E=P.filter((_,i)=>s>>i&1),a=Array(n).fill(0);
  for(const [i,j] of E){a[i]|=1<<j;a[j]|=1<<i;}
  if(E.some(([i,j])=>a[i]&a[j]))continue;
  const k=chart(n,E);if(k[0]<0)n2++;else n1++;
 }stats.push([n,n1,n2]);
}
if(JSON.stringify(stats)!=="[[3,7,0],[4,41,0],[5,378,10],[6,5314,475]]")throw Error(JSON.stringify(stats));
```

## Exact simultaneous score test on a C₄-free host chart

There is also an exact joint test when representative capacity is **not** automatic. Each center b orders the two options in every wedge between its neighbors: orient the edge ac of the complete graph on N_H(b) toward whichever mate pays. Let l_(b,a) be the indegree at a in this local tournament. Then
```
mate load at a = Σ_(b∈N_H(a)) l_(b,a),
representative load at ab = deg_H(a)+deg_H(b)−2−l_(a,b)−l_(b,a).
```
The subtraction is the information lost by independent mate totals: each wedge through b containing ab uses representative ab exactly when it does *not* choose mate a. Thus the **exact simultaneous** certificate is a family of nonnegative integer vectors l_b satisfying
```
Σ_(a∈N_H(b)) l_(b,a) = binom(deg_H(b),2),
Σ_(a∈X) l_(b,a) >= binom(|X|,2) for every X⊆N_H(b),
Σ_(b∈N_H(a)) l_(b,a) <= d−2−deg_H(a),
l_(a,b)+l_(b,a) >= deg_H(a)+deg_H(b)−d+1 on every support ab.
```
The first two lines are exactly the tournament score inequalities, also seen by bipartite matching on the jobs {a,c} with l_(b,a) receiving copies. Necessity follows by counting internal jobs and the two degree formulas. Sufficiency reconstructs a tournament at each center from the first two lines; different centers' wedge jobs are then compatible since the support is C₄-free. The last two lines enforce both kinds of degree cap. This is a marked tournament dictionary for the **joint** budget; a mate-only orientation test can miss the reciprocal score constraint, as [Hadamard's six-cycle witness](https://github.com/eliottcassidy2000/abstract-structures/commit/f8d490071a0428dd19e83b696f800bea21171b56) illustrates. No claim of a single-flow algorithm for the joint inequalities is made.

The score test also extends to **every triangle-free K₂,₃-free support**. A cyclic square orientation spends one slot at each of its four mates **and** at each of its four representatives, independently of the spin. Put σ(a)=number of squares containing parent a and σ(ab)=number containing support ab. Let G_b be the graph on N_H(b) with an edge ac when a–b–c belongs to no square. Replace binom(deg_H(b),2) and binom(|X|,2) by e(G_b) and e(G_b[X]). Replace the mate capacity by d−2−deg_H(a)−σ(a); replace the last right-hand side by deg_(G_a)(b)+deg_(G_b)(a)−(d−3−σ(ab)). Also require the residual representative and mate capacities to be nonnegative. The same matching reconstruction applies to every G_b. The cyclic choices in the squares account for predetermined loads, and the bare wedges cannot create a blocker conflict, since every possible such conflict exhibits a square. This yields an exact integral joint test on the reduced chart without having to search square spins. In the r-regular case the scalar threshold above was stated only for C₄-free charts; a separate Hall simplification now handles the mate-only capacities in general, as in [Gauss's bare-wedge theorem](https://github.com/eliottcassidy2000/math/commit/b33baef6c579efde765387477f0d86025f24ff32).
