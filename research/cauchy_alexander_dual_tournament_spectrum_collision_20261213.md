# An Alexander-dual read of the tournament intransitivity filtration

Alexander's [1924 horned-sphere paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) distinguishes the intrinsic surface from the topology of its exterior: the surface is a sphere, yet its exterior is not simply connected. This suggests a precise *finite* question for the transitive-to-intransitive tournament spectrum: what can be lost even when every level has the same number of faces?

Use the [tournaplex 3-cycle filtration](https://link.springer.com/article/10.1007/s41468-021-00068-0) on a marked tournament T. The underlying flag tournaplex of a full tournament is the simplex on its vertices; a face gets the number of cyclic triples it contains. The zero subcomplex K(T) contains the transitive subtournaments. For the exterior reading embed the *proper* faces in the boundary S^(n−2) of that simplex. The link to Alexander duality is literal: for any subcomplex K of this boundary its exterior deformation retracts onto the order complex of nonempty proper faces **not** in K. In the barycentric subdivision of the boundary, delete the coordinates at vertices belonging to K and renormalize the remaining ones; on the complement their sum is positive. The same formula and a straight-line interpolation work everywhere on the complement. Complementing the vertex sets reverses the face order and identifies this exterior complex with the subdivision of the Alexander dual `K*={σ : V\σ ∉ K}`. The construction works at every proper-face filtration stage, with exterior inclusions reversed as the interior grows.

## One edit, same numerical spectrum, different topology

On vertices 0,…,4, encode the arc i→j (i<j) by bit 1, ordered lexicographically over pairs, with the first pair least significant. Compare words 40 and 41. They differ by **one arc reversal** (01). Both are strong, have score multiset (1,2,2,2,3), and need exactly two arc reversals to become transitive: brute force the 120 total orders, or use the subset recurrence in the replay. Their **entire joint face-size / cyclic-triple-count tables** coincide:
- five vertices and ten edges at level 0;
- six triangles at level 0 and four at level 1;
- two tetrahedra at level 1 and three at level 2;
- one full five-vertex face at level 4.

But their zero complexes differ. For word 40 the six triangular faces are 012, 013, 023, 124, 134, 234. They form the triangular bipyramid sphere with apices 0 and 4, plus the extra edge 04 joining them. The complex has homotopy type S²∨S¹. For word 41, ten elementary collapses leave a point (certificate below). Thus in the common ambient S³ the first exterior has two components and rank-one H₁, while the second exterior is connected and has zero H₁, by Alexander duality. For the full-simplex filtration the first also has positive-length bars [0,1) in dimensions 1 and 2; the second does not. 

This refines rather than replaces the [reachability/partition topology](https://github.com/eliottcassidy2000/math/commit/d24cdec218c9d863f78746144fc88c60420aa9d7): these two tournaments are in its same strong fiber. It is also not the [March permutohedral topology of the transitive class](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49), which lives on the graph of *boards*, not the faces of one board. The [July intransitivity vs Hamilton spectrum](https://github.com/eliottcassidy2000/math/commit/2068dcad9dba755ded2c376705971f843aeb5c81) already separates numerical observables; this collision holds the whole cyclic face-count profile fixed. The [Petersen prime-knot switch archive](https://github.com/eliottcassidy2000/math/commit/c01ce968c58bdc087789755607fbf06112a8b28d) controls local marked flips, but its arithmetic knots are not spatial knot complements.

**Where the horned-sphere analogy stops.** Here the intrinsic zero complexes already differ. In fact an isomorphism of zero complexes is a vertex permutation and extends to the ambient simplex. Thus this unmarked finite construction cannot exhibit different exteriors for identical abstract zero complexes. A literal wild analogue would need extra ambient data across scales, not just new Betti numbers. For nested open exteriors U₁⊆U₂⊆… based at one point, compactness of loops and homotopies gives π₁(⋃U_i)=colim π₁(U_i). Consequently stage groups alone do not decide what survives: the bonding maps are required. This gives a concrete next experiment, track named complement loops and inclusion maps in a nested marked construction, not a claim of a wild tournament embedding.

## Five-vertex replay

```js
function read(b){
const n=5,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const A=Array(n).fill(0);E.forEach(([i,j],k)=>{if(b>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
const pc=x=>x.toString(2).replace(/0/g,"").length,S=Array.from({length:31},(_,j)=>j+1);
const C=S.filter(s=>pc(s)===3&&A.every((a,i)=>!(s>>i&1)||pc(a&s)===1));
const level=s=>C.filter(t=>(s&t)===t).length;
const hist={};for(const s of S){const k=[pc(s),level(s)].join(",");hist[k]=(hist[k]||0)+1;}
const dist=Array(32).fill(0);for(const s of S)dist[s]=Math.min(...A.map((a,i)=>s>>i&1?dist[s^(1<<i)]+pc(a&(s^(1<<i))):100));
const reach=a=>{let s=1;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(s>>j&1)s|=a[j];return s;};
const K=new Set(S.filter(s=>!level(s)));
if(b===41)for(const [s,t] of [[9,13],[5,7],[3,19],[1,17],[6,22],[10,26],[2,18],[12,28],[4,20],[8,24]]){
  const co=[...K].filter(u=>u!==s&&(u&s)===s);
  if(String(co)!==String([t])||pc(t)!==pc(s)+1)throw Error("not a collapse");
  K.delete(s);K.delete(t);
}
return {hist:Object.entries(hist).sort(),score:A.map(pc).sort(),dist:dist[31],strong:reach(A)===31&&reach(A.map((a,i)=>31^(a|(1<<i))))===31,triangles:[...K].filter(s=>pc(s)===3),left:K.size};
}
const [a,b]=[40,41].map(read);
if(String(a.hist)!==String(b.hist)||String(a.score)!==String(b.score)||a.dist!==2||b.dist!==2||!a.strong||!b.strong||String(a.triangles)!=="7,11,13,22,26,28"||a.left!==21||b.left!==1)throw Error("witness failed");
```
