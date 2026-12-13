# Alexander's horned sphere: a tournament spectrum needs an exterior register

Alexander's [1924 horned sphere](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) is abstractly a 2-sphere, but its exterior in S³ is not simply connected. A triangulation or an orientation of the abstract surface cannot detect that difference: transport the same labels and arcs through the homeomorphism of abstract spheres. This is an extrinsic obstruction. It extends the distinction in the archive between [cyclic-triangle and spectral readings of intransitivity](https://github.com/eliottcassidy2000/math/commit/2068dcad9dba755ded2c376705971f843aeb5c81) and [intrinsic homology constraints on orienting marked surface faces](https://github.com/eliottcassidy2000/math/commit/34c7e477ad63d071f9b9a5032934131bdecc2638).

## 1. Recover the exterior by changing only a sparse set of arcs

For either exterior U, choose a point outside it and use stereographic coordinates, so U is a connected proper open subset of R³. Take the maximal closed dyadic cubes Q with dist(Q,U^c)≥4 diam(Q). Cubes of sufficiently small size exist at every point of U, and a growing dyadic ancestor eventually fails the bound, since it contains the original point and U^c is nonempty. Maximal cubes have disjoint interiors. Enlarge each concentrically by 9/8 and take its interior Q*. These form a countable open cover of U.

Their intersection graph has uniformly bounded degree. Indeed, if Q has side s, maximality gives dist(center(Q),U^c)≤10√3s via its failed parent. Any point in Q* has distance to U^c between (4−9/16)√3s and (10+9/16)√3s. At an intersection the ratio of side lengths is thus less than 4, hence at most 2 because the lengths are dyadic. The old cubes of all neighbors of Q have side at least s/2 and are contained in a cube of side (43/8)s around center(Q); their interiors are disjoint. The degree is therefore bounded by, for instance, 1300. No isolated features of the wild embedding increase this bound.

Every nonempty intersection is convex, and pairwise intersection of axis-aligned open cubes implies joint intersection (coordinate by coordinate). Thus the clique complex of the graph is exactly the nerve. The [good-cover nerve theorem](https://arxiv.org/abs/2203.03571) identifies its homotopy type with U. Enumerate the cubes in connected finite prefixes, possible by breadth-first search in the connected, locally finite intersection graph.

On the first n cubes, start with a named reference tournament B_n. Flip precisely the arcs joining intersecting cubes. The reference and the new tournament together give back the nerve by taking the clique complex of their disagreement graph. This can be done at every scale with consistent induced restrictions. If the reference is the order tournament, this is an exterior model arbitrarily close to transitive, without adding padding. More generally the reference can be any fixed nested tournament family; the same coding works near its density profile, not just at the transitive endpoint.

If Δ=1300, at most Δn/2 arcs are flipped. On a uniformly sampled k-set the chance of seeing even one flip is at most binom(k,2)Δ/(n−1). Thus every fixed normalized induced-motif density differs from its reference by O_k(1/n). In particular the cyclic triangle density tends to zero for the transitive reference, for both exteriors. This also has a spectral bound: for the Hermitian matrix i times the signed skew adjacency matrix, the normalized change has operator norm at most 2Δ/n, by the absolute row and column sums. Its ordered normalized eigenvalues move by at most that amount. This is not a claim that the two raw spectra, determinants or path enumerators agree.

## 2. The score spectrum and the cyclic-triangle count can agree exactly

There is a second version if one wants **exact equality of scores and triangle counts**. For each potential cube pair i<j, allocate one distinct auxiliary vertex w_ij. In the common reference make v_i→v_j→w_ij→v_i cyclic, choosing the remaining edges arbitrarily and consistently. The prescribed triangles are edge-disjoint. Encode an overlap by reversing its entire designated triangle. Each reversal leaves all three labelled outdegrees unchanged. Consequently at every scale the tame and wild exteriors have **the same labelled outdegree vector and exactly the same number of directed 3-cycles**, by c3(T)=binom(N,3)−Σ_v binom(outdeg(v),2). The register of which designated triangles reverse recovers the same exterior nerve. Bounded overlap degree again bounds the Hermitian change by an absolute constant before normalization.

A four-vertex control compares the clique complex of a four-cycle (one loop) with the same cycle plus a diagonal (two triangles filling that loop). Both ten-vertex encodings below give the same score vector and 25 cyclic triangles. This is a finite check of the gadget, not a finite substitute for the horned sphere.

## 3. What persists, and why the old double cover cannot see it

At each finite scale, form edge-path words in the reconstructed nerve, cancel backtracks and impose the triangular relations. Keep the maps induced when the cover grows. For the round sphere exterior every based edge loop eventually becomes trivial. In Alexander's exterior some based edge loop never becomes trivial. Indeed the direct limit of these fundamental groups is the fundamental group of the full nerve: a loop and any nullhomotopy are compact, so in this locally finite complex each is supported at a finite stage. Taking only a fresh isomorphism class or histogram at each scale does not provide these maps.

Alexander duality gives H₁(S³∖Σ;Z)=H¹(S²;Z)=0 for both spheres. Therefore the first homology of each exterior component is zero. The wild exterior has a nontrivial **perfect** fundamental group: its abelianization is zero. In particular tests using only winding numbers, abelian voltages, or solvable monodromy must miss this distinction. A connected finite cover of that exterior, if nontrivial, cannot have two, three or four sheets, since its monodromy would land in the solvable group S_d. This gives an exact separation from the recent [cyclic face double-cover repairs](https://github.com/eliottcassidy2000/math/commit/2721b335ddab0cce818798931273a5f2640eb50e): those are valid orientation tests on their marked graphs, not detectors of this exterior obstruction. No finite covering witness for Alexander's group is asserted.

The useful refinement of the tournament spectrum is therefore a **registered filtration of disagreements and their noncommuting loop relations**. Intrinsic sphere data, the dense tournament profile, and the exterior group are three distinct objects.

```js
function gadget(n,edges){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const N=n+E.length, A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>Number(i<j)));
 const pairs=new Set(edges.map(x=>x.join(",")));
 for(let z=0;z<E.length;z++){const [i,j]=E[z],w=n+z;
   A[w][i]=1;A[i][w]=0;
   if(pairs.has(E[z].join(",")))for(const [a,b] of [[i,j],[j,w],[w,i]]){A[a][b]^=1;A[b][a]^=1;}
 }
 const s=A.map(row=>row.reduce((a,b)=>a+b,0));let c=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])c++;
 return {score:s,c3:c};
}
const cycle=[[0,1],[1,2],[2,3],[0,3]];
const a=gadget(4,cycle),b=gadget(4,[...cycle,[0,2]]);
if(JSON.stringify(a)!==JSON.stringify(b))throw Error("not equal");
console.log(a,b);
```
