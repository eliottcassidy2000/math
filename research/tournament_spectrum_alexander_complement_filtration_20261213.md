# Alexander’s horned sphere as a test for the tournament spectrum

**Exact finite topology, with a stated limit.** Place the tournament’s cyclic-triangle filtration on the boundary of a simplex and track the complementary regions. This adds information to the archive’s transitive-to-regular score axis and to the robust cut-topology tower. It does not construct a wild sphere.

## 1. What Alexander’s example asks us to keep

[J. W. Alexander’s 1924 paper](https://doi.org/10.1073/pnas.10.1.8) recursively hooks pairs of smaller horns around one another. The limit is still intrinsically a sphere, yet its exterior has a loop that cannot be contracted there. The obstruction is in the placement of the horns in the surrounding 3-space, not the abstract surface. In particular, [Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf#page=71) gives the same complement homology for the round and horned embeddings: two components, with no positive-degree reduced homology. It does not identify their exterior fundamental groups. The finite tame approximants and the wild limit are not interchangeable.

The archive’s [THM-1979 score-variance spectrum](https://github.com/eliottcassidy2000/math/blob/b4234f728c0516b5fc521c001d69e26f3d2508d5/01-canon/theorems/THM-1979-tournament-space-is-a-spectrum-single-point-to-continuum.md) likewise gives a useful coarse read: score variance determines the *number* of cyclic triples. It does not say how they sit together. The [robust cut-topology tower](https://github.com/eliottcassidy2000/math/blob/main/research/robust_tournament_topology_and_complement_line.md) is stronger, but is exactly determined by the labelled scores. Below we hold those scores fixed and change the complement. That is a finite analogue of the comparison, not a claim that the two examples have the same homology as Alexander’s spheres do.

## 2. Put the filtration on an actual ambient sphere

For a tournament T on V, |V|=n, let c_T(S) be the number of cyclic triples supported on S. Let K_t consist of the **proper** subsets S of V with c_T(S)≤t, as a subcomplex of ∂Δ(V)≅S^(n−2). At t=0 this is the directed flag/transitive-set complex on the boundary. The [three-cycle filtration](https://doi.org/10.1007/s41468-021-00068-0) itself is established; we consider its *ambient complement*
```
X_t(T) = |∂Δ(V)| ∖ |K_t(T)|.
```
The choice of boundary is essential. Using the full simplex instead makes any nonempty complement star-shaped toward its barycenter: every positive-time point on that segment has full support.

There are two compatible finite models for X_t:

1. **Barycentric deformation retract.** In the first barycentric subdivision of the boundary, retain the vertices indexed by proper faces not in K_t. For a point outside K_t, there is positive barycentric weight on those vertices. Drop the other weights and renormalize, interpolating linearly to get a strong deformation retraction. Complementing vertex sets reverses the underlying chains, giving the barycentric subdivision of the combinatorial Alexander dual K_t*={U⊆V : c_T(V∖U)>t}. In particular the finite model inside the fixed subdivision is natural as t rises, even though X_t shrinks.
2. **Minimal-witness nerve.** For each minimal proper set F with c_T(F)>t, take the open set of boundary points whose support includes F. These sets cover X_t. Their intersection for F₁,…,F_s is nonempty exactly when the union of their supports is proper; then it contracts toward the barycenter of that union. The nerve therefore records exactly the overlapping forbidden witnesses that still leave an ambient vertex unused.

This is a geometric refinement of the cyclic count. It retains the *incidence* of forbidden configurations, not the entire original directed comparison matrix. The archive’s [lossless signed-curl recovery](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session67_metagraph_enumeration_information_20261026/session67-information/INFORMATION_INTRANSITIVITY_RECOVERY.md) has different fidelity: it uses scores and the full signed, addressed curl. The present complex only uses addresses of the unsigned cyclic triples.

## 3. A six-vertex separation: same score, same Hamilton count, same simplex counts

Label vertices 0 through 5 and encode their outgoing neighborhoods by bit masks. Use
```
T : 48,  9, 3, 5, 14, 30
T': 18, 24, 3, 5, 44, 15
```
The second tournament is the reversal of the directed four-cycle 0→5→4→1→0 in the first. Both have labelled scores (2,2,2,2,3,4), seven cyclic triples, 33 Hamiltonian paths, and the transitive-complex face vector (6,15,13,3). In fact their exterior dual models also have identical face vector (6,12,7). But the complement homotopy types are different:
```
X₀(T) ≃ S² ∨ S¹,       X₀(T') ≃ point.
```
For T remove the dual triangle {0,4,5} with its free edge {4,5}. The six remaining triangles are the suspension of the 1–2–3 boundary circle, with apices 4 and 5. The remaining edges form an extra interval 4–0–5 joining the two apices. The resulting space has the stated wedge type. For T' the twelve explicit elementary collapses in the replay leave one vertex. This is an exact separation, including the fundamental group; global counts alone would miss it.

A single *three*-cycle reversal can also move a marked face by **n−3** filtration levels without changing the score vector or global triangle count. Let a→b→c→a, let W=V∖{a,b,c} be transitive, and let b beat W and W beat a. On V∖{c}, the n−3 triples abw are initially cyclic and the only cyclic triples there; reversing abc makes that face transitive. No face can move farther under such a reversal: a face with all three vertices retains its internal score vector and hence c_T, and a face with exactly two changes only one arc. This gives the sharp marked distortion, not a claim about a relabelled distance.

## 4. A hard limit on the horned-sphere analogy

Every minimal forbidden support is the union of t+1 cyclic triples and has size at most 3(t+1). Indeed, take any t+1 cyclic triples on that support, and minimality forces their union to use the entire support. Thus, whenever X_t is nonempty, its nerve contains the full 2-skeleton if n>9(t+1). In particular:
```
At threshold 0, every nonempty boundary complement is simply connected for n≥10.
```
More generally the full k-skeleton is present whenever n>3(k+1)(t+1), so X_t is at least (k−1)-connected. This follows by moving a sphere and its filling into the k-skeleton of a simplex. So merely taking larger tournaments at a fixed threshold in this canonical ambient model cannot produce Alexander’s exterior loop.

For a sharp constructive scale, take an ordinal sum of r directed triangles (all interblock arcs forward). Its only cyclic triples are the disjoint blocks. Then K_t* consists of faces using vertices from at most r−t−1 blocks. Contracting each used block to its barycenter gives exactly the (r−t−2)-skeleton of an (r−1)-simplex (when 0≤t≤r−2). At t=0 this is a sphere S^(r−2), realizing the general connectivity estimate sharply at n=3r. At t≥r−1 the boundary complement is empty. Thus recursive block allocation yields an explicit topology spectrum, but is not itself an ambient knotting mechanism.

**Next test:** for a genuinely three-dimensional analogy, build a marked 3D embedding or nested family of exterior regions and track a based loop plus inclusion maps across stages. Equal score, equal homology, or agreement at finitely many stages would not be a certificate either way. Use the finite model above as the no-wildness control.

## Exact replay (Node.js)

The two mask lists use bit positions as vertex labels. Boundary ranks are over F₂; the collapse certificates, rather than those ranks, prove the stated homotopy types.

```js
function pc(i){let c=0;while(i){i&=i-1;c++;}return c;}
function dp(out){
 const n=out.length,N=1<<n,z=new Int32Array(N*n);
 for(let i=0;i<n;i++)z[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(z[s*n+i]){
  for(let b=out[i]&~s;b;b&=b-1){let j=31-Math.clz32(b&-b);z[(s|1<<j)*n+j]+=z[s*n+i];}
 }
 return Array.from(z.slice((N-1)*n)).reduce((a,b)=>a+b,0);
}
function complexes(out,t){
 const n=out.length,N=1<<n,all=N-1,cyc=new Uint8Array(N);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const a=out[i]>>j&1,b=out[j]>>k&1,c=out[k]>>i&1;
  if(a===b&&b===c)cyc[(1<<i)|(1<<j)|(1<<k)]=1;
 }
 const f=s=>{let c=0;for(let b=s;b;b=(b-1)&s)c+=cyc[b];return c;};
 const face=Array(n).fill(0).map(()=>[]),dual=Array(n).fill(0).map(()=>[]);
 for(let s=1;s<N;s++){
  const k=pc(s)-1;
  if(s!==all&&f(s)<=t)face[k].push(s);
  if(f(all^s)>t)dual[k].push(s);
 }
 return {face,dual,triangles:f(all)};
}
function betti(F){
 const r=F.map(()=>0);
 for(let k=1;k<F.length;k++){
  const I=new Map(F[k-1].map((s,i)=>[s,i])),P=new Map();
  for(let s of F[k]){
   let x=0n;for(let b=s;b;b&=b-1)x^=1n<<BigInt(I.get(s^(b&-b)));
   while(x){let l=x&(-x);if(!P.has(l)){P.set(l,x);break;}x^=P.get(l);}
  }
  r[k]=P.size;
 }
 return F.map((s,i)=>s.length-r[i]-(r[i+1]||0));
}
function cayley(n,D){return Array.from({length:n},(_,i)=>D.reduce((x,j)=>x|1<<((j+i)%n),0));}
function collapse(F){
 const Q=new Set(F.flat()),steps=[];
 while(true){
  const facets=[...Q].filter(s=>![...Q].some(t=>t!==s&&(t&s)===s)), candidates=[];
  for(const b of facets)for(let t=b;t;t&=t-1){
   const a=b^(t&-t);
   if(a&&facets.filter(s=>(s&a)===a).length===1)candidates.push([a,b]);
  }
  if(!candidates.length)return {steps,left:[...Q]};
  const [a,b]=candidates[0];Q.delete(a);Q.delete(b);steps.push([a,b]);
 }
}
const A=[48,9,3,5,14,30],B=[18,24,3,5,44,15];
const legs=new Set(["0,5","5,4","4,1","1,0"].map(e=>e.split(",").sort().join(",")));
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 if(((A[i]>>j&1)+(A[j]>>i&1))!==1||((B[i]>>j&1)+(B[j]>>i&1))!==1)
   throw Error("not a tournament");
 if(Boolean((A[i]^B[i])>>j&1)!==legs.has([i,j].join(",")))throw Error("reversal");
}
for(const T of [A,B]){
 const z=complexes(T,0);
 if(dp(T)!==33||T.map(pc).join()!=="2,2,2,2,3,4"||z.triangles!==7||
    z.face.map(x=>x.length).join()!=="6,15,13,3,0,0"||
    z.dual.map(x=>x.length).join()!=="6,12,7,0,0,0")throw Error("counts");
}
const U=complexes(A,0),W=complexes(B,0),x=collapse(U.dual),y=collapse(W.dual);
if(betti(U.dual).join()!=="1,1,1,0,0,0"||betti(W.dual).join()!=="1,0,0,0,0,0"||
   JSON.stringify(x.steps)!=="[[48,49]]"||y.left.length!==1||y.steps.length!==12)
 throw Error("topology");
console.log(x,y);
```
