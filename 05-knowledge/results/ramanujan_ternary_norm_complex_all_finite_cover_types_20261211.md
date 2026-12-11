# Every finite cover of the ternary norm complex has an explicit wedge type

**PROVED**, conditional only on the established base-space identification in [Neményi's marked square-block calculation](nemenyi_ternary_norm_clique_complex_fundamental_group_and_torus_blocks_20261211.md). Let X be the 820-vertex ternary norm clique complex, and put K=T³ with its open 3-cell removed up to homotopy (the usual torus two-skeleton). Thus X has homotopy type

    K ∨ K ∨ (∨₁₄₃₄ S¹) ∨ (∨₁₆₃₈ S²).

Consider any connected N-sheeted cover of X. For each of the two marked Z³ factors, let o_i be its number of orbits on the N sheets, and set o=o₁+o₂. The cover has homotopy type

    (∨_o K) ∨ (∨_(1+1435N−o) S¹) ∨ (∨_(1640N−o) S²).

In particular all integral homology is torsion-free, and

    b₁=1+1435N+2o,   b₂=1640N+2o.

Every integer o=2,…,2N occurs for connected covers of any specified degree N. If the cover is required to be cyclic and regular, the possible pairs (o₁,o₂) are instead exactly the ordered pairs of divisors of N. Homotopy type forgets this ordered pair of marks, but the marked covering datum does not.

Two stronger invariants: the integral image of the cup product H¹∧H¹→H² has rank 3o and is primitive; the second homotopy group is **free of rank 1640N over the integral group ring of the covering fundamental group**. The latter rank distinguishes the sphere module from the ordinary b₂ count. This is for topological covers of the clique complex, not arbitrary graph covers or the adjacency Smith list.

## 1. From monodromy to the homotopy type

Transport the cover along the base homotopy equivalence, retaining the two torus factors. Each orbit of one of those Z³ factors gives one connected lift of its K, an ordinary cover of K of degree d equal to the orbit size. Since including K into T³ induces an isomorphism on π₁, that lift is the two-skeleton of the corresponding connected d-sheeted torus covering. It is homotopy equivalent to a torus with d open balls removed: remove one ball in the interior of each lifted cube and retract radially onto the cube boundary. As in the base calculation, connect the holes by a tree of arcs and enclose them in one ball. The outer sphere relation is primitive in the d inner spheres. Gluing the outer sphere to the exterior therefore leaves K and d−1 free two-spheres. Across both torus factors, summing d gives 2N and summing d−1 gives 2N−o. Also, every original wedge sphere lifts N times, contributing another 1638N two-spheres.

For the gluing, separate the N lifted basepoints as vertices and use one extra graph vertex for each of the o torus components. Attach each torus component to exactly its sheets, by point attachments. The homotopy pushout lets each collection of attachment points on a component be moved to its own basepoint along paths, without identifying sheets inside the original covering. There are therefore N+o graph vertices, 2N torus attachments and 1434N lifted loop edges. The graph is connected by transitivity of monodromy. Contracting a spanning tree leaves 1+1435N−o circles. All homology is now read from the wedge. Within each copy of K the cup products of the three coordinate H¹ classes give a basis of H², exactly as in T³, and mixed cup products between wedge factors vanish. This makes the product image primitive with rank 3o.

For arbitrary connected covers, prescribe any orbit partitions of N for the two factors: on each, let the first generator cycle through each partition block, and take the other two generators to be identities. At least one free generator is available; send it to a full N-cycle to force transitivity. There is no relation between these actions in the free product, so all pairs 1≤o_i≤N occur. For a regular cyclic cover the image of either Z³ factor is a subgroup of Z/N, with its index o_i dividing N; every such choice is realized by one generator mapping to o_i, with a free generator again mapping to 1.

## 2. Why the universal second homotopy module does not depend on the orbits

Write G=π₁(X). The universal cover of a standard torus two-skeleton is the cubical two-skeleton of R³. In the full contractible cubical three-complex, its 2-cycles are the image of the 3-cell boundary, and the boundary map on 3-chains is injective (there are no higher cells). Hence those cycles are a free rank-one Z[Z³] module. In the universal cover of the wedge, lifted components of each torus factor are permuted by G with stabilizer the corresponding Z³. Since they attach only at vertices and via graph edges, their cellular 2-cycles are a direct sum; each family induces its free rank-one module to Z[G]. The 1638 original spheres contribute one further free Z[G] module each. Hurewicz on the simply connected universal cover gives

    π₂(X) ≅ Z[G]^(1640).

For a cover with subgroup H of index N, its universal cover is the same space, but with H acting by restriction. The group ring Z[G] is a free Z[H] module of rank N by coset decomposition. Thus π₂ of the cover is free of rank 1640N, independently of the two marked orbit counts. The punctured-cube sphere class retained by this argument is not accounted for by just taking homology coinvariants and identifying them with b₂.

## Archive and replay

The [March Pfaffian overlap packet](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) keeps a local shared edge separate from simultaneous generation. Here torus factors meet at points but may split differently under monodromy; the orbit counts are retained until after their incidence graph is assembled. In [Hatcher, Proposition 1.32 and its proof](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf#page=70) the fiber is identified by lifting loops from a pointed sheet, giving the subgroup-index carrier used here. The marked voltage walks of the base remain the evidence for the two specific torus factors. No identification with an unlabeled tournament, graph Laplacian, or a universal norm-class complex is assumed.

The exact replay independently builds cellular square boundaries in 651 permutation-cover models and checks the two Betti formulas in four characteristics (2,604 rank checks). It includes a noncyclic image for one marked torus factor. The homotopy, cup-product and integral freeness assertions are proved by the wedge argument, not inferred from the modular tests.

```js
function rank(rows,p){
 const basis=[];let r=0;
 for(let a of rows){a=a.map(x=>(x%p+p)%p);for(let i=0;i<a.length;i++)if(a[i]){
   if(basis[i]){const v=a[i];a=a.map((x,j)=>(x+(p-v)*basis[i][j])%p);}
   else{let v=1;while(v*a[i]%p!==1)v++;basis[i]=a.map(x=>x*v%p);r++;break;}
 }}
 return r;
}
function split(n,k){const a=Array.from({length:n},(_,i)=>i);for(let i=k-1;i<n;i++)a[i]=i===n-1?k-1:i+1;return a;}
function pieces(T){
 const n=T[0].length,seen=new Set();let count=0;
 for(let i=0;i<n;i++)if(!seen.has(i)){
  count++;const todo=[i];seen.add(i);for(let j=0;j<todo.length;j++)for(const t of T){
   const v=t[todo[j]];if(!seen.has(v)){seen.add(v);todo.push(v)}
  }
 }
 return count;
}
function test(T,U){
 const n=T[0].length,c=pieces(T)+pieces(U),bound=[];
 // Six torus loops per sheet plus one free n-cycle; all other free loops are fixed.
 for(const [side,W] of [T,U].entries())for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  for(let v=0;v<n;v++){
   if(W[j][W[i][v]]!==W[i][W[j][v]])throw Error('not commuting');
   const r=Array(7*n).fill(0),i0=(3*side+i)*n,j0=(3*side+j)*n;
   r[i0+v]++;r[j0+W[i][v]]++;r[i0+W[j][v]]--;r[j0+v]--;bound.push(r);
  }
 }
 for(const p of [2,3,5,101]){
  const d=rank(bound,p);
  const b1=7*n-(n-1)-d+1433*n,b2=6*n-d+1638*n;
  if(b1!==1+1435*n+2*c||b2!==1640*n+2*c)throw Error([n,c,p,d]);
 }
}
let cases=0;
for(let n=1;n<=12;n++){
 const id=split(n,n);
 for(let a=1;a<=n;a++)for(let b=1;b<=n;b++){
   test([split(n,a),id,id],[id,split(n,b),id]);cases++;
 }
}
// First torus image is the noncyclic Klein four group on each of three orbits.
const v=Array.from({length:12},(_,i)=>i),u=Array.from({length:12},(_,i)=>i^1),
 w=Array.from({length:12},(_,i)=>i^2);test([u,w,v],[split(12,4),v,v]);cases++;
console.log({cases,fieldChecks:4*cases});
```
