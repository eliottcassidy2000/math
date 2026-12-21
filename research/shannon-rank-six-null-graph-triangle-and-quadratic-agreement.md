# Rank-six seven probes: additive triangle graph, quadratic agreement bound, and null-graph reconstruction

Dec 21. Work over F2. Let T be the trilinear corner on three n-dimensional legs, all nonzero contractions of rank n−1 with bijective null matchings. Let f:X→Y be one of the two bordered matchings, f(0)=0, so T(x,f(x),−)=0 and a bilinear border R satisfies R(x,f(x))=1 for x≠0. The reversed matching inherits the transposed border. No symmetry is assumed in the following tests.

## 1. A sparse projective triangle system
Call {x,y,x+y} an additive line if f(x+y)=f(x)+f(y). Join every pair on each such line in the graph on N=2^n−1 nonzero addresses. Any graph triangle x,y,z not contained in a projective line has linearly independent vertices. Put L(x)=f(x), L(y)=f(y), L(z)=f(z) on their span. Pairwise additivity gives T(x,f(y),−)=T(y,f(x),−), and similarly on all three pairs. Expanding bilinearly gives T(w,Lw,−)=0 for every w in this 3-space. There is a small issue if L is singular: every nonzero vector in its kernel would give zero automatically. But f(x),f(y),f(z) are distinct, and if dependent their sum is zero; then on the six points other than x+y+z we already have f=L. This contradicts injectivity because those six images would lie in the three nonzero points of a 2-space. Hence L injective. The unique nonzero null partner now gives f=L on all seven nonzero points. The sum of R(w,Lw) over the 3-space would be 1, impossible for a Boolean quadratic. Thus all graph triangles are the original lines, and every edge lies in exactly one triangle. This is literally the graph of a linear (6,3)-free triple system. The Ruzsa–Szemerédi theorem therefore implies o(N²) additive lines as n grows, uniformly over all passing bordered matchings.

Finite bound: write t for the number of lines, d_x for graph degrees. Every vertex outside a selected triangle is adjacent to at most one of its vertices. Thus the sum of degrees on each triangle is at most N+3. Summing gives (1/2)Σd_x²≤t(N+3), and Σd_x=6t. Cauchy yields t≤N(N+3)/18. For n=6 this is 231. Equality forces the graph regular of degree22, and every outside vertex to meet each triangle once. For adjacent vertices the common-neighbor count is one; for nonadjacent vertices the count is eleven (one in every triangle through either vertex). Its adjacency A would satisfy A²=11I−10A+11J. The orthogonal projection onto its −11 eigenspace is E=(I−A+J/3)/12. But 1296(E∘E)=15I+3A+J has eigenvalue −18 there, contradicting Schur positivity (the −11 eigenspace is nonzero, by trace). Hence **at most 230 of the 651 projective lines can be additive** in either bordered matching or either inverse. On any common normalized six-address basis at least six of the 15 pairs must fail additivity, by Mantel's theorem on the basis graph; on five anchors at least four of ten fail. The rank-three control below attains three concurrent lines in a Fano plane.

## 2. Linear approximations agree on at most 33 nonzero sites
For n=6, every linear L:X→Y agrees with f at at most 33 nonzero points. For singular L, injectivity of f bounds agreement by 31. For invertible L, the vector Boolean quadratic Q(x)=T(x,Lx,−) is zero exactly on the agreement set, including zero. Its common zero set cannot contain a 3-dimensional linear space: on it R(x,Lx)=1 at all seven nonzero points, contradicting quadratic parity.

We show the support of Q (union of its scalar coordinate supports) has size at least 30. If it has size≤29, all nonzero scalar coordinates have weight 16,24,28. Indeed a scalar quadratic vanishing at zero either is balanced (if nonzero on the polar radical), or factors through a nondegenerate even-rank quotient, and the hyperbolic/elliptic Gauss sum gives weight 32 ± 2^(5−r) for polar rank 2r. A weight16 form has support an affine codimension-two flat, not through zero. A weight24 form has a 4-dimensional totally singular linear space (split rank four plus radical two). A weight28 form has a 3-dimensional totally singular space (split rank six). These facts also follow by writing the hyperbolic part as a sum of coordinate products.

If a scalar coordinate has weight28, restrict to that singular 3-space. At most one new support point is possible there; every nonzero quadratic on 3 bits has weight at least two. All coordinates vanish there, impossible. If a scalar coordinate has weight24, restrict to a singular 4-space S. At most five new support points are possible there. Every nonzero quadratic on four bits of weight≤5 is a weight-four affine codimension-two flat not containing zero. Two distinct weight-four supports have union at least six by the minimum distance four. Hence all nonzero restrictions have the same support, and a linear hyperplane in S disjoint from that flat gives a 3-dimensional common zero space, impossible.

Finally, if all nonzero coordinates have weight16 and all supports coincide, a linear hyperplane avoids the common affine flat. Otherwise two distinct supports have union of size at least24, and there is a linear 4-space disjoint from both (intersect linear hyperplanes avoiding each). At most five further support points occur on that 4-space; the preceding weight-four argument again gives a common zero 3-space. Contradiction. Thus |supp Q|≥30 and the number of nonzero agreements is at most 64−30−1=33. This is a rejection bound, not a claimed sharp maximum.

## 3. Reconstruct the tensor from a maximal-span null graph
For a candidate f let W=span{x⊗f(x):x≠0}⊂X⊗Y. Every slice on the third leg annihilates W. Thus dim W≤n²−n. The R equations are consistent exactly when every zero-sum dependency of the named rank-one matrices has even cardinality. If dim W=n²−n, the entire n-dimensional third-leg slice bank must be W^⊥: compute a basis, check all nonzero contractions and the other border, with no tensor-coefficient search. Any GL(X)×GL(Y) automorphism of the null graph preserves W and hence acts on W^⊥, lifting uniquely to a leg-preserving tensor symmetry. A chart-swapping graph symmetry also lifts uniquely to the corresponding leg swap. These assertions use the injectivity of the third-leg contraction; no choice of auxiliary output basis changes feasibility.

For the cyclic branch identify all three legs, so the common directed pair matching is f and the opposite matching at a fixed slice is f⁻¹. The cofactor sum implies Σ_x f(x)⊗f⁻¹(x)=0, equivalently Σ_x x⊗f²(x)=0. The actual border gives Σ_x R(x,f(x))=1, so Σ_x x⊗f(x)≠0. In particular f³≠I. The moment comparison constrains the *relative* map f², not f; the rank-three example below proves these are genuinely distinct. In rank six, if f² is linear and not identity it commutes with f and provides a nontrivial simultaneous two-leg graph symmetry. If f²=I, the graph is invariant under swapping its two legs. Thus, by the already established exclusions of nontrivial leg-preserving symmetries and leg transpositions, **every cyclic rank-six witness with linear f² must have dim W≤29**, not the maximal30. This is a separate test for the cyclic-only search. For asymmetric candidates the maximal-span case is an explicit one-null-table reconstruction rather than a 216-bit tensor search.

## 4. Explicit dimension-three control and exact replay
The nonzero cyclic coefficient orbits of a tensor on F2³ (indices 1,2,3) are 113,123,133,222, with cyclic rotations, all other entries zero. Its null word f on addresses encoded by binary bitmasks is [0,3,1,5,2,6,4,7]. It has one six-cycle (1 3 5 6 4 2) and fixed point 7. Every nonzero slice has rank 2, both borders pass with R=[[0,1,1],[1,0,1],[0,1,0]] for the forward matching and its transpose for the inverse. Its additive lines are {1,6,7},{2,5,7},{3,4,7}. W has rank6=9−3. Its first relative correlation Σ x⊗f(x) is all ones, while Σ x⊗f²(x)=0. This is an explicit positive control, not a six-dimensional witness. Independent enumeration of all 2^11 cyclic rank-three tensors found 120 with the contraction and bijection property, with null-cycle types 1^7:1, 1·2³:7, 1·3²:56, 1·6:56; 63 of those 120 have a passing border.

```js
let n=3,N=8,orbs=[],seen=new Set;
for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){
 let a=[i*9+j*3+k,j*9+k*3+i,k*9+i*3+j];
 if(!seen.has(a[0])){a.forEach(x=>seen.add(x));orbs.push([...new Set(a)])}
}
let hist={},bordered=0,control;
for(let m=0;m<2048;m++){
 let T=new Uint8Array(27);
 for(let i=0;i<11;i++)if(m>>i&1)for(let t of orbs[i])T[t]=1;
 let f=[0];
 for(let x=1;x<8;x++){
  let z=[];
  for(let y=1;y<8;y++){
   let a=0;
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)
    if((x>>i&1)&&(y>>j&1)&&T[i*9+j*3+k])a^=1<<k;
   if(!a)z.push(y)
  }
  if(z.length!==1)break;f.push(z[0])
 }
 if(f.length!==8||new Set(f).size!==8)continue;
 let s=new Set([0]),cycles=[];
 for(let x=1;x<8;x++)if(!s.has(x)){let y=x,c=0;while(!s.has(y)){s.add(y);y=f[y];c++}cycles.push(c)}
 let key=cycles.sort((a,b)=>a-b).join(',');hist[key]=(hist[key]||0)+1;
 let R=-1;
 for(let a=0;a<512;a++){
  if(f.slice(1).every((y,t)=>{let x=t+1,q=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((x>>i&1)&&(y>>j&1))q^=a>>(3*i+j)&1;return q===1})){R=a;break}
 }
 if(R>=0)bordered++;
 if(m===212)control={f,R};
}
if(JSON.stringify(hist)!=='{"1,1,1,1,1,1,1":1,"1,2,2,2":7,"1,3,3":56,"1,6":56}'||bordered!==63||JSON.stringify(control)!=='{"f":[0,3,1,5,2,6,4,7],"R":174}')throw Error(JSON.stringify({hist,bordered,control}));
```

## Archive transfers
- [Gilbreath seven-word Klein quadric and Steiner 35](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-seven-word-klein-quadric-and-steiner-35.md): the address lines become a literal Steiner subsystem, now with forbidden non-line triangles.
- [Physical columns Reed–Muller multiplicity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/physical-columns-reed-muller-multiplicity.md): low-degree parity support excludes almost-linear matchings; the new argument uses minimum-weight geometry in a singular subspace, not only global cardinality.
- [Cyclic boundary chord-intersection Steiner](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-boundary-cover-chord-intersection-steiner.md): named incidence preserves information missing from scalar cycle profiles; here the rank-one null graph determines the slice bank exactly at maximal span.
- [Previous transposition and relative/actual distinction](https://github.com/eliottcassidy2000/math/blob/76d1bc840f971268f508f7181566cb08207429ef/research/gauss-rank-six-seven-probe-no-twisted-legs-or-swaps.md), [Hardy's independent cyclic control](https://github.com/eliottcassidy2000/math/blob/9c09a6e80f8cb447d147d500635014f79b0a4c69/research/hardy-three-leg-relative-null-map-is-not-the-third-matching.md).

Scope: genuine twisted leg lifts and transpositions are already excluded by collaborators; cyclic-only and asymmetric rank-six witnesses are still open. The present theorems impose new exact graph and linear-agreement cuts in both searches, and a maximal-span reconstruction method. The (6,3) asymptotic uses the classical Ruzsa–Szemerédi theorem; all finite bounds above are proved directly.
