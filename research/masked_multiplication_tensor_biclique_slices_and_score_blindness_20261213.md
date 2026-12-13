# Recovering a masked multiplication tensor by its least-rank components

**Status:** PROVED over any field for ordered input factors. This extends the repository's [two-matching mask](https://github.com/eliottcassidy2000/math/commit/6c4976eff0a96e228ebfe8b442ae56f9b2b87af4) to arbitrary supports and named submasks. [Li, Qiao, Wigderson, Wigderson and Zhang, *Connections between graphs and matrix spaces*](https://arxiv.org/html/2206.04815) is related graph-matrix-space background. The emphasis here is the explicit geometric reconstruction, what data must be paired, and the marked-tournament loss tests.

## 1. Exact inverse from the tensor, not from a declared coordinate basis

Let H be a nonempty simple bipartite graph on ordered shores I,K and m≥1 the inner dimension. Write the tensor in coordinate bases as

    T(H,m) = sum_{(i,k) in H, j=1..m} a_ij ⊗ b_jk ⊗ c_ki.

The two full input factors include all vertices, even those with no allowed output. Contract the output against a functional, with coefficients C on the supported output positions. In appropriate order of the factors its matrix is I_m ⊗ C, so its rank is m times rank(C). The least positive rank is intrinsically m, since a single edge is allowed as a slice. Arbitrary independent changes of the three bases preserve the intrinsic slice space and its rank loci; the proof uses the coordinate model only to identify what those loci contain.

Work over an algebraic closure when taking geometric irreducible components. A nonzero slice of rank at most m has a rank-one coefficient array. The support of a rank-one array is a nonempty rectangle, and every such rectangle must lie in H. Hence the least-rank cone (including zero) is the union of the coordinate rank-one cones for the **maximal nonempty complete bipartite subgraphs** of H. Each rectangle cone is irreducible: it is the image of the outer-product parameterization and closed by its two-by-two minors and its outside zeros. Maximal rectangles give incomparable cones; their union has exactly those geometric irreducible components. They all meet at zero, so these are not connected components. No small-field point count is used.

For a component R, let U_R be the span of the images of its matrices, and V_R the span of the images of their dual maps. The two subspaces belong to the same component, so their pairing is intrinsic. In the coordinate model they are precisely the vertex-block spans of the corresponding rectangle's two shores. There are m dimensions per vertex. On either shore let U_S be the intersection of the subspaces indexed by S, with empty intersection the full ambient factor on that shore. The number of vertices with **exact** membership signature S is

    (dim U_S − dim sum_{R notin S}(U_S intersect U_R)) / m.

Indeed, in the coordinate model U_S contains the direct-sum blocks with at least those memberships. The sum in the numerator removes exactly the blocks with any extra membership. Intersection dimensions or Möbius inversion give equivalent arithmetic. Two vertices, one from each shore, are joined exactly when their signatures share an index. So the tensor recovers H up to shore-preserving isomorphism, including every isolated vertex if the ambient factors are kept. Conversely a shore-preserving isomorphism reindexes the displayed tensor. If H is empty no positive rank detects m; if unused input coordinates are removed, isolated vertices are lost.

## 2. Named output subspaces repair the colours

Give one named subspace of the output dual for each desired mask, namely the span of the dual coordinates in that mask. These names are transported with the tensor, but no basis within a subspace is required. Take the same geometric least-rank loci restricted to each named subspace and tag their paired image and dual-image spans by mask name. Include the untagged full cone so uncoloured edges are not lost. Compute simultaneous signatures in the same two input spaces using all paired spans. An edge lies in a named mask iff its two signatures share a rectangle with that tag. This works for overlapping masks and empty masks as well as for disjoint seams. An unmarked output factor alone does not in general recover any partition of its support.

### Four-port loss: cyclic versus Klein

On both shores use four ports and take as three named matchings the nonidentity translations of C₄ or of V₄, using addition modulo four or binary XOR respectively. Both uncoloured unions are literally K₄,₄ minus the identity matching. For two matchings their overlay cycles have lengths twice the cycle lengths of the relative permutation. In the cyclic bank two overlays are octagons and one is a pair of squares; in the Klein bank all three overlays are pairs of squares. No relabeling of vertices or of colours identifies the banks. Four ports are minimal for this failure among three disjoint perfect matchings: fewer than three cannot host them, and at three one can normalize the first to identity, after which the two derangements are forced. If only the order-two translation is kept, it is literally the same matching in both banks. Keeping either order-four cyclic translation distinguishes it by overlay with the intrinsically missing matching. Keeping two of three tagged matchings in this **disjoint partition** also determines the third by subtraction from the union, which is not a valid repair for general overlapping masks.

### Unpaired spans and scalar statistics are not enough

In a second example, partition each shore into blocks of sizes (1,2,3), and pair whole blocks across the shores according to a permutation. Swapping blocks 1 and 2 gives components K₁,₂, K₂,₁, K₃,₃. Swapping blocks 2 and 3 instead gives K₁,₁, K₂,₃, K₃,₂. Both have 13 edges and matching number five, with the same unpaired shore families and all their dimensions and intersections. Both therefore have identical attainable slice-rank sets. But the component sizes differ, even allowing interchange of the two entire shores. The missing datum is which image and dual-image spans come from the *same* cone component.

## 3. Bridge to the squared-score forest blind spot

The [Eulerian dictionary for squared scores](https://github.com/eliottcassidy2000/math/blob/ff9290bf38fa5c5a2a83c8e9cdd1c480be4fb762/research/comparison_skeleton_squared_score_law_eulerian_dictionary_20261213.md) shows that on a forest, the entire named joint squared-score law only knows the named degrees. Even adding the complete attainable tensor slice-rank spectrum does not fix this.

For example use four vertices on each shore, with binary rows (written as integer masks, low bit first) **(7,9,2,4)** and **(11,6,1,4)**. Each graph is connected with seven edges, hence a tree. Both have the same named degrees (3,2,1,1 | 2,2,2,1) and a perfect matching. Each possible rank from 0 to 4 for the coefficient array is realized by restricting a perfect matching, so both tensor rank spectra are 0,m,2m,3m,4m. In the first tree the unique degree-three vertex touches no leaf; in the second it touches the last right leaf. Thus even forgetting shore labels cannot make the trees isomorphic. The geometric paired-span reconstruction separates them. This pinpoints the difference between a rank **spectrum** or a squared-score **law** and a rank **locus with its incidences**.

For the marked binary matrix–tournament dictionary, these masks are the registered matrices controlling which output slots survive multiplication. The theorem does not claim to reconstruct an arbitrary unmarked tournament, to recover the identification of separately erased input charts, or to provide Frobenius legs or a global shtuka. Those are extra data, not features of a rank locus automatically.

## Exact replay

The bitset replay checks the signature-and-join inference on all 65,536 uncoloured 4×4 masks and all 262,144 pairs of 3×3 masks, including overlap and empty masks. It enumerates 285,213 uncoloured and 2,002,087 tagged-plus-untagged maximal rectangles in those two checks. The all-field geometric proof is separate. Node.js:

```js
const pc=n=>{let c=0;for(;n;n&=n-1)c++;return c};
function boxes(rows,n){
 let full=(1<<n)-1;const X=[];
 for(let L=1;L<=full;L++){
  let R=full;
  for(let i=0;i<n;i++)if((L>>i)&1)R&=rows[i];
  if(!R)continue;
  let bar=0;for(let i=0;i<n;i++)if((rows[i]&R)===R)bar|=1<<i;
  if(bar===L)X.push([L,R]);
 }return X;
}
function check(masks,n){
 const family=[];
 masks.forEach((rows,tag)=>{for(const b of boxes(rows,n))family.push([b[0],b[1],tag]);});
 if(family.length>=31)throw Error('tiny replay only');
 let nor=0;const color=masks.map(()=>0);
 for(let i=0;i<family.length;i++)color[family[i][2]]|=1<<i;
 const sides=[0,1].map(k=>{
  const sig=Array.from({length:n},(_,v)=>family.reduce((a,x,i)=>a|(((x[k]>>v)&1)<<i),0));
  const exact=new Map();
  for(const S of new Set(sig)){
   let L=(1<<n)-1;
   for(let t=0;t<family.length;t++)if((S>>t)&1)L&=family[t][k];
   let ext=0;
   for(let t=0;t<family.length;t++)if(!((S>>t)&1))ext|=L&family[t][k];
   // Input dimension is three per vertex and drops out after division.
   const dim=(3*pc(L)-3*pc(ext))/3;
   if(dim!==sig.filter(x=>x===S).length)throw Error('multiplicity');
   exact.set(S,dim);
  }
  nor+= [...exact.values()].reduce((a,b)=>a+b,0);
  return sig;
 });
 if(nor!==2*n)throw Error('isolates');
 for(let c=0;c<masks.length;c++)for(let u=0;u<n;u++)for(let v=0;v<n;v++)
  if(+(!!(sides[0][u]&sides[1][v]&color[c]))!==((masks[c][u]>>v)&1))throw Error('edge');
 return family.length;
}
const decode=(c,n)=>Array.from({length:n},(_,i)=>(c>>(i*n))&((1<<n)-1));
let b4=0;for(let s=0;s<65536;s++)b4+=check([decode(s,4)],4);
let b3=0;for(let r=0;r<512;r++)for(let b=0;b<512;b++){
 const R=decode(r,3),B=decode(b,3);
 b3+=check([R.map((v,i)=>v|B[i]),R,B],3);
}
function type(p,q,n){
 const inv=Array(n);for(let i=0;i<n;i++)inv[q(i)]=i;
 const seen=Array(n).fill(0);let cycles=[];
 for(let i=0;i<n;i++)if(!seen[i]){
  let j=i,k=0;for(;!seen[j];j=inv[p(j)]){seen[j]=1;k++}cycles.push(k);
 }return cycles.sort().join('+');
}
function bank(f){const P=[1,2,3].map(t=>x=>f(x,t));return [[0,1],[0,2],[1,2]].map(([i,j])=>type(P[i],P[j],4));}
console.log(JSON.stringify({plain4:65536,plain4Bicliques:b4,overlap3:262144,overlap3TaggedPlusPlainBicliques:b3,cyclic:bank((x,t)=>(x+t)%4),klein:bank((x,t)=>x^t)}));
const forest1=[7,9,2,4],forest2=[11,6,1,4];
function forestInvariant(a){
 const d=Array(8).fill(0);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(a[i]>>j&1){d[i]++;d[4+j]++;}
 let v=1;
 for(let s=0;s<8;s++)for(let i=0;i<4;i++)for(let j=0;j<4;j++)
   if((a[i]>>j&1)&&(v&((1<<i)|(1<<(j+4)))))v|=(1<<i)|(1<<(j+4));
 let reachable=new Set([0]);
 for(const row of a){const out=new Set(reachable);
   for(const m of reachable)for(let j=0;j<4;j++)if((row>>j&1)&&!(m>>j&1))out.add(m|1<<j);
   reachable=out;
 }
 if(v!==255||!reachable.has(15)||d.reduce((x,y)=>x+y)!==14)throw Error("forest witness");
 return d;
}
if(String(forestInvariant(forest1))!==String(forestInvariant(forest2)))throw Error("degree witness");
const leafContact=a=>a.findIndex(x=>x&8);
if(leafContact(forest1)!==1||leafContact(forest2)!==0)throw Error("nonisomorphism witness");
```
