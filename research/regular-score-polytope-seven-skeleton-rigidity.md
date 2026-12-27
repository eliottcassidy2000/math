# Seven-site regular score polytope: its one-skeleton recovers the facet pairs

**Finite exact.** At n=7, the graph of the regular score polytope has automorphism group S₇×C₂, with global converse as the C₂ factor. Its 42 coordinate facets and their 21 pairs are determined by the abstract graph. Two named graph vertices suffice for an exact rooted graph decoder. This extends the [five-site graph calculation and all-order face-lattice automorphism theorem](https://github.com/eliottcassidy2000/each-problem/commit/f0d02a4cdb2a90998311eef80b2c235a8c29e6fd) at the next odd order. It does not establish graph rigidity at n≥9.

The graph has 2,640 vertices and 161,880 edges. Its degree frequencies are 115:720, 124:1,680, and 136:240. Encode a tournament by lexicographic unordered-pair bits, bit one for i→j when i<j. Let x=17976, y=1316408. Start partition refinement with graph degree and distinguish x as a singleton. Iteratively replace each color by its old color and sorted multiset of neighbor colors. The successive numbers of colors are 4,7,112,248; the stable cell containing y has size 14. With both x,y given different singleton colors, the counts are 5,14,1483,2640, so the pointwise stabilizer of the pair is trivial.

There are at most 720 images of x by its degree, at most 14 images of y once x is fixed, and at most one automorphism fixing both. Thus the graph group has order at most 10,080. The face-lattice theorem supplies a faithful S₇×C₂ subgroup of this order acting on the graph, yielding equality. In particular any graph isomorphism to the explicit score-polytope graph gives the same family of transported coordinate facets: a different identification differs by a relabeling or global converse. One may reconstruct by trying candidate image pins, refining to singleton colors, and checking adjacency. The proof uses graph incidence only, not coordinates or a preinstalled distance metric in the refinement.

## Reproducible exact graph and refinement

Polytope adjacency is exactly reversal of a single directed simple cycle, by the [minimum common face rule](https://github.com/eliottcassidy2000/each-problem/commit/614a8d7dbc992d1843ff979a7629b7e5dc9bdb8a). The following generates all regular boards using residual outdegrees, then all graph edges by traversing directed cycles starting from their least site. Sorting neighbor colors is essential: using neighbor discovery order would leak the labels into the graph invariant.

```js
const n=7, all=127, D=Array(n).fill(0), r=Array(n).fill(3);
const E=Array.from({length:n},()=>[]), pc=new Uint8Array(128);
for(let i=1;i<=all;i++)pc[i]=pc[i>>1]+(i&1);
let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=1<<z++;
const list=[], index=new Map();
function boards(i,mask){
 if(i===n){index.set(mask,list.length);list.push([mask,D.slice()]);return}
 const hi=all^((1<<(i+1))-1);
 for(let s=hi;;s=(s-1)&hi){
  if(pc[s]===r[i]){
   D[i]=(D[i]&~hi)|s;let ok=true,next=mask;
   for(let j=i+1;j<n;j++){
    const t=(s>>j)&1;r[j]-=1-t;
    D[j]=(D[j]&~(1<<i))|((1-t)<<i);
    if(t)next|=E[i][j];
    if(r[j]<0||r[j]>n-i-2)ok=false;
   }
   if(ok)boards(i+1,next);
   for(let j=i+1;j<n;j++)r[j]+=1-((s>>j)&1);
  }
  if(!s)break;
 }
}
boards(0,0);
const adj=list.map(([mask,A])=>{
 const B=[];
 for(let a=0;a<n;a++){
  const hi=all^((1<<(a+1))-1);
  function walk(v,S,e,d){
   if(d>=3&&(A[v]>>a&1)) B.push(index.get(mask^e^E[v][a]));
   for(let p=A[v]&hi&~S;p;p&=p-1){
    const b=31-Math.clz32(p&-p);
    walk(b,S|(1<<b),e^E[v][b],d+1);
   }
  }
  walk(a,1<<a,0,1);
 }
 if(B.includes(undefined)||new Set(B).size!==B.length)throw Error("bad cycle");
 return B;
});
const hist={};
for(const B of adj)hist[B.length]=(hist[B.length]||0)+1;
function refine(pins){
 let C=adj.map((a,i)=>pins.includes(i)?-1-pins.indexOf(i):a.length);
 let s=new Set(C).size,growth=[s];
 for(;;){
  const M=new Map();
  const X=C.map((c,i)=>{
   const key=c+"|"+adj[i].map(v=>C[v]).sort((a,b)=>a-b).join(",");
   if(!M.has(key))M.set(key,M.size);
   return M.get(key);
  });
  if(s===M.size)return {color:X,growth};
  C=X;s=M.size;growth.push(s);
 }
}
const x=index.get(17976),y=index.get(1316408);
const A=refine([x]),B=refine([x,y]);
console.log(hist,A.growth,A.color.filter(c=>c===A.color[y]).length,B.growth);
```

Archive lenses: the [edge-direction fourth moment](https://github.com/eliottcassidy2000/math/blob/e74c6ba37c32c91ff74c333b53326485c3676962/research/regular-tournament-frame-fourth-moment-exact-minimum-edge-directions.md) recovers the same physical coordinate directions using metric data, which are not used here; [false dependence after projection](https://github.com/eliottcassidy2000/math/commit/bcbdbf95fe64e6974093414dfa7971f7b714932e) warns that a coarse invariant needs a literal witness, supplied here by two pins; [principal self-converse paths](https://github.com/eliottcassidy2000/math/commit/1f59048a8255dcf3cd1959aeb40ff839cc37979c) keeps the symmetry type of a named carrier separate from optimization on the graph.

## Distance markers are a different resource

An independent Paley-root refinement found the same automorphism group in the parallel discussion. The two pins above use a different root orbit. Two pins for **color refinement** do not mean their two distances distinguish the vertices.

At seven sites an explicit distance-only resolving set of size 21 is
```
1872568,1437926,566580,26154,1166933,646355,969486,1646106,756396,1528028,
1958349,1393080,553827,478603,1500039,1530571,1156773,830762,930218,1618610,138802
```
Breadth-first distances to these masks give 2,640 distinct vectors. They were found by greedily minimizing the number of pairs of indistinguishable boards, using as a candidate pool the 128 indices floor(j·2640/128), j=0,…,127, in the order of the replay above. After 19 and 20 anchors there remain respectively six and two unresolved pairs. No minimality claim is made.

More generally the number of singleton distance markers required to resolve the entire n-site graph is Ω(n²/log n), even though a much smaller graph automorphism base might exist. The diameter is at most binom(n,2)/3: for two regular boards the discrepancy in the orientation of the first board is a balanced digraph, and decomposing its arcs into disjoint directed cycles gives a legal path of at most that many flips. The vertex count is at least 2^(t²), where t is the greatest odd integer at most n/3. To see it, start with the cyclic ordinal composition of three regular t-site blocks. On the three blocks use the t² directed triangles with site indices (a,b,a+b mod t). These triangles are pairwise edge-disjoint; independently reversing any subset preserves regularity and gives different boards. To reach order n add zero, two or four vertices. A two-vertex extension of a regular odd-order b-site tournament preserving all its arcs is obtained by adding x→y, choosing (b−1)/2 old sites to lose to x and beat y, and assigning the opposite pattern to the others. Each old vertex gains exactly one win and both new ones have score (b+1)/2. Thus the independent bank injects into the required score fiber.

A marker gives at most diameter+1 possible integers. Taking logs proves the bound. This obstructs a bounded number of raw singleton distances as a **vertex decoder**; it does not rule out recovering facets using distance distributions, whole marked sets, or iterative refinement.
