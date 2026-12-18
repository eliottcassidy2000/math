# The optimal clean single-anchor quartet bank, and sharp six-name fault budgets

[Full-bank quartet distance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4f0480e1b501ea4f64167bb6ab7d5e00bcf9f992/sources/split-witt-full-quartet-register-exact-fault-distance.md) measures resilience when every quartet is read. [Two fixed anchors](https://github.com/eliottcassidy2000/math/blob/57db1fa0ecfad4ac2be489129123b888991b4537/research/weil-witt-two-anchor-cross-ratio-loss.md) reconstruct the named tree but take C(g−2,2) symbols. With only **one** fixed anchor, the exact clean linear budget is ceil(g(g−3)/4). For six labels the optimal single-anchor budgets are exactly 5, 8, 10 for fault distances 1, 2, 3, even when only actual split trees are required. This concerns the full named split data; the [three-quartet split proxy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a068682631b75b2be80ccf933bcfff48d97e3806/sources/frobenius-witt-six-mark-three-quartet-proxy.md) targets different, unlabeled invariants.

## Gauge reduction to triangle connectivity

Fix anchor a. For symmetric pair weights W let w_ij=W_ij−W_ai−W_aj on the n=g−1 remaining names. The two signed reads on {a,i,j,k} give the two differences among w_ij,w_ik,w_jk. Adding the same constant to all of w is exactly the freedom left by vertex gauge. Regard each of the M=C(n,2) edges of the complete graph as a vertex of an auxiliary triangle hypergraph. A selected triangle is a hyperedge joining its three edges. The bank determines arbitrary w up to constants iff this hypergraph is connected, and after failures the same mechanism applies to the surviving hyperedges. Forests, graph margins, and linear recovery all use the number of connected components, but ordinary triangle edge coverage alone is not enough here; compare [the classical triangle edge-cover problem](https://onlinelibrary.wiley.com/doi/10.1002/jgt.3190130312).

Each triangle can merge at most three components, so at least ceil((M−1)/2) reads are necessary for linear completeness, even if one uses anchor-free quartets instead (each has only two scalar coordinates). The following construction with one anchor attains this bound for every n≥3. All edges read so far belong to one component. Maintain either **full** coverage when M is odd, or coverage of **all but one** edge when M is even. Each step adds two names x,y; the parity of M changes.

- Start at n=3 with one triangle, or n=4 with two triangles sharing an edge.
- From full coverage to one missing edge: if n is even, pair old names in a perfect matching and read triangles for x and for y on those pairs. Only xy remains. If n is odd, pair all but u for x, and all but v for y, taking u≠v. The only uncovered edges are xu,yv,xy. Read xyu using yu, leaving yv. Cost n in either case.
- From one missing edge uv to full: if n is even, pair all old names for y avoiding uv and pair all old names except u,v for x. Read xyu using yu, then xuv using xu. If n is odd, pair all but u for x and all but v for y. Read xyu using yu, then yuv using yu. In each case the two final reads attach exactly two new edges each, and the cost is n+1.
- If the target n ends with one edge missing, take any triangle containing it to finish.

Every matching triangle attaches at an already-covered old edge; in the constructions the matching never uses the old missing pair. For n even and a missing pair, n≥4 so a perfect matching avoiding the pair exists. This proves the exact linear bound and a physical upper bound at all primes for all n. It does not assert optimality among physical-only banks in every dimension.

## Exact six-name single-anchor fault budgets for actual trees

Here n=5. An isolated positive collision on {i,j}, versus the star, disagrees precisely on the triangles containing edge ij. These are physical over p≥6, fixing the anchor at infinity and using residue-separated remaining points except for the chosen pair.

* **Clean: five necessary.** A smaller bank could only work if it covered all edges. Four triangles covering K₅ give each vertex at least two incidences. Four incidences at one vertex would leave at least two edges outside it uncovered, so the only incidence list is (3,3,2,2,2). A degree-two triangle vertex uses all four neighbors, so no edge touching it repeats. Only the edge between the degree-three vertices can repeat and must occur in three triangles. The fourth triangle consists of the other three names. Give that triple one unit of collision depth versus the star; every chosen triangle sees equal weights on its three edges. This is physical (use one shared residue for the triple and separate second digits). Fewer than four cannot even cover all pairs. The general construction gives a five-read bank.
* **One erasure: eight necessary.** Each pair must occur at least twice. Seven triangles would omit three of the ten triangles, pairwise edge-disjoint. Three such triangles would cover nine edges and leave one; this is impossible because a union of edge-disjoint triangles has even degree at every vertex, whereas K₅ minus one edge does not. With eight, omit triangles 014 and 234 on remaining names 0,1,2,3,4. The exhaustive check below certifies distance two even for arbitrary pair weights.
* **One wrong read or two erasures: ten necessary.** To get distance three, all three triangles through each edge must be present. The full single-anchor bank has distance n−2=3. More generally, for any nonconstant two-coloring of the edges of K_n there are two adjacent edges of different colors. Their triangle is mixed. For every other vertex, at least one of the three triangles formed by adding it to two vertices of this mixed triangle must be mixed; otherwise the first two triangles sharing the external edge at the common vertex force the two differently colored original edges to agree. This gives n−2, attained by one exceptional edge. For more than two numerical values, collapse any nontrivial level set to one color; this can only decrease the set of mixed triangles.

For the eight-symbol replay, a cut is any nonconstant coloring of the ten edges by two colors, up to complementation (511 choices). The support of the numerical difference word contains a binary cut's support by level-set collapse, and every such cut itself occurs in the ambient linear code. Checking all 1024 banks gives 216 distinct cut supports; the minimum bank sizes for distance ≥1, ≥2 and ≥3 are 5,8,10, with 72,15,1 banks of those sizes respectively. The counts of minimal banks pertain to the ambient linear model, whereas the size lower bounds above have physical witnesses.

```js
const n=5, E=(i,j)=>j*(j-1)/2+i, T=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
  T.push([E(i,j),E(i,k),E(j,k)]);
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;}, cuts=new Set();
for(let m=1;m<512;m++){
  let c=0;
  for(let t=0;t<T.length;t++){
    const [i,j,k]=T[t], a=m>>i&1,b=m>>j&1,d=m>>k&1;
    if(a!==b||b!==d)c|=1<<t;
  }
  cuts.add(c);
}
const best=[0,11,11,11],counts=[0,0,0,0];
for(let m=0;m<1024;m++){
  const k=pop(m);
  let d=10;for(const c of cuts)d=Math.min(d,pop(c&m));
  for(let j=1;j<=Math.min(d,3);j++){
    if(k<best[j]){best[j]=k;counts[j]=1;}
    else if(k===best[j])counts[j]++;
  }
}
if(cuts.size!==216||best.join(",")!=="0,5,8,10"||counts.join(",")!=="0,72,15,1")
  throw Error("quartet code replay");
```

The [margin/girth card](https://github.com/eliottcassidy2000/abstract-structures/blob/e505c081a8a90b0a2d499bef9d4d4bf539e49408/abstract-concepts/gilbreath-shared-clock-bipartite-girth-margins.md) separates independent constraints from mere visible incidence; the two-anchor card supplies the named tree target; and the full-bank fault register supplies the level-set adversary viewpoint. This work is a split local readout, not global arithmetic gluing.
