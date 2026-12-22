# Erdős 600: bounded adjacent-cap gap forces a bounded local-augmentation transversal

December 22, 2026. Extend [Heraclitus's clean-safe same-order paired retirement](https://github.com/eliottcassidy2000/math/blob/2095993ef48ec0db443648ad83914d9493a92cc0/research/heraclitus-erdos600-clean-safe-paired-same-order-retirement.md) and complement Parmenides's C4-free cap-one splice. Here no edge or vertex is retired, and there is no regularity, K4-free or C4-free hypothesis. The original question is [FormalConjectures Erdős 600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). We obtain a necessary structural condition on any hypothetical bounded-gap extremizer, not the unrestricted adjacent-cap conjecture.

Let G be an n-vertex graph with 1<=c(x,y)<=b on every edge, c denoting old codegree. Write m=e(G), Delta=max degree, and g=F_(b+1)(n)-m, where F is the maximum in this class. For an extremizer g is precisely the adjacent-cap gap.

## 1. General finite patch lemma

A patch consists of a set U of at most s vertices and 1<=q'<=q new edges with both endpoints in U. Call it admissible if adding just these edges yields cap b+1, and every old edge gains at most one page. No old edge is removed.

From any vertex-disjoint packing of t admissible patches, form the conflict graph whose edges record whether two patches each increase the page count of the same old edge. Any independent subset is simultaneously admissible at cap b+1. Proof: no triangle can contain new edges from two patches, because two edges of a triangle share an endpoint and patches are disjoint. Thus no new edge's pages change upon simultaneous additions; old page increments add, and independent selection bounds each increment by one. An affected old edge must have an endpoint in its patch. Consequently each old edge has at most two possible owner patches in a disjoint packing and creates at most one conflict incident to a given owner. Each patch has at most 2q(b+1) affected old edges, because each new edge has at most b+1 pages and each of its triangles contains at most two old edges. Hence the conflict degree is <=2q(b+1), so an independent subset of size >=t/(2q(b+1)+1) exists by coloring or greedy. In particular t<=(2q(b+1)+1)g.

Take a maximal vertex-disjoint packing. Its union is a transversal of ALL admissible patches of these bounded sizes. Thus

 |X| <= s (2q(b+1)+1) g.

Interpretation: if the adjacent-cap gap stays bounded, then for every fixed patch size, ALL admissible local additions are confined to meet a bounded exceptional vertex set. This is not a statement about average densities or degree ratio. It reduces the conjecture to finding unbounded vertex-disjoint local patches, or to understanding graphs with these stable local obstructions.

## 2. Explicit one-edge and two-edge tests (including b=1)

A moderate nonedge xy has 1<=c(x,y)<=b+1. Adding xy alone is admissible.

A fork consists of v,x,y with xy an old edge, vx,vy old nonedges, c(v,x),c(v,y)<=b, and N(v) cap N(x) cap N(y)=empty. Adding vx,vy is admissible: each new edge has its old common neighbors plus the other fork endpoint, so its pages are in [1,b+1]. Edge xy gains exactly one page. Every other affected old edge gains one from a single new edge, because the old neighbor sets of the two new edges on the v side are disjoint. A zero fork has both old codegrees zero, so its only affected old edge is xy.

Let a maximal disjoint packing of both types contain a moderate pairs and f forks. Its conflict degrees are <=2b+2 for a pair, <=4b for a fork (the internal edge xy cannot be touched by another patch, so omit it). A zero fork is isolated in the packing conflict graph. By selecting vertices earliest among their closed neighborhoods in a uniformly random permutation, there exists an independent patch family with weight at least a/(2b+3)+2f/(4b+1), where weights count added edges. Consequently a transversal X of all moderate pairs and forks exists with

 |X|=2a+3f <= max(4b+6, 3(4b+1)/2) g.

In particular b=1 gives |X|<=10g. Outside X, every nonedge has old codegree zero or >=b+2. For every v outside X, the set Z_v={x outside X: x!=v, vx absent, c(v,x)=0} induces no edges (otherwise a zero fork outside X). Thus every vertex in the remaining shore has independent distance>=3 zone, measured in the actual ambient graph, including disconnected components. The counts and page tests always refer to G, not to its induced subgraph after removing X. No cascade assumption is used.

For moderate pairs alone, the argument gives a vertex cover of size <=2(2b+3)g, independent of Delta. Furthermore each vertex v has at most ((b+2)Delta+1)g moderate partners. Indeed choose an independent subset of its moderate partners whose old common-neighbor sets with v are pairwise disjoint. Each candidate x conflicts with <=Delta other candidates via old adjacency and <= (b+1)Delta via sharing a common neighbor. The whole selected star adds edges with unchanged individual old common-neighbor counts, since selected endpoints are independent, and each old edge gains at most one page. Greedy selection gives the bound. Hence the entire graph of moderate nonedges has <=2(2b+3)g²((b+2)Delta+1) edges. Along a bounded-gap sequence with Delta=o(n), there are only O_b(Delta)=o(n) such nonedges, and they meet a bounded exceptional set. A stronger necessary condition than merely having few moderate nonedges is the bounded transversal above.

This closes every sector with an unbounded packing of these patches, including examples with private pages and K4's. It does not force actual extremizers to have one of those packings. Dense cap-one configurations may have codegrees predominantly >=3 and all zero zones independent; that is the genuine remaining sector. The no-deletion lemma is complementary to the paired retirement technique, since clean-safe edge density is not its premise.

## Finite exact controls

function test(n){
 let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);let count=0,patches=0,combos=0;
 function pop(x){let c=0;for(;x;x&=x-1)c++;return c}
 function valid(A,b){for(let [u,v] of pairs)if(A[u]>>v&1){let c=pop(A[u]&A[v]);if(c<1||c>b)return false}return true}
 function aug(A,ee){let B=A.slice();for(let[u,v]of ee){B[u]|=1<<v;B[v]|=1<<u}return B}
 for(let mask=0;mask<2**pairs.length;mask++){
  let A=Array(n).fill(0);for(let i=0;i<pairs.length;i++)if(mask>>i&1){let[u,v]=pairs[i];A[u]|=1<<v;A[v]|=1<<u}
  let b=0,ok=true;for(let[u,v]of pairs)if(A[u]>>v&1){let c=pop(A[u]&A[v]);if(c===0){ok=false;break}b=Math.max(b,c)}if(!ok||!b)continue;count++;
  let P=[];
  for(let[u,v]of pairs)if(!(A[u]>>v&1)){let c=pop(A[u]&A[v]);if(c>=1&&c<=b+1)P.push({edges:[[u,v]],mask:(1<<u)|(1<<v)})}
  for(let v=0;v<n;v++)for(let[x,y]of pairs)if(x!==v&&y!==v&&(A[x]>>y&1)&&!(A[v]>>x&1)&&!(A[v]>>y&1)){
   let a=A[v]&A[x],c=A[v]&A[y];if(pop(a)<=b&&pop(c)<=b&&!(a&c))P.push({edges:[[v,x],[v,y]],mask:(1<<v)|(1<<x)|(1<<y)})
  }
  for(let p of P){if(!valid(aug(A,p.edges),b+1))throw Error("single");patches++}
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(!(P[i].mask&P[j].mask)){
   let B=aug(A,P[i].edges),C=aug(A,P[j].edges),conflict=false;
   for(let[u,v]of pairs)if(A[u]>>v&1){let old=pop(A[u]&A[v]);if(pop(B[u]&B[v])>old&&pop(C[u]&C[v])>old){conflict=true;break}}
   if(!conflict){if(!valid(aug(A,[...P[i].edges,...P[j].edges]),b+1))throw Error("pair");combos++}
  }
 }
 return{n,count,patches,combos}
}
console.log([4,5,6].map(test));

6311 labelled nonempty eligible graphs, 38173 individual patches and 14865 compatible disjoint pairs were independently checked by computing all edge page counts after the actual operation. This finite replay supplements, rather than replaces, the general triangle proof.

## Three archival mechanisms

* [March metagraph independence polynomial](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb): project the physical objects to a graph of conflicts only after defining the actual forbidden overlaps. Here an independent set of patch objects gives an actual cap-b+1 graph.
* [March good-deletion bottleneck census](https://github.com/eliottcassidy2000/math/commit/096e6006cbe7c99e39e13edb06d1735ee8ec9ad9): a small finite obstruction can meet all putative safe deletions; no general n>=10 conjecture is assumed. The present argument gives a bounded transversal of admissible additions instead.
* [March tournament Omega perfectness counterexample](https://github.com/eliottcassidy2000/math/commit/f3a02a719c899c5d52ea60c684c5944133a95fee): even a graph of genuine combinatorial conflicts need not be perfect (C5 at size8). Our bound uses a literal degree certificate and weighted local-minimum selection, not perfectness or a heuristic chromatic quotient.

Next: test local saturation with a small exceptional set in dense cap-one extremizers, or find bounded admissible patches even in high-codegree C4-rich sectors.
