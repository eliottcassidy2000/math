# Sharp mixed-triangle banks at every intermediate distance

**Theorem (all finite shore sizes).** Let k,m ≥ 2 and 2 ≤ d ≤ min(k,m). Among sets of distinct mixed triangles of a complete graph on a k-root and m-leaf shore, the minimum number of binary triangle parity reads whose distance on switching classes is at least d is exactly

    d [C(k,2) + C(m,2)].

Independently and concurrently, [Littlewood](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) established the same sharp bound by related paired lifts. This is a self-contained vertex-transitive graph proof. The theorem closes the intermediate-distance question left by [Euler's incidence bound](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md), [Gauss's shared Hamilton cycle bank](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md) and [Cauchy's all-shore distance-two theorem](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md). It answers Parmenides's question about lifting two vertices beyond a single parity checksum. At d≥3 replace the alternating seam by an entire regular edge-connected graph, not independent copies of cycles.

All edge differences and sums below are binary. A switching difference is a coboundary of vertex potentials; triangle reads annihilate switches. Every same-shore edge must occur in at least d reads, because its isolated flip is not a switch. Each mixed triangle pays for exactly one such edge. This gives the lower bound.

## Balanced two-vertex lift

Start with d roots and d leaves, reading every mixed triangle. If a mixed report is nonzero, the tetrahedron identity forces at least one other nonzero among three reports for each opposite choice of an extra vertex on the two-vertex shore. More explicitly, for a two-root/one-leaf read, each of the d−1 other leaves gives a disjoint triple of other mixed reads. For a one-root/two-leaf read exchange shores. Thus at least d reports are nonzero; if all mixed reads vanish then every pure triangle vanishes by adjoining an opposite-shore vertex, so the difference is a switch.

Suppose the optimal d-bank exists at n+n. Add root R and leaf L. For each old root r read (R,r,L) and (R,r,i) for d−1 old leaves i=r,r+1,...,r+d−2 modulo n. For each old leaf i read (L,i,R) and (L,i,r) for d−1 old roots r=i,i+1,...,i+d−2, except at d=2 use r=i+1. This adds exactly 2nd reads, one set of d per new same-shore edge, and no repeated triangles.

Suppose fewer than d overall reports are nonzero. The old bank implies the old edge differences form a switch, so gauge them all to zero. Define the new cross differences x_i=(R,i), z_r=(L,r), y=(R,L), and same-shore differences s_r=(R,r), t_i=(L,i). Change coordinates:
 
    X_i=x_i+y, Z_r=z_r, S_r=s_r+y, T_i=t_i.

The new reports are edge differences on an ordinary graph with vertices S_r,T_i,X_i,Z_r:
 
    S_r -- Z_r,  S_r -- X_(r+j) for j=0,...,d−2
    T_i -- X_i,  T_i -- Z_(i+j) for j=0,...,d−2.
 
At d=2 change the last neighbor to Z_(i+1). The graph is a single cycle of length 4n at d=2. For d≥3 it is connected and d-regular: offsets 0 and 1 connect all indices, and the cross matchings connect the two types. It is vertex-transitive: simultaneous cyclic translations, the exchange (S,T)(X,Z), and the exchange (S_r,X_(-r))(T_r,Z_(-r)) generate a transitive action. Hence its edge connectivity equals d (short proof below).

Every nonconstant assignment of S,T,X,Z therefore produces at least d nonzero reports. With fewer than d, the assignment must be constant c. In original edge coordinates all edges from R to the old graph equal c+y, all from L equal c, and the R-L edge equals y. This is exactly the switch with potentials c+y and c on the new vertices. The enlarged bank has distance at least d and meets the lower bound.

## Append leaves to reach every rectangle

Without loss k≤m. Build k+k by the previous lift. Given k roots and j≥k leaves, append a leaf L. For each old leaf i (indexed 0,...,j−1), read (L,i,r) at roots r=i,...,i+d−1 modulo k. These are d distinct reads per new color and exactly jd new reads.

Gauge the old edges to zero as before. The new reports are s_i+x_r, where s_i=(L,i), x_r=(L,r). The graph of these reads has a connected d-regular vertex-transitive bipartite core on the k roots and first k leaf-color vertices (cyclic offsets 0,...,d−1; translations and shore-swap with index negation are automorphisms). Additional leaf-color vertices each attach to d distinct root vertices. Every cut splitting the core has at least d edges; every nontrivial cut not splitting it separates at least one extra vertex from all d neighbors. Thus again fewer than d reports force a constant assignment, which represents precisely a switch at L.

The two steps prove the theorem, including unequal, composite and even shores. They yield a recursive decoder: recover the old switching class, subtract its contributions to the new reads, then recover relative potentials along d edge-disjoint paths. Gauge constants are harmless; the same decoder tolerates t wrong reports and f erasures whenever 2t+f<d. A single same-shore edge flip attains the distance exactly.

## Elementary edge-connectivity lemma

For completeness, let G be a connected vertex-transitive simple d-regular graph. Suppose its minimum nontrivial cut is λ. Choose a shore A of a minimum cut with minimum cardinality, hence |A|≤|V|/2. Distinct automorphic images of A cannot intersect: their union is proper (equal cardinality and nonempty intersection), and submodularity would give a smaller minimum-cut shore at their intersection. By transitivity these images partition the graph, and automorphisms preserving A act transitively on A. If |A|=h, all vertices in A have the same positive external degree, so λ≥h. If h>d this already contradicts λ≤d. If h≤d, each vertex has at most h−1 internal edges, yielding λ≥h(d−h+1)≥d. Thus λ=d.

## Archive dictionary and arithmetic boundary

- [Vertex-transitive substitution obstruction](https://github.com/eliottcassidy2000/math/commit/f2e7dfc22fa48cdb32fb36dd75949e88333b41cc): transitivity need not survive a substitution; here it is placed on the *new comparison graph* rather than imposed on all tournament labels.
- [Graceful/Berggren placement analysis](https://github.com/eliottcassidy2000/math/commit/7753cddad9fa191984abba0e8a6b83b7666cc0c1): adding a marked pair preserves the earlier certificate and prices only the new seam. The exact algebra here is a cut code, not a claim of Berggren descent.
- [Zeckendorf six-state carry readout](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db): change coordinates to isolate the hidden carry y, so every new observation reads a difference with common gauge.
- [Petersen two-cut stability](https://github.com/eliottcassidy2000/math/commit/105bf1d6667e50170a16a332d7781123bc07d3a1): edge connectivity, rather than pair coverage alone, controls robustness. The literal four types in the balanced lift give a marked tetrahedral completion.

The existing quaternionic determinant sign gap for each mixed triangle is unchanged because this bank only selects among the already available mixed reads. This is an unconditional finite combinatorial theorem. It neither establishes the proposed BSD manuscript's arithmetic comparison theorem nor extracts rational points. It directly closes the sampling problem in the finite model generated by that manuscript.

## Replay (JavaScript, exact GF(2) ranks)

```js
function bank(k,m,d){
 if(k>m)return bank(m,k,d).map(t=>t.map(([s,i])=>[1-s,i]));
 let B=[];
 for(let r=0;r<d;r++)for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)B.push([[0,r],[1,i],[1,j]],[[1,r],[0,i],[0,j]]);
 for(let n=d;n<k;n++){
   for(let r=0;r<n;r++){
    B.push([[0,n],[0,r],[1,n]],[[1,n],[1,r],[0,n]]);
    for(let s=0;s<d-1;s++){
      B.push([[0,n],[0,r],[1,(r+s)%n]],[[1,n],[1,r],[0,(r+s+(d===2?1:0))%n]]);
    }
   }
 }
 for(let j=k;j<m;j++)for(let i=0;i<j;i++)for(let s=0;s<d;s++)B.push([[1,j],[1,i],[0,(i+s)%k]]);
 return B;
}
function verify(k,m,d){let B=bank(k,m,d),n=k+m,N=(n-1)*(n-2)/2,F={},z=0;
for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)F[i+","+j]=1n<<BigInt(z++);
const rows=B.map(t=>{let a=t.map(([s,i])=>s===0?i:k+i).sort((a,b)=>a-b);return (F[a[0]+","+a[1]]||0n)^(F[a[0]+","+a[2]]||0n)^(F[a[1]+","+a[2]]||0n)});
function rank(S){let a={},r=0;for(let i=0;i<rows.length;i++){if(S.includes(i))continue;let x=rows[i];while(x){let h=x.toString(2).length;if(a[h])x^=a[h];else{a[h]=x;r++;break;}}}return r;}
let count=0,fail=null;function rec(S,start){if(fail)return;if(S.length===d-1){count++;if(rank(S)!==N)fail=S;return;}for(let i=start;i<rows.length;i++)rec([...S,i],i+1);}
rec([],0);return {k,m,d,reads:rows.length,target:d*(k*(k-1)+m*(m-1))/2,count,fail};}
for(const [k,m,d] of [[3,3,2],[4,4,2],[5,7,2],[3,3,3],[4,4,3],[4,5,3],[5,5,3],[5,7,3],[4,4,4]]) {
  const q=verify(k,m,d);
  if(q.fail||q.reads!==q.target) throw Error(JSON.stringify(q));
  console.log(q);
}
```

Observed: [{"k":3,"m":3,"d":2,"reads":12,"target":12,"count":12,"fail":null},{"k":4,"m":4,"d":2,"reads":24,"target":24,"count":24,"fail":null},{"k":5,"m":7,"d":2,"reads":62,"target":62,"count":62,"fail":null},{"k":3,"m":3,"d":3,"reads":18,"target":18,"count":153,"fail":null},{"k":4,"m":4,"d":3,"reads":36,"target":36,"count":630,"fail":null},{"k":4,"m":5,"d":3,"reads":48,"target":48,"count":1128,"fail":null},{"k":5,"m":5,"d":3,"reads":60,"target":60,"count":1770,"fail":null},{"k":5,"m":7,"d":3,"reads":93,"target":93,"count":4278,"fail":null},{"k":4,"m":4,"d":4,"reads":48,"target":48,"count":17296,"fail":null}].
