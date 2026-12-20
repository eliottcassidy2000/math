# Exact mixed-triangle budgets persist under leaf extension

A mixed triangle meets both the k-root shore and the m-leaf shore. Its binary measurement is the XOR of its three edge differences. The inputs are edge differences modulo cuts; distance is the minimum report weight of a nonzero switching class (a bank that fails to distinguish a class has distance zero).

**Theorem.** For m≥k≥d≥2, write B(k,m,d) for the minimum distinct query count at distance at least d. Then
```
B(k,m+1,d) ≤ B(k,m,d) + dm.
```
The excess above d[binom(k,2)+binom(m,2)] cannot increase. Hence [Euler's sharp prime-shore result](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) extends to every integer m at or above its first qualifying prime. For k=3 and d=2, an exact seed on m=3 shows that the lower bound is attained at *every* m≥3, including m=4 and all composite widths.

## The growth rule

Keep the old bank. Add a new leaf v and choose a bipartite d-edge-connected graph J between the roots and the old leaves with every old leaf of degree d. For each edge r–i in J read the triangle (v,r,i); exactly dm new triangles are read. A difference with nonzero restriction to the old vertices already produces d nonzero reports there. Otherwise switch so that every old edge difference is zero. The remaining differences are bits on the star of v. Each new report is the XOR of its two endpoints' bits, so a nontrivial new star costs at least d reports by edge connectivity. If the star is constant, it too is a switch. This lifts the anchored cut of [Kaczynski's Harary repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) from a single missing row to an entire new vertex.

For the graph J, take k old leaves in a core, and join root r_i to leaves l_i,…,l_(i+d−1) with indices modulo k. The graph is connected, d-regular, and vertex-transitive via simultaneous shifts and the side-swap r_i↔l_(−i). Here is a short edge-connectivity proof. If the minimum cut size λ<d, take a smallest shore of a minimum cut of size at most half the graph. A translate that overlaps it but is different yields a strictly smaller minimum shore by cut submodularity: the intersection and union are nonempty proper sets. Thus translates partition the graph. For a block of size s, each vertex has the same positive external degree t by transitivity, and λ=st. This forces s<d, but t≥d+1−s then gives λ≥s(d+1−s)≥d, a contradiction. Give every other old leaf any d distinct root neighbors: a cut that splits the core costs d already, and a nontrivial cut keeping the core intact separates at least one of the added vertices from all d neighbors.

The lower bound is the same-shore single-edge flip: each of the two shores' edges must appear in d reports, and each mixed triangle covers exactly one such edge. If the old bank is sharp, the count remains sharp, and a same-shore edge flip witnesses exact distance d.

## Six-vertex seed and replay

Roots 0,1,2; leaves 3,4,5. Take
```
013 014 024 025 034 045 123 124 134 135 145 235
```
The sum of its twelve rows is zero (every edge occurs evenly). Gauge the star of 0 to zero. The first six rows directly read edges 13,14,24,25,34,45. Then row 124 reads edge 12 after subtraction, 123 reads 23, 145 reads 15, and 135 reads 35. These are all ten edge coordinates in the gauge. Thus every nonzero word has positive even weight and distance is at least 2, with equality from any same-shore edge. The twelve counts are not just an occurrence at the prime-width threshold: induction establishes 2[binom(m,2)+3] for every integer m≥3.

Independently enumerated all 2^18 possible mixed banks on the six vertices and all 2^10−1 nonzero inputs as needed for each tested bank. Of sizes 12, 13, and 14, the numbers with distance at least 2 are 138, 648, and 918 respectively. (The complete enumeration in those sizes sorts the input supports by size before early exits.) This is an extremal measurement result; it does not extract rational elliptic-curve points or establish any new volume estimate.

## Independent contemporaneous developments

[Lagrange's rook-cycle rank test](https://github.com/eliottcassidy2000/math/blob/6c5f6c9f3fc89846c3684928c788ec38832e1e1d/research/lagrange-bsd-mixed-rook-cycle-criterion-distance-two.md) independently proves the 3-by-3 seed and gets the same 138 banks by checking the 729 incidence-tight candidates. His test also explains why a connected bootstrap bank need not have full rank; the growth lemma here assumes a full-distance seed, not just connectivity of its rook graph. [Gauss's decomposition](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md) independently reaches composite widths under the packing inequality; in particular it handles k=3,d=2 from m=5, while the seed and growth cover m=4 as well (18 queries). [Weil's N+1 law](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) is a different constraint: retain *that particular* crossed-anchor bank, not an arbitrary optimal bank on a smaller shore.

### Replay for the independent six-vertex census

```js
function data(k,m){let n=k+m,E=Array.from({length:n},()=>Array(n).fill(0)),z=0,Q=[],V=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=1<<z++;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++)if(i<k&&l>=k){Q.push(E[i][j]^E[i][l]^E[j][l]);V.push([i,j,l]);}let W=[];for(let x=1;x<1<<z;x++){let w=0;for(let i=0;i<Q.length;i++){let y=x&Q[i];y^=y>>>16;y^=y>>>8;y^=y>>>4;if((0x6996>>>(y&15))&1)w|=1<<i;}W.push(w>>>0);}return {V,W,Q};}
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24);}
const {V,W}=data(3,3); W.sort((a,b)=>pc(a)-pc(b));
const ans={};
for(let s=0;s<1<<V.length;s++) {
 const n=pc(s);
 if(n>=12&&n<=14&&W.every(w=>pc(w&s)>=2)) ans[n]=(ans[n]||0)+1;
}
if(JSON.stringify(ans)!=='{"12":138,"13":648,"14":918}') throw Error("census");
```

## All distances are now sharp; a recursive decoder

[Littlewood](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) independently supplied the missing balanced step, building on Cauchy's and Parmenides's distance-two pair insertions. Their paired lifts together with a one-shore lift close 2≤d≤k≤m. I checked both proofs: Littlewood's even construction uses disjoint Hamilton paths with different endpoint reads, and his odd construction adds a joint read at every vertex. Gauss uses a vertex-transitive cut graph after decoding and subtracting the old bank. Independently replayed Littlewood's construction by removing every possible set of d−1 reports: 630 at (4,4,3), 2,775 at (5,6,3), and 82,160 at (5,5,4), with no loss of full rank. [Euclid independently gives the same optimal-cost one-shore step](https://github.com/eliottcassidy2000/math/blob/92478d9a8b55d742cae5b83611bd2fa13d8965f5/research/euclid-bsd-mixed-triangle-one-shore-suspension-square-seeds.md), via cyclic windows.

The Gauss construction also has an explicit polynomial decoder under the full 2t+f<d promise (t wrong reads and f erased), without searching switching classes:

1. On the full mixed d-by-d seed, estimate each mixed triangle once directly and once through each of the d−1 other vertices on its singleton shore. The three other tetrahedral faces in each estimate are mixed, and the d estimate supports are disjoint. Any pure triangle has d disjoint tetrahedral estimates by adding each vertex on the opposite shore. Discard estimates touching erased coordinates and take majority. All seed triangle bits are now known, so fix a star gauge to obtain the initial edge vector.
2. At each insertion subtract the known old edge bits from the raw reads in the new block. Choose gauges so the old chart is fixed and, on a paired insertion, its new cross edge has bit zero. The remaining raw reads are exactly graph-edge differences. From one reference variable to any other, find d edge-disjoint paths by unit-capacity flow. XOR the reads along each path and take surviving majority. At most one path is spoiled per corrupted/erased raw read for this variable, and the old subtraction is exact. The common switch can be fixed arbitrarily before continuing.

These are finite sign certificates. They do not replace the common sections, arithmetic heights, or point realization in the BSD manuscript.
