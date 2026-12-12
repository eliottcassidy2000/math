# Fibonacci fibers after erasing the diagonal of a staircase contraction

**Proved.** Keep the outer rows and columns indexed. For the [strict staircase experiment](https://github.com/eliottcassidy2000/math/blob/3748db87458c6cae5128798247e4ad9e3b6e8b03/05-knowledge/results/strict_staircase_tiling_seam_factorial_catalan_20261212.md), put C=UPU. Forget only the diagonal of C. For every m≥1 the largest fiber of seam permutations producing one off-diagonal read has exactly F_m elements, where F_1=F_2=1. Every fiber has a local matching decoder. This is separate from forgetting the outer labels and from Boolean thresholding.

Use one-based indices. Differences of two C with the same off-diagonal are supported at positions (i,i), 2≤i≤m−1; both extreme diagonal positions are always zero. The mixed difference formula in the preceding note sends such a diagonal difference d_i to the rectangle on rows i,i+1 and columns i−1,i, with corner signs +,−,−,+ (top-left negative under the formula, equivalently reverse all four signs). The permutation margins show that no extra differences occur on the missing first row or last column. Thus the off-diagonal read determines all P entries *outside* the tridiagonal band on row set 2,…,m and column set 1,…,m−1, where row a has band index a−1.

Conversely, any two permutations agreeing off that band have difference in the integer span of these adjacent rectangles. Indeed in tridiagonal coordinates, summing the first k rows and subtracting the sum of the first k columns shows that entries (k,k+1) and (k+1,k) are equal. The zero margins then determine all diagonal entries, yielding exactly the stated span. Applying U on both sides maps each rectangle to a single diagonal entry, as also follows from the mixed difference inverse. Hence the off-band pattern and the indexed off-diagonal read give precisely the same partition of permutations.

For any attainable read, fix the known occupied entries outside the band and remove their rows and columns. The fiber is exactly the perfect matchings of the remaining tridiagonal bipartite subgraph. Scan the least remaining row index r and least remaining column index c. If r<c, the row has no possible partner except c, and this requires c=r+1; if r>c, the transpose rule holds. If r=c=x, either match row x to column x or use the forced cross pair (x,x+1),(x+1,x); no other neighbors are possible for the two smallest indices. Illegal branches contribute zero. This is an exact count and reconstruction recurrence. On k remaining rows it gives at most F_(k+1) by induction (including k=0 with one empty matching). Since k≤m−1 the desired ceiling is F_m.

Sharpness: set P_(1,m)=1 and allow any tridiagonal permutation of the m−1 remaining sites. The scan now never forces a mismatch and lists the disjoint adjacent swaps in bijection with matchings of a path, or equivalently monomer/dimer words. The dimer starting positions give binary words of length m−2 with no adjacent ones: precisely the same local syntax as a guarded Zeckendorf address. This identification explains the Fibonacci count rather than merely matching numbers. It permits unranking and recovery given a fiber index; it does not reconstruct which seam was chosen from the erased read alone. A fixed-length tag of ceil(log₂ F_m) bits is necessary in the worst case and sufficient using the fiber decoder.

## Exact replay

Node-compatible JS. All 46,233 permutations through m=8; checks both directions of the partition equality using only the raw table and off-band positions, and all sharp maxima.

```js
function* perms(a,k=0){if(k===a.length){yield a.slice();return}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];yield* perms(a,k+1);[a[i],a[k]]=[a[k],a[i]];}}

const F=[0,1];for(let i=2;i<=12;i++)F[i]=F[i-1]+F[i-2];
let total=0;
for(let n=1;n<=8;n++){
const I=Array.from({length:n},(_,i)=>i), fwd=new Map(), rev=new Map();
for(const p of perms(I.slice())){
 const c=I.flatMap(i=>I.filter(j=>i!==j).map(j=>p.slice(i+1).filter(b=>b<j).length)).join(",");
 const out=p.map((b,a)=>a>0&&b<n-1&&Math.abs(a-1-b)<=1?"*":b).join(",");
 if(fwd.has(c)&&fwd.get(c)!==out) throw Error("forward");
 fwd.set(c,out);
 const prev=rev.get(out); if(prev&&prev[0]!==c)throw Error("reverse");
 rev.set(out,[c,(prev?.[1]||0)+1]);total++;
}
const max=Math.max(...Array.from(rev.values(),x=>x[1]));
if(max!==F[n])throw Error("Fibonacci");
console.log(n,fwd.size,max);
}
console.log(total);

```
