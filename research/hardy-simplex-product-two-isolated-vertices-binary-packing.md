# Two isolated vertices turn simplex-product repair into an exact binary packing problem

Extend the [one-cut affine repair dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/1cafd523aedc1e1794d3f0202854dd8ea3fe7098/abstract-concepts/affine-simplex-product-repair-parity-law.md). Start from the integral simplex product with m and n vertices, m≥2 and **n>2m**. Keep all mn old columns, and add t affine columns with first coordinate one. Ask to survive any 2m deleted columns, i.e. raise the prime-field margin to 2m+1.

**Exact equivalence.** Such a bank exists iff there are n distinct t-bit words, each of weight at least m+1, whose xor is the all-ones word. Equivalently, select n distinct zero sets of size at most t−m−1, with xor empty for odd n and the full t-set for even n. This is not only a lower bound over F2: every feasible set gives an integral affine repair with a determinant-±1 basis after any permitted deletion.

## Why the parity packing is sufficient

In barycentric incidence coordinates, old columns are the edges of K_(m,n). Removing ≤2m of them leaves all m left vertices connected to each other. If a cut separates left vertices, every right vertex costs at least one removed crossing edge, so the cut costs ≥n. The only other components are isolated right vertices, each costing m old columns. Thus we need only repair zero, one, or two isolated vertices.

To get the binary conditions from an arbitrary integral repair, isolate one right vertex: the other m deletions can remove any m of its available repairs, so its coordinate row must have at least m+1 ones mod 2. Isolate two: all 2m deletions are old edges, and the two corresponding binary rows must be independent, requiring distinct nonzero rows. Each repair has right barycentric coordinates summing to 1; thus the column weight is odd.

Conversely take such binary rows. In each repair column, replace the ones by signs ±1 so their sum is 1 (possible at odd weight); retain zeros. Use any fixed barycentric vertex on the left. For one isolated vertex at least one unit survives. For two isolated vertices, choose a column in the symmetric difference of the two supports and one where the other row is active. Their 2-by-2 determinant is ±1, regardless of the chosen signs. A tree on the nonisolated component plus the one or two chosen repair columns extends to a unimodular basis, since the quotient coordinates are exactly the isolated vertices. This establishes the claim over the integers, not just modulo 2.

The range just below this transition is simpler. For margin m+r, if 1≤r≤m and m+r−1<n, at most one right vertex can be isolated and the minimum is r additions when n is odd and r+1 when n is even. In the latter case give each column one zero at a distinct vertex and signs with sum 1 at all other vertices. At margin 2m+1 distinct row addresses become mandatory, rather than just having enough active checks.

## Exact small packing and a parity hole

For m=3, **six** repairs work at n=7,8,...,19 and again at **21**, but seven are needed for 20 and 22 through 55. The hole at 20 has a direct explanation. Six columns allow the 22 zero sets of sizes 0,1,2. The xor of all 22 is zero. At n=20 one needs the all-ones xor, but the two excluded sets cover at most four of the six positions. At n=21 discard only the empty set and the xor is zero as needed. No t≤5 works for n≥7: at t=5 only six masks are available, and the count decreases for smaller t. For K_(3,7), the zero masks (bit positions start at zero) are 9,8,5,4,3,2,1. They yield a rank-nine bank of 27 columns at margin seven; the optimum is for repairs of this fixed product, not for arbitrary rank-nine banks.

The short exact replay includes m=2 through 6; for any parameters, a count-and-xor subset recursion replaces a scan over signed lattice points. There is no odd-prime cutoff to verify. The calculation stops before three isolated components, where binary row independence alone no longer automatically yields a unit integral minor. It is local lattice generation, not an estimate of height, cross-prime transport, or prime-weighted cancellation.

```js
const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
function xorCounts(t,m,witnessN=0){
 const D=1<<t,U=D-1,w=t-m-1,C=[];
 for(let x=0;x<D;x++)if(pc(x)<=w)C.push(x);
 let a=Array(D).fill(0n);a[0]=1n;const log=[a];
 for(const x of C){const b=a.slice();for(let y=0;y<D;y++)b[y^x]|=a[y]<<1n;a=b;if(witnessN)log.push(a);}
 const ok=n=>!!(a[n%2?0:U]>>BigInt(n)&1n);
 let W=null;
 if(witnessN&&ok(witnessN)){let k=witnessN,y=k%2?0:U;W=[];for(let i=C.length;i>0;i--){
   if(log[i-1][y]>>BigInt(k)&1n)continue;
   W.push(C[i-1]);y^=C[i-1];k--;
  }if(k||y)throw Error("bad backtrack");
 }
 return {ok,W,C};
}
for(const [m,t,good] of [
 [2,5,[[5,13],[16,16]]],
 [3,6,[[7,19],[21,21]]],
 [4,7,[[9,26],[28,28]]],
 [5,8,[[11,33],[37,37]]],
 [6,9,[[13,42],[46,46]]]
]){
 const small=xorCounts(t-1,m), curr=xorCounts(t,m), next=xorCounts(t+1,m);
 for(let n=2*m+1;n<=55;n++){
   if(small.ok(n)||curr.ok(n)!==good.some(([a,b])=>n>=a&&n<=b))throw Error([m,n]);
   if(m>=3&&!curr.ok(n)&&!next.ok(n))throw Error([m,n,"next"]);
 }
}
const W=xorCounts(6,3,7).W;
if(String(W)!=="9,8,5,4,3,2,1")throw Error("witness");

```
