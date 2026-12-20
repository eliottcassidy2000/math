# A direct cyclic optimum for square mixed triangle banks

The minimum for all rectangular shores was already obtained by the paired insertions of [Littlewood](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md). On square shores of size n, there is a nonrecursive symmetric optimum for every 3≤d≤n. Label each shore by Z/n. For every same-shore pair {i,j}, read its triangle at the opposite-shore vertices
```
i+j, i+j+1, ..., i+j+d−1 (mod n).
```
This uses exactly d n(n−1) raw reads. For d≥4 it also gives a parallel first decoding stage, with no recursive insertion order, at every square size. This is a finite switching-code model, not a result about elliptic rank.

## Reflection cut lemma

For L consecutive centers c in Z/n, join x to c−x, ignoring loops. Every nontrivial cut has at least L−1 edges. Indeed if at most one reflection preserves the cut shore S, every other reflection contributes at least one edge. If two preserve S, their composition gives S a nontrivial translation period. Let the full subgroup of such periods have size h≥2. The preserving centers form a coset of that subgroup, spaced at least two apart. Every non-preserving center crosses in full cosets of size h. It therefore contributes at least h edges, and there are at least floor(L/2) such centers. Finally, distinct centers never give the same unordered edge.

## Distance and decoding

Let X(r,u) be the cross-edge sign difference between two tables, over F₂. Assume fewer than d measured signs differ, and call those differing raw reads bad. Compare the readings at adjacent roots r,r+1, at the same leaf pair {u,v}. The common leaf-edge term cancels. The resulting constraints on the difference row X(r,·)+X(r+1,·) are exactly the reflections with centers r−d+2,…,r. One bad raw row-type read spoils at most one reflection edge in a fixed seam graph. The column version is identical, using disjoint raw column-type reads.

For d≥4 one type has at most floor((d−1)/2)<d−2 bad reads. Every seam of that type is still connected by the lemma, so all the adjacent differences of that type are constant. This means X is a sum of one row vector and one column vector, hence zero after switching. Then every nonzero same-shore bit would change all d of its observations, so the two tables are switching equivalent.

At d=3, the same reasoning suffices when one type has no bad read. The remaining case is exactly one bad row read at some root r and one bad column read at some leaf u. All row seams not incident to r are clean and connected; all column seams not incident to u are likewise connected. Switching makes X zero everywhere except possibly (r,u): first normalize the n−1 mutually equivalent clean rows to zero, then use column differences on the n−1 columns away from u. If that single cross bit is nonzero, then at least two distinct leaf-pair colors {u,v} have a read at root r through it: take v=r−u−t for t=0,1,2, discarding the possible v=u. Each such pair would have a single changed reading from X; changing the same-shore bit complements all three readings for that color, and hence still leaves at least one discrepancy. That contradicts just one bad row read. This finishes the d=3 proof. The same-shore single-edge flip gives the matching distance upper bound.

For d≥4 with t wrong reports and f erasures, 2t+f<d, at least one type has weighted error budget <d−2. In that orientation, take d−2 edge-disjoint paths from a reference leaf (or root) in each seam graph. Their XORs, and a majority after discarding paths with lost edges, give the whole seam difference up to a constant. Each seam can be decoded independently. Integrate the seams in the gauge that nulls a reference row and column, then subtract X and take the d-read majority for each same-shore edge. If the low-error orientation is unknown, try both and verify the result against all reports, retaining a candidate satisfying 2(disagreements)+f<d. Distance guarantees uniqueness. Thus the recovered class does not rely on identifying which orientation was cleaner in advance.

The proof is a different use of the [named rook comparison graph](https://github.com/eliottcassidy2000/math/blob/6c5f6c9f3fc89846c3684928c788ec38832e1e1d/research/lagrange-bsd-mixed-rook-cycle-criterion-distance-two.md): translation periods of possible cuts, not only generic connectivity, control the seam. The d=2 case is not covered by this cyclic rule; [Cauchy's separate construction](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md) supplies the optimum there.

## Exhaustive small-cut check

```js

function mincut(n,L){
 let best=n*n;
 for(let mask=1;mask<(1<<n)-1;mask++){
  let z=0;
  for(let c=0;c<L;c++)for(let x=0;x<n;x++){
   const y=(c-x+n)%n;
   if((mask>>x&1)&&!(mask>>y&1))z++;
  }
  best=Math.min(best,z);
 }
 return best;
}
for(let n=3;n<=12;n++)for(let L=2;L<n;L++)
 if(mincut(n,L)<L-1)throw Error([n,L]);

```
