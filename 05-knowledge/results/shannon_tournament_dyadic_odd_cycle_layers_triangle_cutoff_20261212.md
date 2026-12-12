# Carry-free odd-cycle layers and the exact triangle cutoff

The [first structural bit](https://github.com/eliottcassidy2000/math/commit/df4f11bbfd1d1dfaaeb66a068332f9bd35189277) of an equal dyadic path-block read counts single odd cycles. Here is the general packing rule behind it.

Put \(b=2^r\) and take \(m\) blocks. For a fixed collection \(K\) of pairwise vertex-disjoint directed odd cycles, let \(M(K)\) count the **unordered** partitions into \(m\) blocks of size \(b\) that keep each cycle within one block. The [exact Grinberg–Stanley Hamilton-path expansion](https://arxiv.org/abs/2307.05569) gives
\[
 F_T(b^m)/m!=\sum_K 2^{|K|} M(K).
\]
Within layer \(|K|=k\), after subtracting lower layers, the bit attached to \(2^k\) is determined by \(M(K)\bmod 2\); higher layers vanish. This is not a claim that the raw \(k\)-th bit is independent of carries from the lower layers.

**All-layer criterion.** Partition the cycles of \(K\) into nonempty groups to be placed in occupied blocks. Reject more than \(m\) groups and any group longer than \(b\). The completion count of a grouping is odd exactly when the *deficits* (block size \(b\) minus total length in each group) have pairwise disjoint binary supports. Thus \(M(K)\bmod2\) is the parity of those groupings.

First fix a grouping of \(t\) occupied blocks. Those blocks are distinguished by their assigned cycles. The free vertices can be apportioned among these deficits and the \(m-t\) empty blocks. The empty blocks themselves have an odd unlabelled partition count because \(b\) is a power of two. Their total capacity \((m-t)b\) has no digits in the low \(r\) places where all the deficits lie. The parity of the remaining multinomial is therefore the no-carry condition on the deficits. Sum over groupings.

Examples: two odd cycles on separate blocks have odd deficits in both, and so never contribute. They contribute in one block just when their total length fits. Three triangles when \(b=8\) cannot fit a single block; for \(m\ge2\) they nevertheless contribute, through a pair plus a singleton with deficits 2 and 5. There are three such groupings.

## Exact threshold for any number of triangles

If all \(k\) cycles are triangles and \(m\ge2\), then \(M(K)\) is odd **exactly when \(0\le k<b/2\)**. For \(m=1\) it is odd exactly when \(3k\le b\). This gives a sharp support rule for the purely triangular contribution at every order.

Indeed, let \(j_i>0\) count triangles in occupied block \(i\). The deficits \(b-3j_i\) are positive, so any surviving grouping uses pairwise distinct group sizes. The number of ways to group \(k\) labeled cycles with these sizes is a multinomial, odd only if the \(j_i\) have pairwise disjoint binary supports. Since \(j_i\le b/3\), all their supports lie strictly below the \(b/2\) bit. Hence \(k<b/2\), and since the deficits sum to less than \(b\), the number of occupied blocks is at most two.

Suppose first that \(0<k<b/2\). The one-block contribution is \(1\) if \(3k\le b\) and \(0\) otherwise. For two blocks put \(R=2b-3k\). Before excluding empty or duplicated orientations, the count of allocations of \(k\) marked triples and \(R\) singleton labels to a designated size-\(b\) block is
\[
 S=[x^b](1+x^3)^k(1+x)^R
   =\sum_{i=0}^k\binom{k}{i}(-3)^i
          \binom{2(b-i)}{b-i}.
\]
The second equality uses \(1+x^3=(1+x)^3-3x(1+x)\). A positive central binomial is \(2\bmod4\) just when its half-index is a power of two. Here \(b-i\in(b/2,b]\), so only \(i=0\) contributes and \(S\equiv2\bmod4\). Removing allocations with zero triangles in one block subtracts \(2\binom Rb\), and \(\binom Rb\) is odd exactly when \(3k\le b\). Divide by two for exchanging the designated blocks, then multiply by the number of ways to select the \(R\) used singleton labels and partition the rest. If \(3k\le b\), the divided count is already even so this extra factor is immaterial. If \(3k>b\), then \(R<b\), so the selection binomial is odd by the dyadic split; the remaining equal-block partition count is odd as before. This makes the two-block parity \(1-\mathbf1_{3k\le b}\). When the two occupied blocks have equal numbers of triangles, their contribution is even, also directly from their positive equal deficits. So the total parity is always one. The empty collection has the odd dyadic partition count.

The replay counts the terms in the carry-free grouping criterion for 8,224 parameters through \(b=1024\).

```js

const rows=(b,k,m,l=3)=>{
 let v=0;
 function dfs(j,used,holes,n){
  if(used===k){v^=1;return;}
  if(n>=m)return;
  for(;l*j<=b;j++)if((k&j)===j&&!(used&j)&&!(holes&(b-l*j)))dfs(j+1,used|j,holes|(b-l*j),n+1);
 }
 dfs(1,0,0,0);return v;
};
let tests=0;
for(let h=1;h<=10;h++){
 const b=2**h;
 for(let k=0;k<=b;k++)for(const m of [1,2,3,5]){
  const exp=m===1?3*k<=b:k<b/2;
  if(rows(b,k,m)!==+exp)throw Error([b,k,m]);tests++;
 }
}
console.log(tests);
```
