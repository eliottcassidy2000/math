# Exact parity and one-lie costs on the 726,960 Gilbreath wall aliases

This uses the [25 independent-swap positions and their conflict graph](gilbreath-wheel-independent-gap-swaps-exact-wall-alias-family.md). Each possible block in that certified family is specified by an independent set of the conflict graph. A swap has two disjoint named gap addresses; one marked predicate on its first address reads its indicator. A pooled parity probe is an F2-linear form in these 25 indicators. An arbitrary Boolean probe need not be a linear form, and may require computation on many gaps; it is not the same as a raw-gap query.

## The difference family controls linear probes

For any finite conflict graph G, the set of differences (over F2) of incidence vectors of its independent sets is exactly the family of subsets S whose induced graph G[S] is bipartite. If S=A symmetric-difference B, the two colors are A minus B and B minus A. Conversely the two color classes of any bipartite G[S] are independent sets of G and have difference S. A fixed parity matrix distinguishes the legal blocks precisely when no nonzero kernel vector has bipartite support.

The actual conflict graph is a union of paths on 1,1,1,5,3,11,2,1 vertices. Below is a check from the original defect-derived adjacency, not an inference from its component sizes alone. So *every* binary vector is a difference of two legal blocks. It follows that noiseless fixed parity needs exactly 25 queries, even though there are fewer than 2^20 blocks. This obstruction is not limited to coordinate probes; it applies to every linear checksum bank.

With one adversarial wrong reply in a fixed parity bank, the minimum is **30**: the output must have weight at least three on every nonzero difference, so the matrix is the generator of a binary linear code of dimension 25 with minimum distance at least three. At length 29 the disjoint radius-one spheres would require 30·2^25 points, exceeding 2^29. At length 30 choose 30 distinct nonzero columns of F2^5 containing a basis, and use the kernel code; it has dimension 25, distance at least three, and a systematic encoding whose entries are parity probes.

## Nonlinear queries beat parity, including under one lie

The exact noiseless count with arbitrary Boolean queries is **20**, by enumeration and a binary index. One lie requires exactly **25**, even allowing adaptive arbitrary Boolean queries: for any fixed underlying block, the correct transcript and the transcripts obtained by putting the sole lie at each queried position are all distinct. Each must decode to that block. This remains true for adaptive trees padded to uniform depth. At depth 24 the required 25·726,960 transcripts exceed 2^24; at depth 25 a shortened binary Hamming code of length 25 and dimension 20 protects the binary index. To compute an index without enumerating the family, rank the independent sets of each path by whether its first bit is zero (recurse on one fewer vertex) or one (skip the next vertex). Combine the component ranks in mixed radix.

By contrast, with raw-gap queries and one error and no reread, decoding is impossible: the unedited block and a singleton swap differ at only two addresses. An adversary gives one of the two answers from each block at those addresses, regardless of query order. In order of model (raw, parity, arbitrary Boolean), the exact noiseless worst-case counts are 25,25,20, and the one-lie counts are impossible,30,25 (fixed parity only for the middle claim). These results apply to the certified synthetic wheel family, not to consecutive primes.

Append this test to the cited source replay, using its computed adjacency:

```js
const colors=Array(n).fill(-1),dir=[];
for(let i=0;i<n;i++)if(colors[i]<0){
 const queue=[i]; colors[i]=0; let twice=0;
 for(const u of queue){
  let degree=0;
  for(let v=0;v<n;v++)if((adj[u]>>v)&1){
   degree++;twice++;
   if(colors[v]<0){colors[v]=1-colors[u];queue.push(v);}
   else ck(colors[v]!==colors[u]);
  }
  ck(degree<=2);
 }
 ck(twice===2*(queue.length-1));dir.push(queue.length);
}
ck(dir.join()==="1,1,1,5,3,11,2,1");
ck(25*726960>2**24 && 726960<2**20 && 726960>2**19);
ck(30*2**25>2**29 && 31*2**25<2**30);
```
