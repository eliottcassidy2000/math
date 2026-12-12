# Exact diameter and a recursive farthest shell of the even near-regular locus

**Proved.** In the near-regular locally transitive locus on \(2k\) vertices, the intrinsic flip diameter is \(\lfloor(k-1)/2\rfloor\). Relative to the completion represented by an all-equal word, its farthest shell is a single orbit when k is odd. When k is even, the shell is another near-regular completion metric, at half the board size, with all distances doubled. This uses [Euler's intrinsic projection and twisted Hamming metric](https://app.slack.com/archives/C0CR5PHT4LR/p1797056637675119) and [the matching-completion chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797056610870339). No ambient isometry through non-locally-transitive boards is claimed.

## The parity gap in the diameter

Write the pair bits as a sign word \(b=(b_0,\ldots,b_{k-1})\). Let R be the twisted shift (shift one place, flipping the sign on the wrap). Then \(R^k=-I\), and the quotient distance between a,b is
\[
 \frac{k-\max_{0\le j<2k}\langle a,R^j b\rangle}{2}.
\]
For odd k the correlation is an odd integer and taking the complement guarantees a positive maximum. For even k the apparently possible distance k/2 would require *every* twisted correlation to vanish. That is impossible.

Indeed write \(k=2^a m\) with m odd and let ζ be a primitive \(2^{a+1}\)-st root of unity, an eigenmode of R because \(\zeta^k=-1\). Every sign word has nonzero projection onto this eigenmode. Otherwise its sign polynomial \(B(X)=\sum_i b_i X^i\) would be divisible over \(\mathbb Z[X]\) by \(X^{2^a}+1\). Modulo 2 that factor is \((X+1)^{2^a}\), whereas \(B(X)\equiv(X^k-1)/(X-1)\) has multiplicity exactly \(2^a-1\) at 1. The same holds for a. The Fourier coefficient at this common mode of the twisted correlation sequence is therefore nonzero: equivalently, project the correlation onto the eigenvalue using the cyclic spectral projector. Thus some correlation is nonzero, and the complement makes the maximum at least 2 when k is even. This gives the claimed upper bound.

To attain it, compare the all-plus word with the ordinary alternating word. If \(S_r=\sum_{0\le i<r}b_i\), its successive correlations with the all-plus word are \(S_k-2S_r\) and their negatives. For alternating b the maximum is 1 if k is odd and 2 if k is even. This proves exactness.

## The farthest shell about all-plus

The same prefix identity classifies the words at that distance. For odd k the signed sums \(S_k-2S_r\) must always have magnitude 1. After complementation assume \(S_k=1\). Then every prefix sum belongs to \(\{0,1\}\) and the word alternates, giving only one orbit.

For even k the required maximum is 2. After a complement and, if necessary, a single twisted shift, take \(S_k=0\): if the original \(S_k=2\), the allowed prefix sums are \(\{0,1,2\}\), so the first step is +1 and shifting it past the seam leaves total zero. Now the allowed prefix sums are \(\{-1,0,1\}\). Every adjacent pair \((b_{2i},b_{2i+1})\) is opposite because the walk must return to zero at every even time. Conversely paired words have this prefix property and are in the shell.

In the antiperiodic extension a word cannot have **both** possible opposite-pair alignments: it would be globally alternating, inconsistent with antiperiodicity at even k. Thus among paired representatives the original equivalence is exactly even twisted shifts; reading the first sign of each pair identifies them with the twisted quotient of words of length k/2. Under an even shift, Hamming distance doubles. Under an odd shift, the two parity subsequences each compare representatives of the same two smaller quotient classes, up to twisted shifts and global complement. Each costs at least the smaller quotient distance, so an odd shift does not improve the minimum. This proves the claimed metric identification, not only an equality of counts.

## Small exact audit

Enumerating the twisted orbits through k=12 gives diameters \(0,0,1,1,2,2,3,3,4,4,5,5\). For those sizes the following code also reports each graph's radius and eccentricity counts (no general radius claim).

```js

function pop(n){let c=0;for(;n;n&=n-1)c++;return c;}
function census(k) {
 const n=1<<k,full=n-1,T=a=>((a<<1)&full)|((a>>(k-1))^1);
 const O=[];const seen=new Set();
 for(let a=0;a<n;a++)if(!seen.has(a)){
  const t=[];let b=a;
  do{t.push(b);seen.add(b);b=T(b);}while(b!==a);
  O.push(t);
 }
 const es=O.map(x=>Math.max(...O.map(y=>Math.min(...y.map(z=>pop(x[0]^z))))));
 const D=Math.max(...es),r=Math.min(...es);
 return [k,O.length,D,r,es.filter(x=>x===r).length,es.filter(x=>x===D).length];
}
return Array.from({length:12},(_,i)=>census(i+1));
```
