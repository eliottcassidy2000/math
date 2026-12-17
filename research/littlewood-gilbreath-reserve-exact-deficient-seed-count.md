# Count exactly how many boundary choices defeat a Gilbreath reserve

The [moving-seam reserve](https://github.com/eliottcassidy2000/math/blob/91d182aedaa06d1eea2a77dd30a45a1fbdd398c6/research/fermat-gilbreath-period-compressed-amortized-inverse-reserve.md) and [dyadic cost decoder](https://github.com/eliottcassidy2000/math/blob/194e2e22713bef24f6593bbc798cf2308ba92bc88/research/gilbreath-pascal-reserve-dyadic-cost-decoder.md) minimize over compatible inverse-Pascal words. The same folding structure counts **every deficient boundary seed**, not just the worst one. This works for an arbitrary marked interval and any horizon; it is not the free random-input law or an assumption about actual boundary bits on primes.

Fix the old tail interval and order k with interval length L>k. Pick a zero-seed particular inverse; every other inverse differs by one periodic homogeneous word of period Q, the least power of two at least k. In lane i put weights a_i and b_i equal to the numbers of ones and zeros in the particular inverse. Initialize the cost polynomials as pair (F_i,G_i)=(z^(a_i),z^(b_i)), for homogeneous bit 0 or 1. The generalized cost can be any nonnegative integer and can reflect preexisting individual weights. When the current period has length 2p, merge its lane pairs i,i+p as follows:

- If k<p, homogeneous halves agree. Replace the pairs by (F_i F_(i+p), G_i G_(i+p)) and recurse at length p, same k.
- If k≥p, the XOR of the halves belongs to the smaller order-(k−p) code, and the choice of which member appears first is free in each pair. Replace by (F_i F_(i+p)+G_i G_(i+p), F_i G_(i+p)+G_i F_(i+p)) and recurse at length p, order k−p.

At the all-zero code, multiply the F entries; at the unrestricted code, multiply the F+G entries. These product/sum steps count disjoint choices and their complete additive cost. The final evaluation at z=1 is exactly 2^k. The coefficient of z^j counts inverse seeds with j ones, and the lowest nonzero degree is the old exact reserve. If only the number below H−1 is needed, do all arithmetic modulo z^(H−1). Nonnegative exponents make such truncation exact. This uses O(Q·H²) elementary coefficient operations with naive truncated multiplication, plus creating and aggregating the particular inverse; integers can be large. Replacing polynomial pairs by (minimum degree, multiplicity at that degree) gives a lighter exact optimizer-count version. It also admits the one-lane online update: changing one lane changes just one pair per fold, and a scalar product tree at a terminal code avoids rescanning unrelated lanes.

## Actual-prime scaffold, hypothetical boundary seeds

At 99,991 the genuine right edge has a binary suffix of length 9,582 (starting at depth 8) and maximum half-driver 8. The exact [periodic reserve decoders](https://github.com/eliottcassidy2000/math/blob/81f03f10fd6a53d642e0257758a54ad60e9fc043/research/littlewood-gilbreath-inverse-reserve-periodic-code-two-sided-decoder.md) certify 71 appends at full-gap cap 80. The last cut is offset 9,420. All 71 genuine gaps to 100,853 were at most 34. A one-lane streaming scan with the [factorized particular inverse](https://github.com/eliottcassidy2000/math/blob/194e2e22713bef24f6593bbc798cf2308ba92bc35/research/gilbreath-pascal-reserve-dyadic-cost-decoder.md) uses just 9,653 marked-site reads across the whole certificate and failed next attempt: successive cuts share at most their endpoint, and each site changes one pair per level.

For the **next attempted append** the original marked suffix still has 162 sites, the order is 71, and certifying an incoming half-gap up to 40 requires at least 39 ones. The truncated polynomial gives
```
minimum = 33
number of seeds with fewer than 39 ones = 694165504
total number of allowed seeds = 2^71 = 2361183241434822606848
```
Thus the worst-case certificate fails even though fewer than 3 in 10 trillion affine seeds spoil it. This ratio is a count in a binary relaxation, **not** a probability of failure on future primes. For comparison at full-gap cap 256 the decoder stops after just 31 appends; only 109 marked sites remain, so every possible seed fails the next target of 127. The two failures are different: one has a rare unfavorable phase, the other lacks enough sites regardless of phase. Neither justifies extending the wall certificate without a prime-specific input.

<details><summary>Replay: truncated seed enumerator</summary>

```js
function truncatedReserve(b,A,k,H){
 const L=b.length-A;let Q=1;while(Q<k)Q*=2;const a=new Int32Array(Q),c=new Int32Array(Q),z=new Uint8Array(L),sub=[];
 for(let t=k;t;t=(t-1)&k)sub.push(t);
 for(let i=0;i<L;i++){if(i>=k){let x=b[A+i];for(const t of sub)x^=z[i-t];z[i]=x;}a[i%Q]+=z[i];c[i%Q]+=1-z[i];}
 const K=H-1;
 function mono(d){let w=new Array(K).fill(0n);if(d<K)w[d]=1n;return w;}
 function add(a,b){return a.map((x,j)=>x+b[j]);}
 function mul(a,b){const c=new Array(K).fill(0n);for(let i=0;i<K;i++)if(a[i])for(let j=0;j<K-i;j++)if(b[j])c[i+j]+=a[i]*b[j];return c;}
 let row=[...a].map((x,i)=>[mono(x),mono(c[i])]),d=k;
 while(d!==0&&d!==row.length){const h=row.length>>1;
 row=Array.from({length:h},(_,i)=>{const [u,v]=row[i],[w,x]=row[i+h];return d<h?[mul(u,w),mul(v,x)]:[add(mul(u,w),mul(v,x)),add(mul(u,x),mul(v,w))]});
 if(d>=h)d-=h;}
 let prod=mono(0);for(const [u,v] of row)prod=mul(prod,d===0?u:add(u,v));return {bad:prod.reduce((a,x)=>a+x,0n).toString(),total:(1n<<BigInt(k)).toString(),least:prod.findIndex(x=>x>0),hist:prod.map(String),L};
}
```
Use primeTail from the previous [replay](https://github.com/eliottcassidy2000/math/blob/81f03f10fd6a53d642e0257758a54ad60e9fc043/research/littlewood-gilbreath-inverse-reserve-periodic-code-two-sided-decoder.md) to get the binary suffix at 99,991. Then call truncatedReserve(tail,9420,71,40) and truncatedReserve(tail,9473,31,128) for the two checkpoints. The 71-step cut scan uses the same greedy criterion as the cited amortized decoder.

</details>
