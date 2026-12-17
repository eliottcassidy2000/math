# All optimal cyclic Lucas banks are balanced binary tries

This classifies the equality cases of the [cyclic Lucas window repair](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md), not just its explicit complementary translations. Work on a carrier Z/N, N=2^m, at fixed depth d<N, with the same known cyclic unwrap and the same parity-support-only observer. Let I be the set bits of d and J the missing bits below m. The visible set S consists of subset sums of the bits in I. The required coverage is r=2e+f+1 for e arbitrary faulty jets and f erasures.

**A set of starts attains the counting bound rN/|S| exactly when its binary trie, read from the least significant bit, has equal occupied-leaf counts in the two child subtrees at every missing-bit level j∈J.** At the other levels there is no such constraint. Furthermore every exact r-cover splits into r disjoint clean tilings. Neither conclusion requires the layers to be translates of the complementary-bit set.

## Fourier proof

The convolution of the start indicator with S must be exactly r. The polynomial of S is ∏_(i∈I)(1+z^(2^i)). At a primitive root of order 2^(j+1), this product vanishes exactly when j∈I. Thus the start polynomial must vanish at a primitive root of order 2^(j+1) exactly for all missing levels j∈J (it may vanish at others as well). Reduce its exponents modulo 2^(j+1). Divisibility by the minimal polynomial z^(2^j)+1 says that the two coefficients at residues a and a+2^j agree for each a<2^j. Those are exactly the two trie counts. The zero-frequency condition is the bound on the number of starts, or equivalently the requested r. This uses actual cyclic convolution, not binary XOR on the indices.

For a subtree starting at bit j, let b_j be 2 to the number of missing bits at or above j. The occupied-leaf count of every balanced subtree is a multiple q b_j. At a missing level, both children have the same q, so give both the same q colors. At a set level, their quotas sum to q, so partition the colors across them. Repeat to the leaves. Each color then gives a balanced trie of root quota one, a clean tiling, and the partition of starts is disjoint.

## Exact counts and unavailable starts

Let F_j(z) count balanced subsets of a full subtree by its number of occupied leaves. At a leaf F_m=1+z. At a set bit F_j=F_(j+1)^2. At a missing bit, if F_(j+1)=Σ a_t z^t, then F_j=Σ a_t^2 z^(2t). At d=5 on N=8 this gives 1+8z²+18z⁴+8z⁶+z⁸: there are **eight** optimal one-error six-jet banks, not just the four obtained by choosing three from the original four disjoint translates.

If some starts cannot be used, put capacity zero or one at each leaf. At set bits add child capacities; at missing bits take their minimum. The root capacity is exactly the largest r attainable at the counting bound, and each integer quota from zero through capacity can be realized by descending this recursion. This is both an obstruction certificate and an O(N) construction, even on an irregular allowed set. In particular the least number of arbitrary start deletions that can destroy an exact r-cover is |S|−r+1. One deletion lowers capacity by at most one. To attain that drop, choose all deleted leaves with the same fixed pattern on the missing bits: at a missing split put all deletions in the specified child, and at a set split losses add. Any number up to |S| can be deleted on that pattern.

This is a statement about optimal support-only banks, not about feasibility with more jets, full signed-weight observers, or the fixed prime-2 wall. The low-bit trie is the overlap ledger; a missing bit copies the color quotas and a set bit splits them.

## Exhaustive N=8 replay

```js
for(let d=0;d<8;d++){
 const S=Array.from({length:8},(_,i)=>i).filter(i=>(i&d)===i);
 let exact=[];
 for(let B=0;B<256;B++){
  const counts=Array(8).fill(0);
  for(let t=0;t<8;t++)if(B>>t&1)for(const s of S)counts[(t+s)%8]++;
  if(counts.every(x=>x===counts[0]))exact.push([B,counts[0]]);
 }
 if(d===5&&[0,1,2,3,4].map(r=>exact.filter(x=>x[1]===r).length).join()!=="1,8,18,8,1")throw Error("counts");
 for(let A=0;A<256;A++){
  function capacity(j,a){
   if(j===3)return A>>a&1;
   const x=capacity(j+1,a),y=capacity(j+1,a+2**j);
   return d>>j&1?x+y:Math.min(x,y);
  }
  if(capacity(0,0)!==Math.max(...exact.filter(([B])=>(A&B)===B).map(([,r])=>r)))throw Error("availability");
 }
}
```
