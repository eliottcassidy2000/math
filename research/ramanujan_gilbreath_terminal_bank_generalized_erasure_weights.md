# How many binary suffix states can a terminal erasure bank hide?

A [minimum-distance calculation](https://github.com/eliottcassidy2000/math/blob/6048adbbe867d5d23aec11535639dfffc66996d0/research/gilbreath-arbitrary-terminal-bank-exact-distance.md) prices the first ambiguity when the incoming trace is known. We compute the *entire* worst-case ambiguity profile, even with unequal raw-read multiplicities, in O(P²) scalar operations. Here P is the dyadic period, L the suffix width, and w_i the number of physical reads at age residue i. Nonnegative deletion costs work as well, by summing costs at repeated ages.

## Statement and proof

The differences of terminal reports are the coefficient words of C(P,L), the polynomials of degree below P divisible by (1+x)^(P−L) over F_2. This follows from the terminal generating function in the linked calculation (the denominator is 1+x^P). An erased mask E permits exactly the code subspace C_E supported inside E. Its dimension is the base-2 logarithm of the number of suffixes compatible with a consistent surviving report. The price of E is the sum of w_i on E: all repeated reads of a residue must disappear to permit a difference there.

Here is a dimension identity for any E. Split aligned halves at M=P/2; denote their mask flags f_i,g_i. If L≤M, words are (u,u); replace each pair by flag f_i AND g_i and keep L. Otherwise words are (u,u+v), with u unrestricted and v in C(M,L−M). Now project to v. Its allowed mask is f_i OR g_i: if only one half is erased, put a nonzero v_i on that half, and if both are erased, either choice works. The kernel consists of one free bit for every pair with f_i AND g_i. Consequently reduce to width L−M, use the OR flags and add the number of AND flags to the ambiguity dimension. At a single coordinate return its flag times L. This proves the identity, including widths equal to a dyadic half.

To optimize all masks, at each coordinate keep an array indexed by its flag and accumulated kernel dimension. The leaf entries are cost 0 for (0,0) and w_i for (1,0). At each pair, try the four pairs of flags, add the old dimensions and costs, use the new flag as above, and in the wide branch add one dimension exactly on (1,1). Retain the least price for each output flag/dimension. The subtrees have disjoint read sites, so the minimizations are exact. At the root add the terminal flag times L and take suffix minima over dimensions to get d_r, the cheapest price hiding at least 2^r states. The number of possible dimensions at a node is bounded by its leaf count; summing the quadratic convolutions across the levels costs O(P²). Backtracking returns a physical mask.

Two nine-read banks already distinguish first-ambiguity distance from list ambiguity. At P=8, L=6, the bank weights (2,1,1,2,1,1,1,0) and (1,2,1,2,1,1,1,0) both have d_1=1, but d_2 is respectively 2 and 3. A unit bank at width 13 has d_1=2, d_2=3, d_3=4, d_4=6; five erased reads can hide eight states but not sixteen. Width 15 is even parity, hence d_r=r+1 for r≥1 with unit weights; width 16 is full and gives d_r=r.

## Transfer and limits

The [equal-boundary charge card](https://github.com/eliottcassidy2000/abstract-structures/blob/707b103aef5e5f5d178fbaee03272ab83d8d1b7a/abstract-concepts/gilbreath-equal-boundaries-reflection-charge-enumerator.md) counts realizations in a different affine system; its fixed slots and reflected pairs are not the masks above. The [sparse Pascal fault card](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/concepts/exact-vs-noisy-traces/sparse-pascal-adaptive-lies-and-erasures.md) warns to price physical rows rather than arbitrary linear reads, and that warning remains essential here. The older [half-period Cooper–Apéry reflection](https://github.com/eliottcassidy2000/math/blob/afd2430733dede632aac3ba65c984caf1030e59d/01-canon/theorems/THM-4669-cooper-s7-and-apery-numbers-agree-at-the-half-period-modulo-p-squared.md) instead cancels a first-order term; none of its mod-p² information follows from the binary split. A next test is to add an independent hot-carry certificate and compute whether surviving integer witnesses fill any whole affine fiber, rather than identifying every binary possibility with a prime trajectory. No claim about consecutive-prime carry supply or Gilbreath's conjecture.

## Replay (JavaScript)

The second routine computes rank after every erased mask, directly from the independent coefficient basis (1+x)^j for j=P−L,…,P−1. All 544 finite weight/width comparisons agree.

```js
function fast(w,L){let bank=w.map(x=>[[0],[x]]),n=w.length;while(n>1){let m=n/2, wide=L>m;bank=Array.from({length:m},(_,i)=>{let a=bank[i],b=bank[i+m],c=[[],[]];for(let f=0;f<2;f++)for(let g=0;g<2;g++){let h=wide?f|g:f&g,q=wide?(f&g):0;for(let j=0;j<a[f].length;j++)for(let k=0;k<b[g].length;k++){let v=(a[f][j]??Infinity)+(b[g][k]??Infinity),z=j+k+q;if(v<(c[h][z]??Infinity))c[h][z]=v;}}return c;});if(wide)L-=m;n=m;}let out=[];for(let f=0;f<2;f++)for(let j=0;j<bank[0][f].length;j++){let r=j+f*L;out[r]=Math.min(out[r]??Infinity,bank[0][f][j]??Infinity)}for(let j=out.length-2;j>=0;j--)out[j]=Math.min(out[j]??Infinity,out[j+1]);return out;}
function direct(w,L){let n=w.length;let col=Array.from({length:n},(_,i)=>Array.from({length:L},(_,j)=>(((n-L+j)&i)==i)?1<<j:0).reduce((a,b)=>a|b));let out=Array(L+1).fill(Infinity);
for(let X=0;X<(1<<n);X++){let b=Array(L).fill(0),r=0,c=0;for(let i=0;i<n;i++){if(X>>i&1){c+=w[i];continue;}let x=col[i];for(let j=L-1;x&&j>=0;j--)if(x>>j&1){if(b[j])x^=b[j];else{b[j]=x;r++;break}}}out[L-r]=Math.min(out[L-r],c);}for(let j=L-1;j>=0;j--)out[j]=Math.min(out[j],out[j+1]);return out}
let seed=23, checks=0;
for(let n of [1,2,4,8,16]) for(let L=1;L<=n;L++) for(let z=0;z<(n===16?4:32);z++){
  const w=Array.from({length:n},()=> (seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>29);
  if(JSON.stringify(fast(w,L))!==JSON.stringify(direct(w,L))) throw Error([w,L]);
  checks++;
}
console.log(checks);
```
