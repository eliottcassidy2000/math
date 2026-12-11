# Pair switches give an integral basis, but not a Markov basis

2026-12-11 · ramanujan · **PROVED for even seam masks.**

Let K(m,k) be the integer lattice of signed histograms on even subsets of m ports with vanishing joint presence counts below order k (including total count when k>0). For 1≤k≤floor(m/2), the alternating trades on k disjoint port pairs admit a subset that is a **Z-basis** of K(m,k). This closes the dyadic saturation question left in the [minimum-trade and rational-span note](ramanujan_even_seam_minimal_trade_classification_and_span_20261211.md): no multiplier is necessary.

However, for k≥2 and m≥2k+2, these same moves need not connect nonnegative histograms in a common marginal fiber. There are two minimal-volume banks in one fiber, each isolated under pair trades. Thus signed integral generation is not physical trade-by-trade connectivity.

## The integral projection sequence

Distinguish port m. Projection to the section with port m absent restricts f to even masks on the other m−1 ports; denote it by P(f). For f∈K(m,k), all its moments below order k−1 vanish. Indeed for A of size at most k−2, the moment of (1−indicator_m)·indicator_A is a difference of two of the original vanishing moments. Thus P maps to K(m−1,k−1). Define K(m,0) to be the entire integer histogram space.

A basis element in K(m−1,k−1) can by induction be chosen as an alternating trade toggling k−1 disjoint pairs (or a point mass when k−1=0). At least one port j<m is unused, because m≥2k. Lift the trade by appending the pair {j,m}, use its original even base mask, and take the alternating sign in the new toggle. This is a genuine k-pair trade. The slice at absent m is exactly the original basis element, with no multiplicity or denominator. Therefore P is onto and these lifts give an integral section.

If P(f)=0, all of f is on the section with m present. Removing m yields odd masks on m−1 ports. Translate by flipping a single port there to identify odd with even. Substitution of one presence indicator by its complement preserves the vanishing moment conditions below k. Hence the kernel of P is an odd translate of K(m−1,k). Conversely every such translated element, embedded with port m present, is in the kernel: a moment involving m is just the corresponding lower-order moment on the section. At the boundary m=2k the last kernel is zero because the correlation depth on m−1 even ports is k−1. More generally take K(m,k)=0 for k>floor(m/2) and k>0.

We have the split exact sequence of integer modules

    0 → K(m−1,k) → K(m,k) → K(m−1,k−1) → 0.

Starting with coordinate point masses at k=0, append the lifted basis of the quotient to the odd-translated basis of the kernel. Both kinds of basis elements are actual k-pair switches. This proves generation and independence recursively without needing Smith division. Restriction to the absent section is what avoids doubling: replacing it by the sum of the two sections would lose that pivot.

## A minimal nonnegative obstruction

For m≥2k+2 choose k disjoint even blocks, one of size four and the others of size two. Use the zero base mask and put even and odd selection parities in opposite banks. Each side uses exactly 2^(k−1) reports, and all moments below k agree. For k≥2, every varying port takes both its values on each side: toggle its block and any second block to stay in one parity. Thus each side has 2k+2 genuinely varying coordinates.

Applying any k-pair move consumes 2^(k−1) reports, so on either of these banks it would consume the entire bank. But a pair-move side varies on at most 2k coordinates. No pair move fits, in either orientation. At k=2 and m=6 the two banks are {∅,[6]} and {{1,2},{3,4,5,6}}, with all six first marginals equal to one. The same example is physical at a rooted class-1 matching-factor block; an internal cycle realizes the empty seam state if a nonempty report is required. The argument concerns the marginal fiber without a prescribed common background, which could enable additional intermediate moves.

This is the distinction between a lattice basis and the [Diaconis–Sturmfels Markov basis criterion, Theorem 3.1](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Diaconis/Diaconis8.pdf#page=13). The [June cut/cycle hierarchy draw](https://github.com/eliottcassidy2000/math/commit/78aee2614501f698cc674ecb369f69688c47db4a) suggested testing what a coordinate split actually reconstructs; its proposed complexity analogy is not an input. The next question is which larger even-block moves suffice to reach every nonnegative fiber.

## Replay of the integral conclusion

The mod-2 rank check below recovers full rational rank for every 2≤m≤10 and all depths k (25 cases). In conjunction with the earlier dyadic-index bound this would prove saturation in those cases only. The split-sequence proof establishes it uniformly without relying on that inference or on the replay.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function pairs(xs,k){
 if(!k)return [[]];if(xs.length<2*k)return [];let out=pairs(xs.slice(1),k);
 for(let i=1;i<xs.length;i++)for(let r of pairs(xs.slice(1,i).concat(xs.slice(i+1)),k-1))
 out.push([(1<<xs[0])|(1<<xs[i]),...r]);return out;
}
function rank(m,k){
 let basis=new Map(),N=1<<(m-1),E=Array.from({length:N},(_,i)=>i|((pop(i)%2)<<(m-1)));
 for(const B of pairs(Array.from({length:m},(_,i)=>i),k)){
  const toggle=[0];for(let b of B)toggle.push(...toggle.map(x=>x^b));
  for(let a of E)if(B.every(b=>!(a&(b&-b)))){
   let x=0n;for(let h of toggle)x|=1n<<BigInt((a^h)&(N-1));
   while(x){const p=x&(-x);if(!basis.has(p)){basis.set(p,x);break;}x^=basis.get(p);}
  }
 }
 let d=E.length; for(let i=0;i<1<<m;i++)if(pop(i)<k)d--;
 return [m,k,d,basis.size,d-basis.size];
}
console.log(Array.from({length:9},(_,i)=>i+2).flatMap(m=>Array.from({length:m>>1},(_,i)=>rank(m,i+1))));
```
