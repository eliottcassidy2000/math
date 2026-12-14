# Exact two-rail budgets at two-digit widths, and seven contacts at width nine

[The width-nine twist](https://github.com/eliottcassidy2000/math/commit/3558b944003283fcd72956aea350828b8b707093)) and [Euler's two-phase exceptional case](https://github.com/eliottcassidy2000/abstract-structures/commit/8c3c73bd3c4f2dc6913a08e0b7d8785271b3b79c) use a within-block permutation to stop two identical tiny inverses from occurring on different rails. Two further exact consequences are:

1. At **every width whose binary expansion has exactly two ones**, the optimal asymptotic comparison density is 1/2 for detection budgets four and five and for fixed recovery through two contacts.
2. At width nine the same familiar multiplier 3 already works through **seven** contacts, and for fixed recovery through three contacts. The exact density is still 1/2.

Both assertions concern abstract sparse contacts, not prime-gap sparsity. The common lower bound is that each unanchored singleton in the all-zero comparison kernel has inverse weight at most 4, so every unanchored component has size at least two. At least ceil(n/2) equations are necessary, including for adaptive detection.

## Two binary digits, including the smallest exception

Write r=B+A for powers of two B>A, P=2B and H=(1+z)^(P−r). Then H has support {0,A,2A,…,B−A}. For a guard-separated payload with inverse weight two, its exact form is z^i H(1+z^P+…+z^((l−1)P)) with l≥1 (the two contacts differ by a multiple of P). Its residue projection is therefore an interval of length B/A inside one cyclic A-class of length P/A.

If B/A≥4, the multiplier 3 within each P-block takes that interval to a step-three progression in the same type of cyclic A-class, not to an interval. In the reduced cycle of size 2B/A, cyclic adjacency of the image corresponds to an inverse-three difference, whose shorter distance is at least two. An interval of length B/A thus loses at least one of its B/A−1 neighbor pairs. The two rails cannot simultaneously have inverse weight two. This works for any start phase, including a wrapped interval.

If B/A=2 and A≥2, use Euler's permutation of pairs of 4-cycles on the A-classes: the bad pairs are cycle edges and are sent across different cycles. The remaining width r=3 has P=4 and one 4-cycle, so this particular permutation is unavailable. Instead use 8-blocks and the map
```
i:       0 1 2 3 4 5 6 7
perm(i): 0 2 4 1 5 7 3 6
```
In the enlarged period, an inverse of weight two projects either to one adjacent pair {i,i+1} when l=1, or to {i,i+1,i+4,i+5} when l≥2, all indices modulo eight. The table sends no adjacent pair to an adjacent pair and none of the four distinct listed four-sets to another. Thus it separates the bad family even in this smallest case. In every two-digit width the two nonzero inverse weights are positive even and cannot both equal two, so the two guarded rails detect weight ≤5 at comparison density 1/2.

## Width nine: certify the next forbidden pair of weights

Here P=16, H has support 0,…,7, and π is multiplication by 3 within each 16-block (inverse multiplier 11). If one inverse has weight two, its payload is z^i H(1+z^P+…+z^((l−1)P)). Applying π or π^(-1) to that payload gives an inverse with weight at least **6**, not just at least four.

Only finitely many checks are needed. Write the shifted payload in blocks as H₀, followed by l−1 copies of the full circularly shifted mask T=H₀+H₁, followed by H₁ (either boundary can be zero). This is valid for each start residue i mod P. Permute within blocks. Multiplication by G=(1+z)^9 sends any output block to the sum of the lower part of G times its own payload block and the upper part of G times the preceding block. Thus for l≥2 the weight is a fixed boundary contribution plus l−2 times the nonnegative weight of the block with two adjacent T's. It suffices to check l=1,2 for both directions of the permutation. The following exact support calculation verifies that all 64 cases have weight at least six, and some attain six:

```js
let lo=Infinity;
for(const a of [3,11])for(let i=0;i<16;i++)for(const l of [1,2]){
 const F=new Set();
 for(let j=0;j<l;j++)for(let k=0;k<8;k++){
   const b=i+16*j+k, v=16*Math.floor(b/16)+(a*b)%16;
   for(const g of [0,1,8,9]){
     const y=v+g;
     if(!F.delete(y))F.add(y);
   }
 }
 lo=Math.min(lo,F.size);
}
if(lo!==6)throw Error(lo);
```
Whole-block shifts preserve the result; keep nine raw guards per rail so the calculations are not truncated. If neither rail inverse has weight two, both have weight at least four. If one has weight two, the other has at least six. Thus no pair of matched payloads hides fewer than eight contacts, yielding the exact half-density for detection through seven. Fixed recovery follows by applying detection to the difference of two at-most-three-contact tapes. No claim is made for detection budget eight: the same lower bound is insufficient to decide it.
