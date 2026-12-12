# Integer minimum-weight rivals in the mixed degree/moment code

December 12, 2026. The [mixed code theorem](https://github.com/eliottcassidy2000/math/commit/78cc5caca11a7c682e23895607132a23abf45ee3) has no bad positions: at fixed total, any k−1 coordinates recover k sorted part sizes. Its prescribed-support sharpness used real weights. The following makes many of those supports exact over positive integers, by moving power-sum mass between rank blocks.

**Theorem.** In the k-part code with all proper degree cuts and power sums p₂,…,pₖ, prescribe k−2 coordinates to keep fixed. If the retained moment coordinates are empty, {p₂}, or {p₂,p₃}, any such support occurs for distinct, strictly ordered positive integer part profiles. Thus in all these patterns the nearest rival changes exactly the complementary k reports. Orders can be arbitrarily large, and the two graphs can be taken above Mantel. No claim is made for arbitrary higher sparse retained powers.

## Reduce to six finite block patterns

The retained cuts and total require exact sums on consecutive blocks. If q−2 low power sums are retained, the sum over blocks of (size−1) is q−1. Under the hypothesis q=2,3,4. Ignore singleton blocks for the construction; the possibilities for the nonsingleton block lengths are (2); (3),(2,2); (4),(3,2),(2,2,2). The table gives one pair of active blocks for each. A bar separates blocks; entries may be signed before the final uniform translation.

| Block lengths | First profile | Second profile |
|---|---|---|
| 2 | (−1,1) | (−2,2) |
| 3 | (−2,−1,3) | (−3,1,2) |
| 2,2 | (−1,1 \\| 17,23) | (−3,3 \\| 19,21) |
| 4 | (0,4,7,11) | (1,2,9,10) |
| 3,2 | (−40,−20,60 \\| 111,119) | (−56,20,36 \\| 95,135) |
| 2,2,2 | (−5,5 \\| 18,22 \\| 35,45) | (−3,3 \\| 14,26 \\| 37,43) |

The (2,3) case is the sorted reflection of (3,2). Dilate all entries by a sufficiently large positive integer to make room for every required singleton rank and insert identical singleton weights in both profiles in their gaps. This preserves all block sums and moment agreements. Translate everything by a common integer to obtain positive weights; binomial expansion shows that translation preserves all equal moments, because all powers up to the target degree are matched. Taking the translation large makes the edge density approach (k−1)/(2k)>1/4 whenever k≥3. The k=2 support case has no reports to fix; it has no claim to exceed Mantel. By the mixed-code theorem, the pair cannot share a single additional coordinate, so its disagreement support is exactly the prescribed complement.

## Why the nontrivial blocks can pay one another

A pair centered at t with radius r contributes `2(t²+r²)` to p₂ and `2(t³+3tr²)` to p₃. Changing its radius trades these moments in ratio `Δp₃/Δp₂=3t`.

- In the triple/pair example, before scaling by 4, the triples (−10,−5,15) and (−14,5,9) have equal sum and differences (Δp₂,Δp₃)=(48,4140). A pair centered at t=115/4, with radii 1 and 5, pays (−48,−4140). The pair lies entirely above both triples. Dilation by 4 clears the denominator.
- In the three-pair example the centers are 0,20,40 and the changes in squared radii are 16,−32,16. Their sum and their center-weighted sum both vanish. This is the same annihilator as a centered second difference, now trading exact integer power-sum mass.

The one-block (4) row is a small ideal Prouhet–Tarry–Escott pair; the distributed rows are not obtained by hiding all motion inside a large unresolved block. The argument is about the complete multipartite summary code, not the fixed-cap limits in Erdős #600.

## Verify all 6 active patterns exactly

```js
function verify(){
const cases=[
 [[[ -1,1]],[[-2,2]],1],
 [[[-2,-1,3]],[[-3,1,2]],2],
 [[[-1,1],[17,23]],[[-3,3],[19,21]],2],
 [[[0,4,7,11]],[[1,2,9,10]],3],
 [[[-40,-20,60],[111,119]],[[-56,20,36],[95,135]],3],
 [[[-5,5],[18,22],[35,45]],[[-3,3],[14,26],[37,43]],3]
];
const P=(z,j)=>z.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
for(const [a,b,d] of cases){
 if(!a.every((x,i)=>P(x,1)===P(b[i],1))||a.flat().length!==a.length+d)
  throw Error("wrong block sums or active capacity");
 const A=a.flat(),B=b.flat();
 if(A.some((x,i)=>i>0&&A[i-1]>=x)||B.some((x,i)=>i>0&&B[i-1]>=x))throw Error("order");
 if(A.join()===B.join())throw Error("identical");
 for(let j=1;j<=d;j++)if(P(A,j)!==P(B,j))throw Error("moment "+j);
 if(P(A,d+1)===P(B,d+1))throw Error("last moment did not separate");
}
return cases.length;
}
console.log(verify());
```
