# Same-area chord switches interact, and triples are absent through radius 15

Use the [single-apex chord compiler](./chord-gauss-young-chan-pak-hook-nine-fourths.md), whose Young diagrams are sandwiched between the positive lattice points under the radius-to-radius chord and under the circular arc. The ordinary area reads cells with weight one; the Hamilton-path count H reads a cell of hook length h with weight (2^{h-1}+[h=1]), plus the initial 1 for the empty board. The [previous equal-area exchange](./littlewood-chord-arc-same-area-exchange-two-hamilton-paths.md) gives H and H+2 but does not give H+4 by copying.

## Exact interaction of separated switches

For a bit word w denote its binary value by A(w) and its reverse-complement's value by B(w). An inversion consists of a 1 at position i followed by a 0 at j>i. Its weight is 2^(j−i−1), with an extra 1 when j=i+1. For ordered, disjoint replacements u₀→u₁ and v₀→v₁, preserve length and both end bits of each block. Let L be the number of bits between blocks. Then

    H₁₁ − H₁₀ − H₀₁ + H₀₀ = 2^L (A(u₁)−A(u₀))(B(v₁)−B(v₀)).

Only pairs meeting both edited blocks survive the mixed difference, and their weights factor as A(u)·2^L·B(v). An adjacency bonus crossing the seam is unaffected since the end bits do not change. This interaction never vanishes for two genuine replacements because A and B are injective at fixed length. With any number of disjoint fixed-length switches the score is a quadratic polynomial in the switch indicators: no inversion sees three blocks.

For the archived pair w₀=1010110100, w₁=1011001100, the outside prefix P and suffix Q give a flip gain of 2+24(B(Q)−A(P)), since the base gain is 2, ΔA=24 and ΔB=−24. In a single word, the signed outside difference strictly decreases as the edited site moves right: the prefix gains a block containing a one, and the reverse-complement suffix loses a block containing a one. No two successive activations can both gain 2: take both outside readings from their common intermediate word. Also, among masks with exactly k activations, the leftmost k uniquely maximize H and the rightmost k uniquely minimize it. For an exchange comparison first remove both candidate activations, then compare their gains in that common word. Every mask of the same weight has the same H mod 24. Geometric comparisons of a full mask family require all its words to be legal boards.

## Literal radii

Use full words `0 wᵢ wⱼ 1` at R=11 and `0 wᵢ 10 wⱼ 1` at R=12. Reading masks 00,01,10,11 gives these certificates.

| R | Common board area | H₀₀ | H₀₁ | H₁₀ | H₁₁ | Mixed difference |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 59 | 583809 | 567203 | 604019 | 586837 | −576 |
| 12 | 70 | 2334871 | 2268393 | 2415753 | 2346971 | −2304 |

To grow R by 2a insert (10)^a just after the very first 0 and just before the very last 1. Those side pieces trace the chord staircase, and the base row endpoints translate by (a,a), preserving the chord inequality and raising norm by at most √2·a ≤ 2a. Thus these are legitimate boards of area R(R−1)/2+4. The interaction is unchanged, in particular −2304 = −16·144 at **both** R=144 and R=1440. This number is a mixed path-count difference, not a Gauss discrepancy or a Collatz descent step.

## Exhaustive coupled search

No three boards at the same R and area have H,H+2,H+4 for **1≤R≤15**. This tests unrestricted *coupled* changes within the sandwich, not just repeated switches or the equal-A+B collar subclass. Board totals at R=1,…,15 are 1,1,2,4,13,34,89,290,1094,3906,12627,40913,163782,598700,2204557. A separate lattice-path count gives the same totals. Use 0 to step left and 1 to step down, checking each new row endpoint against the chord and arc. The weighted inversion contribution of a 0 is the binary prefix plus the adjacency bit. Check each of the three positions where a fresh H can complete a triple in its area bucket. The arithmetic is exact (integers below 2^(2R)+2R in this range). The extra edge 0 and terminal 1 of the full board word contribute no inversions and may be stripped for the theorem's tournament order 2R−1.

```js

function hunt(R){
 const maps=Array.from({length:R*R+1},()=>new Map());let n=0,hit=null;
 function go(r,c,a,p,h,last,d,w){
 if(hit)return;
 if(r===R&&c===0){++n;const M=maps[a];
 for(let j=0;j<3;j++){let t=h-2*j, q=[0,1,2].map(i=>i===j?w:M.get(t+2*i));if(q.every(x=>x!==undefined)){hit={R,area:a,H:t,words:q.map(x=>x.toString(2).padStart(2*R,"0"))};return;}}
 M.set(h,w);return;
 }
 if(c>0)go(r,c-1,a,2*p,h+p+last,0,d+1,w);
 if(r<R&&(r+1+c>=R)&&(r+1)**2+c*c<=R*R)go(r+1,c,a+c,2*p+1,h,1,d+1,w+2**(2*R-1-d));
 }
 go(0,R,0,0,1,0,0,0);return {n,hit};
}
const counts=[1,1,2,4,13,34,89,290,1094,3906,12627,40913,163782,598700,2204557];
for(let R=1;R<=15;R++){
 const a=hunt(R);
 if(a.hit || a.n!==counts[R-1])throw Error(JSON.stringify(a));
}
```

This does not settle larger radii or [the separate two-contact compiler](https://github.com/eliottcassidy2000/math/commit/f84b4d13f57867b97c75ff8ebe1f8aa7051e0625), which already gives consecutive odd counts without the same geometry.
