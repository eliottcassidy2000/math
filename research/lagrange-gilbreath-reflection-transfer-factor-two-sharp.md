# The factor-two reflection transfer for named hole middles is sharp

**PROVED:** high-only named-middle banks can cost asymptotically twice the mixed optimum. The additive gap is unbounded. **FINITE-EXACT:** a small bank costs 5 mixed and 7 high-only. This is a formal independent-menu law, not a prime-gap or wheel-cutoff result.

[The two-shore threshold](https://github.com/eliottcassidy2000/math/blob/4d585a86ee6648b81ba92bb5b35dfe099a73a56f/research/lagrange-gilbreath-one-sided-hole-mixed-port-cutoff.md) identified the first one-state saving. [Shannon's reflection transfer](https://github.com/eliottcassidy2000/math/blob/218985bc2667c88b16b6a3b11942da3cc823be34/research/shannon-gilbreath-hole-menu-two-shore-exact-threshold-budget.md) replaces h high and s low additional ports by at most 2h+s high ones. The current construction shows that its leading factor cannot be improved, even with only one low port.

## Construction and exact mixed cost

Choose large odd U, set t=2U, D≥6U, L=log₂ U, and h=ceil(L+2 log₂ L). Define holes H=B ∪ [U+1,2U], where B contains exactly one from each pair {j,U−j} in [1,U−1]. Force 1,…,h into B, force h+1 outside B, and choose the remaining pairs independently and uniformly. The paired partners have opposite prescribed status. We will find B with no early run longer than h and with a high-only obstruction.

The h initial holes force all h high shifts 1,…,h. To realize any long distance D−j with j≤h, the lower endpoint must be 0: any positive lower endpoint at most j is a hole. Then the short length j paired with D−j excludes the already-forced middle 0, so the middle D−j is compulsory. Those h shifts cover all early holes if every early run has length at most h: subtract the distance to the preceding nonhole, including 0. They cannot cover any k≥U+h+1 because k−a lies in the solid late run for 1≤a≤h.

One extra low port U fixes all late columns. For an early short length k∈B, its witness on that low row is U−k, which survives by the paired choice. For a late short length k∈[U+1,2U], U+k lies above the holes. The low port U can realize every late long length since each late column k is at least U. Thus the mixed optimum is exactly h+1 beyond the two forced endpoints, not just at most h+1.

Any interval of h+1 early positions that might be all holes has at least h independent unforced pair choices. An interval meeting a fixed low hole either stays in the initial run (impossible at this length) or meets the fixed nonhole h+1. Outside that region it contains at most one fixed high hole, U−h−1. If it contains both elements of a random pair, it cannot be all holes. A union bound gives probability ≤ U·2^(−h) that the early run restriction fails.

## A uniform test against every short high bank

Put s=floor(L−6 log₂ L). Fix any s extra high shifts a in [1,2U]. To cover late column x they need some predecessor x−a in A. Test only x∈[U+h+1,2U]. Remove x if any predecessor belongs to [0,h+1] ∪ [U−h−1,U], or if two predecessors sum to U. This discards O(sh+s²) x's: the fixed-region exclusions use translated intervals, while each complementary equality 2x=a+a'+U removes at most one x. At each remaining trial, a predecessor outside [1,U−1] is negative or is in the solid late hole block. The others require mutually distinct, unforced reflection-pair choices to make them all holes.

Choose trials greedily whose predecessor pair resources are disjoint. Every chosen trial excludes at most 2s² other x's, by the equations x−a=y−a' or x−a=U−(y−a'). For large U there are at least U/(4s²) independent trials. At each trial the probability that **none** of the proposed shifts covers x is at least 2^(−s) (if there is no active predecessor, the failure is certain). Hence the probability a fixed bank covers the late tail is at most exp(−U·2^(−s)/(4s²)).

There are at most (2U)^s such banks, and a shorter bank could be padded to size s. With the chosen s, the exponential loss is exp(−Ω(L^4)), which dominates exp(O(L²)) from bank enumeration. With positive probability no bank of s extras works and the early-run bound also holds. This proves existence of H with high-only cost at least h+s+1 beyond endpoints. Shannon's upper bound is 2h+1 there. Including endpoints, the ratio is therefore at least (h+s+3)/(h+3)→2, and the additive gap is at least s→∞. The witnesses use dense late holes and random choices on earlier reflection pairs; they are not drawn from actual prime sequences.

## A checked witness with saving two

Take U=15 and B={1,2,4,6,7,10,12}; use H=B ∪ [16,30], and any D≥90. The longest early run has length two, so the exact mixed bank is {0,D,D−1,D−2,15}, with five middles. The forced high shifts 1,2 leave precisely columns 18,…,30. No two extra high shifts cover them, and shifts 5,14,21 do. The exact high-only budget is seven. The following standalone JS checks the raw mixed board and all possible extra pairs as well as returning a triple.

```js
const U=15,h=2,B=[1,2,4,6,7,10,12],H=[...B,...Array.from({length:U},(_,i)=>U+1+i)], D=90;
const S=new Set(Array.from({length:D+1},(_,i)=>i).filter(x=>!H.includes(x)));
const ok=(u,d)=>S.has(u-d)||S.has(u+d);
if(H.some(a=>H.some(k=>![0,D,D-1,D-2,U].some(p=>ok(p,a)&&ok(p,D-k)))))throw Error("mixed");
const missing=H.filter(k=>!S.has(k-1)&&!S.has(k-2));
const scores=Array.from({length:30},(_,i)=>i+1).map(u=>missing.reduce((m,k,i)=>m+(S.has(k-u)?1<<i:0),0));
const full=(1<<missing.length)-1;
let pairs=0,triple=null;for(let i=0;i<scores.length;i++)for(let j=i;j<scores.length;j++){
 if((scores[i]|scores[j])===full)pairs++;
 for(let k=j;k<scores.length;k++)if((scores[i]|scores[j]|scores[k])===full&&!triple)triple=[i+1,j+1,k+1];
}
if(pairs||!triple)throw Error("high exact");
return {missing,pairs,triple};
```
