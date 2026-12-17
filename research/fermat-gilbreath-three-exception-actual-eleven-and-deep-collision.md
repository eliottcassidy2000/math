
# Eleven actual consecutive primes with only three size-12 gaps

**First start: 1,143,514,487,831.** The offsets are
`0,6,18,30,36,42,48,60,66,72,78`.
Every marked number is prime and every other number in the span is composite. The next gap is 8, outside the sector. A second run starts at 3,009,013,774,391 with the same offsets, and next gap 80. These are exactly the two starts through 5·10^12. In particular the unconditional **all-height maximum is 11** for this sector with budget three. This uses [the all-height wheel upper bound of 11](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md); it does not settle the budget-four 11–14 bracket or Gilbreath's conjecture.

## Now an actual loss witness, not just a legal word

The three-defect word at the new first start is 70 in least-significant-first gap bits. The previously verified four-defect word at 159,262,433,347 is 708. Their [deep Pascal observations](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md) are *identical* at every cell from depth six to the end of their ten-gap triangles. In row order their common bits are **0100 / 110 / 01 / 1**. Multiply by 3 to get ordinary half-gap-difference integers. Thus no depth-six-or-later measurement, even with noiseless feedback, can decide the budget on actual prime runs. The sharp fixed and feedback budgets proved in the companion note apply to the full admissible menu, not necessarily to the set of realized templates.

## Audit

The [previous trillion-height sieve](https://github.com/eliottcassidy2000/math/blob/5ac6172ea3d55273027745f8f5719f5ee105e08b/research/gilbreath-residue-zero-three-four-exception-ceilings-trillion-sieve.md) had exactly three fully prime marked starts and all were obstructed by an intervening prime. The extended scan takes both eleven-site three-defect shapes above 10^12 through 5·10^12. There are nine further fully prime marked starts; seven have an intervening prime. I independently trial-divided every integer in all nine intervals and checked each clean witness's next prime.

Replay the standalone sieve in the [ten-prefix census](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md), replacing its last block (starting at `const expected=`) with:

```js
const expected=[[1,0,[[1143514487831,[]],[1191469512781,[16,58]],[1781167734061,[28]]]],[1,5,[]],[2,0,[]],[2,5,[]],[3,0,[[3009013774391,[]],[3642961637261,[20]],[3670306176161,[56]]]],[3,5,[[3104452117141,[40,46]],[3490801618511,[8,26]]]],[4,0,[]],[4,5,[[4352371747021,[46]]]]];
const ans=[];
for(let k=1;k<=4;k++)for(let i of [0,5])
 ans.push([k,i,search(T[i],k*1e12+1,(k+1)*1e12)]);
if(JSON.stringify(ans)!==JSON.stringify(expected))throw Error(JSON.stringify(ans));
```

Entries are [lower boundary in trillions, shape index, [[starting prime, intervening-prime offsets], …]]. The exact arithmetic uses the [seven-base Jaeschke threshold](https://doi.org/10.1090/S0025-5718-1993-1192971-8), more than sixty times the current bound.
