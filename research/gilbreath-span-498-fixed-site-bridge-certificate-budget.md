# One site bank for every offset-302 triple bridge

[Fermat's time comparison](https://github.com/eliottcassidy2000/math/blob/00a77e1acbb5aa45fef673114efd9ee61e72fea0/research/gilbreath-span-498-one-crossing-optimal-time.md) shows what changes when the gateway must be chosen before the destination. The analogous advance commitment for an observer is to choose its *site bank* before learning the bridge. This is independent of [Weil's residue-read problem](https://github.com/eliottcassidy2000/math/blob/ed4a29bac2dd53b732e4359d9c1778dcbf9b34ef/research/weil_gilbreath_span_498_sharp_residue_read_budgets.md): here we want to witness that each of the six proper mixtures of two given endpoints leaves at least two uncovered sites, not to infer the assignment from residue reads.

For every one of the 154 crossing edges, the exact five-site core from the [edge-specific certificate census](https://github.com/eliottcassidy2000/math/blob/480bf11567550936ce14e4bbd58057d0920d31a2/research/gilbreath_span_498_five_site_triple_gate_certificate_20261215.md) is forced in **every** certifying bank, not merely in every minimum bank. The reason is that its five sites are precisely the union of the hole pairs of mixed assignments leaving exactly two holes. Such a pair cannot be replaced with alternatives. Conversely, including the core suffices by that census. An independent replay from the [radius-one boundary](https://github.com/eliottcassidy2000/math/blob/06ba828b3be8440413eb4e752f755efebcd617c3/research/gilbreath-span-498-offset-302-triple-bridge-boundary.md) recovers the proper-mask fingerprints (2,3,3,2,2,2) and (3,2,3,2,2,2), with multiplicities 64 and 90.

It follows that **exactly nine fixed sites** are necessary and sufficient for a bank that works for every bridge:
```
10, 43, 58, 79, 123, 151, 154, 175, 220   (half-offsets)
```
There is only one such bank of size nine. The weighted edge graph on the six optional sites gives the full tradeoff. Pay for the mandatory 79,151,220 first. Then an edge in the following graph counts all the bridges certified when both its ends are paid for:
```
(10,43,26) (10,154,12) (10,175,26)
(123,43,26) (123,58,26) (123,154,12) (123,175,26).
```
With budgets 5,6,7,8,9, the maximum numbers of certified bridges are **26,52,104,130,154**, respectively. The unique seven-site optimum uses the mandatory triple plus 10,123,43,175. The unique eight-site optimum omits 154 and misses its 24 bridges. This differs from a graph cut on the three blocker coordinates 47,97,113: choosing a coordinate that crosses every bridge does not give a small universal site witness.

The six optional-site subset replay is:
```js
const V=[10,123,43,58,154,175];
const E=[[10,43,26],[10,154,12],[10,175,26],
 [123,43,26],[123,58,26],[123,154,12],[123,175,26]];
const best=[0,0,0,0,0,0,0];
for(let m=0;m<64;m++){
 const S=new Set(V.filter((_,i)=>m>>i&1));
 const n=E.reduce((s,[i,j,w])=>s+(S.has(i)&&S.has(j)?w:0),0);
 best[S.size]=Math.max(best[S.size],n);
}
if(String(best)!=="0,0,26,52,104,130,154")throw Error(best);
```

The [whole-point packet rule](https://github.com/eliottcassidy2000/abstract-structures/blob/4a853665491b32593822c028dfee7fd5d5a1d7ed/concepts/exact-vs-noisy-traces/projective-point-packets.md) keeps one observation from being counted twice across multiple pairwise shadows. Here one site observation can be reused across distinct bridges, but each particular two-hole mixture forces two distinct names. This finite residue-cover result does not imply prime occurrence, nor does it rule out routes using other residues.
