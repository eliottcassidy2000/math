# At the 288 gap: a modulus formula and the fresh one-lie guard frontier

Two distinct questions asked in the seminar: why the +103 placement fails around mod 164, and how much of the mod-192 guard can be retained by genuinely fresh named-label reads.

## Mod 164: the last 20 folds are one straight edge, not a new census

Use the coordinate convention of the [385-label mod-164 chart](https://github.com/eliottcassidy2000/math/blob/9779d9c194f2bd59b87185acb81fec9a49488fe9/research/gilbreath_288_mod164_wheel_free_and_single_gap_failures.md): +0 is the upper prime of the 288 gap. Move one M-unit from that gap to the gap ending at +103. For every even M from 162 through 190, the complete backward cone of the cell (+123,245), cut at depth 225, is the row
```
x(M) | 2,4,2,4,0,2,0,6,0,2,0,0,2,4,0,2,2,0,2,0
x(M) = M−142  if M≡2 mod 4;   M−146  if M≡0 mod 4.
```
This is an exact finite checkpoint; the replay below reproduces it from the reference gaps. Now stop recomputing the full triangle. The left wall of the constant tail has total 14. Since x(M)≥18, the route of the marked left coordinate never turns: each of the last twenty comparisons simply subtracts its current nonnegative tail toll. Consequently the specific cell takes value
```
M−156  if M≡2 mod 4;   M−160  if M≡0 mod 4.
```
The reference value there is zero. Thus the *same* cold reference cell excludes the +103 relocation at **every even M in this window except 164**. At 164 it lands exactly at cap four. This isolates a one-coordinate affine mechanism for the neighborhood nonmonotonicity; the all-placement cap at 164 still comes from the cited chart. No claim of validity beyond the tested checkpoint window.

Compact replay: the 245 entries below are the raw gap cone taken from the pinned reference. In this indexing its donor and target are 121 and 224 in the cone, and the raw gap row is depth one.
```js
const G=[20,30,18,30,22,14,12,18,10,12,42,30,2,6,22,62,28,38,54,10,18,56,4,6,2,4,26,18,10,12,12,6,36,14,10,12,14,40,14,12,10,44,18,16,54,30,12,26,18,6,4,14,52,8,36,100,20,82,2,6,16,6,20,12,22,8,100,30,12,24,2,12,18,18,16,14,6,46,24,30,18,36,20,24,42,34,14,6,34,38,18,34,18,14,24,22,8,4,30,2,4,2,30,4,26,10,60,8,16,44,16,30,6,18,14,18,22,8,12,16,14,288,12,22,8,6,34,2,10,8,28,38,4,2,40,20,34,24,6,12,2,12,18,10,18,18,20,4,8,42,16,2,24,10,14,4,12,8,18,10,14,24,10,6,6,24,20,4,54,6,36,26,12,36,6,6,10,18,12,60,12,30,2,18,6,12,4,6,62,28,8,42,30,4,26,12,40,2,58,20,12,16,24,36,8,10,24,8,34,14,4,18,2,6,4,12,24,24,56,10,12,2,52,8,162,10,18,12,6,12,18,18,6,30,36,50,28,6,6,20,10,14,4,2,28];
const F=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const tail=[2,4,2,4,0,2,0,6,0,2,0,0,2,4,0,2,2,0,2,0];
let toll=0; for(let R=tail;R.length;R=F(R))toll+=R[0];
if(toll!==14)throw Error("toll");
let base=G; while(base.length>1)base=F(base);
if(base[0]!==0)throw Error("reference");
for(let M=162;M<=190;M+=2){
  let A=G.slice(); A[121]-=M; A[224]+=M;
  for(let d=1;d<225;d++)A=F(A);
  if(A[0]!==M-(M%4?142:146)||A.slice(1).join()!==tail.join())throw Error(M);
}
```

## Mod 192: exact fresh guard under optimal retention

Use the [mod-192 coordinates](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md): offset zero is now the *lower* prime, and the possible positions j of the spare gap unit range over [−264,280]. The two bad placements are L=−135 and R=104. A named raw label at offset y reads whether j≤y, with a known relabeling relative to the reference. A fresh read may not repeat an offset. Requiring both bad placements always to be rejected under one lie, while retaining a specified good placement under one lie, requires their **full distinct-label Hamming distance at least three**. Adjacent j differ on just one label; in general the distance is exactly |j−j′|. Thus any guaranteed retained placement lies outside the radius-two intervals about L and R. Unlike the [six-adaptive/twelve-fixed result with repeats](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md), preserving every good placement is impossible in the fresh regime.

For an exact large retained set, it is possible to accept all **234 central positions** [−132,101] and reject the two bad ones in exactly five adaptive reads, six fixed:
- Left probes at y=−135,−134,−133 read 0 for the central block and the right failure, and 1 for the left failure. Right probes at y=101,102,103 are recoded the other way, reading 0 on the central block and left failure, 1 on right failure.
- Read two per side. If either pair is 11 reject, if both are 00 accept. Otherwise exactly one pair is mixed on a valid promised execution; settle it with that side's unused probe. Promise here is the central retained set or one of the two failures; outside the promise neither guaranteed acceptance nor guaranteed rejection is needed, and no other placement is actually bad.
- Any fixed bank must see three disagreements for each failure versus the reference, in disjoint left and right probe regions, hence six. Any adaptive depth-four tree, on its all-reference path, must probe each of the two regions at least twice (otherwise one bad can imitate the reference truthfully or with its single lie). The last query finishes the second probe in its region. Change just that last reply to the region's failing answer. This transcript is compatible both with the reference spending its lie at the last step and with that failure spending its lie at the sole earlier query in its region. So depth four is impossible.

The 234 is maximal among retained **central** placements, not among arbitrary retained subsets of the full ordered bank. Outside-central safe placements separated by three or more labels can also be retained if one pays for the extra cut sides. This is a finite fixture guard, not a prime-side theorem.

## Full retention frontier (fresh reads)

The distance-three outer bound can in fact be attained simultaneously. Its entire set is [−264,−138] ∪ [−132,101] ∪ [107,280], of size 535. Between the five promised bands (three retained intervals and the two single failures) each of the four adjacent cuts has three physically distinct equivalent labels. In order these are −138…−136, −135…−133, 101…103, 104…106. The [six-read adaptive tree for the five-band problem](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) can therefore be used with no repetition of a physical label. Once a cut has been queried three times its correct answer is determined by majority, so further simulated copies of that cut need no physical read. One bad transcript has at most one physical lie, hence its simulated transcript still has at most one. The same five representatives as in the repetition-allowed lower bound prove six necessary: every physical threshold has one of the four cuts or is constant on the representatives. For a fixed bank each adjacent opposite-answer pair needs three physical thresholds in its own disjoint block, so the cost is twelve. This closes the fresh maximum-retention budget, not the impossible full-good-set goal.
