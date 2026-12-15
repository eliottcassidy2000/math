# The 288-gap guard with both persistent label faults and report faults

In the [actual mod-192 chart](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) the spare unit has 545 possible recipients; exactly −135 and +104 fail the hot-support guard. Every normalized label at x is the bit [j≤x]. [Fresh physical reads](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md) and [faults in pooled reports](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md) are different models. What if both stages can fail?

Acquire a fixed bank of named physical labels, with at most e distinct labels wrong. A wrong label stays wrong when reused. A fixed report reads the XOR of one or two of the stored labels. Up to f of these reports may then be flipped and up to s erased. Decode only the reported bits and erasure marks, not the stored labels. Repeating a report gives another report subject to the second-stage budget, but never re-acquires the labels.

**Exact optimum at maximum retention.** For 0≤e≤59, set d=2e+1 and D=2f+s+1. The maximum guaranteed retained set has size 543−8e. Preserving it and rejecting both failures costs exactly **4d distinct physical labels and 2dD fixed reports**, simultaneously. In particular one persistent physical fault plus one report lie costs **12 labels and 18 reports** to retain **535**. In this case all 18 reports can be distinct pairs.

## Disjoint cut blocks and the two-layer lower bound

The honest complete raw strings at j and j′ differ on exactly |j−j′| positions. Physical errors alone make every good j within 2e of either bad placement indistinguishable from that bad placement. The remaining three good intervals and two bad singletons form five alternating promised bands. Each adjacent pair of bands has two nearest representatives exactly d positions apart. Their difference is a block of d physical coordinates. The four blocks are disjoint, and every label in any one block implements its band's boundary on the entire promise.

For any block and any one label in it, split the other 2e differing coordinates into two sets of e, one flipped in each candidate's physical string. The resulting stored strings differ only in the chosen label. Thus that label must be acquired and must occur in at least D reports: at fewer than D incidences, erase up to s differing reports and divide the remaining differences between the two f-lie budgets. The decoder otherwise sees identical transcripts. Sum over the 4d mandatory labels; each report accounts for at most two incidences. This is a per-label degree constraint, not merely a distance bound on the honest report words.

## Saturation

Pair the d labels of block 1 with those of block 2 by any bijection, and likewise pair blocks 3 and 4. XOR each pair. In the absence of faults the two sets of d reports are repetition codes for whether j is the left or right failure. Each label belongs to only one pair, so at most e of the 2d pair values are physically wrong. Repeat each pooled report D times; its value after physical faults is recovered by majority from the non-erased reports, even if all f lies and s erasures strike that pair. Finally take the majority in each d-word. This attains both lower bounds.

For e=f=1,s=0, to dispense with report repetitions, use the nine edges of K(3,3) between the first two blocks, and another nine edges between the last two. Across different verdicts, the honest difference has one full side of at least one of these bipartite graphs equal to 1 and the other side 0. Two physical flips in the *difference*, one from each proposed world, cannot turn this vector into either constant vector. Its graph cut therefore has ≥3 edges: K(3,3) has edge connectivity 3, directly by minimizing a(3−b)+b(3−a) over nonconstant vertex subsets with side sizes a,b. One report lie in each world still cannot hide the difference.

## Replay for the distinct-pair construction

```js
const x=[-138,-137,-136,-135,-134,-133,101,102,103,104,105,106],
      edges=[], masks=[0], bad=[-135,104], good=[];
for(const off of [0,6]) for(let a=off;a<off+3;a++)
  for(let b=off+3;b<off+6;b++) edges.push([a,b]);
for(let a=0;a<12;a++){
  masks.push(1<<a);
  for(let b=a+1;b<12;b++) masks.push((1<<a)|(1<<b));
}
for(let j=-264;j<=280;j++) if(bad.every(b=>Math.abs(j-b)>2)) good.push(j);
const raw=j=>x.reduce((w,t,i)=>w|((j<=t?1:0)<<i),0);
let least=18;
for(const g of new Set(good.map(raw))) for(const b of bad.map(raw))
  for(const z of masks){
    const w=g^b^z;
    least=Math.min(least,edges.reduce((s,[a,b])=>s+(((w>>a)^(w>>b))&1),0));
  }
if(good.length!==535 || edges.length!==18 || least!==3) throw Error("certificate");
```

This is a finite observer result. It neither imposes any distribution on prime signs nor proves a depth-uniform or prime-2-wall estimate.
