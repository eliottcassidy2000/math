# Exact order-13 tap budgets: 18 reads use 28 taps, and 19 reads use 32

**Proved in the marked order-13 Pascal gauge, with trusted cube queries.** Continue [the 18-read nonbasis bank](chowla_order13_nonbasis_two_pin_optimal_code_20261215.md) and [the 19–20 read error-plus-erasure bracket](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36a309469effacc84f3a8e3c89a59285c458025e/notes/chowla-order13-arbitrary-pair-pinning-optimum-20261215.md). Each fixed returned read takes one address or XORs two addresses, with any residue modulo 16 available. The exact paired resource budgets are:

| Returned faults to tolerate | Minimum returns | Minimum physical taps | Simultaneously attained |
|---|---:|---:|---:|
| One wrong return | 18 | 28 | yes |
| One wrong return and one flagged erasure | 19 | 32 | yes |

If physical faults are instead on individual orientations, the same budgets work with two periods present: use disjoint actual taps for the two occurrences of each residue. They are also optimal in the number of distinct physical taps for that model even with arbitrary subsequent pooling. No claim is made for reusing one physical location in multiple queries without this separation.

## The three parity checks and the tap bound

Encode a gauge by its sixteen actual orientations g(x). The Pascal matrix indexed by 0,…,15 is involutory over F₂: summing over the intermediate submasks gives 0 unless endpoints agree, when it gives 1. Killing coefficient indices 13,14,15 is thus exactly three parity checks on the word, with columns (1, [x⊆13], [x⊆14]). By an invertible coordinate change these are the colors 4+(x mod 4), read as three-bit binary vectors. In particular every two-position support within the same color is a legal nonzero gauge.

Write d_x for the number of taps named at residue x. A two-position gauge of the same color flips at most d_x+d_y returns; if those two sites share one XOR, the actual number can only decrease. With distance three each of the four classes must have sum of degrees ≥7. If some d_x=0, the other three need at least three each. Otherwise there can be at most one degree-one site and the others need at least two. With distance four, summing the six same-color pair inequalities gives class degree sum ≥8. Thus 28 and 32 taps are lower bounds independently of the number of returns. For raw faults, apply the same lower bounds to the unpooled word on distinct physical locations (weighted by residue multiplicity); pooling cannot separate two already overlapping fault balls. The 18-return lower bound is the radius-one Hamming bound on 2^13 messages. For the error-plus-erasure case puncture one returned coordinate: the punctured bank must still give one-error recovery, so at least 19 returns were required before puncturing.

## Both tight constructions

Use the grounded query graph idea from [the basis-only two-pin model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/871860c45e36c47d4bdac70b1221b17635701608/notes/heraclitus-chowla-orientation-two-pin-xor-exact-fault-budget.md), but restrict its cuts to supports of zero color-sum. A path of ordinary address vertices closed through the ground contributes consecutive pair reads and two singleton endpoint reads. A nonempty support meets such a cycle in runs, with two boundary edges per run. A run of consecutive vertices has nonzero color sum exactly when its two prefix sums differ.

* **28 taps:** singletons at 0,1,2,3 are four leaves of distinct colors. The rest form two cycles through ground, with ordered ordinary vertices `(5,4,6,8,9,12)` and `(7,10,11,13,15,14)`. Their running XORs are respectively `0,5,1,7,3,6,2` and `0,7,1,6,3,4,2`, with no repeat. A cut of size at most two consists of at most two leaves, or one run on one cycle. Neither support has color sum zero. The graph has 4+7+7=18 edges and the total tap cost is 28.
* **32 taps:** no leaves; use three ground cycles with ordered ordinary vertices `(1,0,2,4,5,8)`, `(3,6,9,10,12)`, `(7,14,11,13,15)`. Their running XORs are `0,5,1,7,3,6,2`, `0,7,1,4,2,6`, `0,7,1,6,3,4`. In an Eulerian graph every cut is even. A cut of size two is a single run, again not a gauge. The graph has 7+6+6=19 edges and every address has degree two, for 32 taps.

In both cases every residue occurs at most twice. With two full periods of actual orientation locations, assign its incidences to separate copies so that raw input faults damage at most the stated number of returns. This is why short pair queries here do not silently reuse a physical fault.

## Replay and structural inheritance

```js
const cases=[
 [[[5,4,6,8,9,12],[7,10,11,13,15,14]],[0,1,2,3],18,28,3,24],
 [[[1,0,2,4,5,8],[3,6,9,10,12],[7,14,11,13,15]],[],19,32,4,135],
];
const ev=(m,x)=>{let y=0;for(let j=0;j<13;j++)if((j&x)===j)y^=m>>j&1;return y;};
for(const [paths,leaves,returns,taps,delta,atDelta] of cases){
 const bank=leaves.map(x=>[x]);
 for(const p of paths)bank.push([p[0]],...p.slice(1).map((x,i)=>[p[i],x]),[p.at(-1)]);
 let min=returns,hist={};
 for(let m=1;m<8192;m++){const w=bank.reduce((a,R)=>a+R.reduce((z,x)=>z^ev(m,x),0),0);min=Math.min(min,w);hist[w]=(hist[w]??0)+1;}
 if(bank.length!==returns||bank.flat().length!==taps||min!==delta||hist[delta]!==atDelta)throw Error("fixture");
}
```

The [five-slot marked ledger](https://github.com/eliottcassidy2000/math/blob/9a384e37eb1399be8e642ad358baf3d852979375/01-canon/theorems/THM-1026-five-slot-ledger.md) motivates keeping each local capacity cut, rather than trusting a total. The [Catalan cycle-space loss comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/9a2e10550fb2b815132bebc5f9362a838264085f) suggests testing the subspace of physically meaningful cuts instead of every graph cut. Here the difference from a clean basis is exactly the four-color constraint supplied by the dependent pins. This is a finite comparison code, not Chowla cancellation or an arithmetic descent theorem.

## Adaptive returned-read counts

The two **return-count** optima are unchanged if each binary query may depend on earlier answers, with a fixed worst-case budget (the tap optima above remain for fixed banks). Pad any decision tree to depth n by ignoring additional answers after its decoder stops. For each gauge, there are at least n+1 distinct transcripts: the honest trace, and the trace obtained by lying at exactly position j and answering truthfully on the resulting branch thereafter, for each j=1,…,n. These latter traces have different first disagreements with the honest trace, so the counting remains valid even though later queries change. The transcript sets for different gauges must be disjoint. Thus the same radius-one capacity bound 2^13(n+1)≤2^n applies. With both an error and a flagged erasure, prescribe that the first answer always is erased; it carries no information. The remaining depth-(n−1) binary decision tree must still correct one wrong answer. This forces n≥19. Both lower bounds allow arbitrary adaptive binary questions, and the fixed two-pin constructions attain them.
