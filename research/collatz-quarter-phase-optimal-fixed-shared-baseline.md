# Seven fixed cells calibrate all 15 quarter-phase Petersen edges

Keep the ten coefficients, edge products and common square of the [144-wrap quarter-phase chart](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md). The target here is **the complete lower-order baseline vector** for its 15 edges, regardless of whether the hidden table is lower or upper. This is not the separate 16-raw-cell theorem for decoding the hidden order, nor the alternative 82-wrap chart.

The exact fixed calibration budgets are **7 cells with one wrong reply** and **10 with two**, on both rails. The one-fault upper bound is fixed, so seven is also adaptive-optimal. The upper bounds use open slope intervals **outside every strip**, and the seven-cell bank uses normalized product slope below 1032/4. All cells are distinct and fit well inside the original square. If the calibrated edge word itself is needed, this gives 22 or 25 physical reads as two-stage upper bounds; one should still handle the remaining possible corrupted edge coordinates. We do not claim a joint-decoder lower bound.

## Why the data are shared rather than edge-specific

For product P and large common parameter N, write y=4P/N. At a point strictly between consecutive multiples of the coefficients, both orders at vertex i give normalized parity floor(y/a_i) mod 2, since their offsets from a_i N/4 are bounded. Therefore the open interval provides one common bit for both histories. Choose its midpoint, take the integer diagonal coordinate floor(√(Ny/4)), and use its square as P. The errors in product placement are O(√N), versus a fixed positive interval margin times N. The same construction works on either rail, needs no new CRT progression, and positive-width windows guarantee the reads exist for all sufficiently large parameters. All listed windows are disjoint within each bank and lie strictly below the cap. The ten possible lower-order edge baselines are distinct, so calibrating the whole vector is equivalent to finding the scale, not the rival order.

For an XOR-linear noiseless bank, the baseline rows span dimension nine modulo the known all-ones vector; nine open-interval profiles attain that dimension. No single row can directly give two different edge baselines by merely flipping a known constant: the 15 baselines are distinct even modulo constants. Nonlinear decoding is the saving here. The seven- and ten-cell banks reconstruct the scale and thereby supply all 15 baselines, rather than expressing them as linear combinations of that many rows.

## Lower bounds and exact profile replay

With one lie, six (even adaptive) binary replies give at most 64 transcripts, but ten distinct targets need seven transcripts each. With two wrong replies, a length-nine fixed binary code would have ten words at distance at least five. Add their parity coordinate: the resulting length-ten words have distance at least six. The sum of their 45 pair distances would be at least 270, whereas each of the ten coordinates contributes at most 25, a contradiction. Padding covers shorter lengths too.

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const E=[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]];
const B7=[[482,[1024,1032]],[752,[744,752]],[940,[448,470]],[922,[704,708]],[220,[129,144]],[852,[104,118]],[710,[992,1003]]];
const B10=[[143,[645,649]],[210,[2048,2064]],[737,[2256,2268]],[966,[1003,1008]],[252,[144,164]],[362,[1408,1410]],[103,[2838,2852]],[566,[1092,1104]],[435,[2560,2576]],[341,[1840,1848]]];
const linear=[[256,[59,64]],[768,[64,84]],[772,[84,94]],[788,[94,104]],[852,[104,118]],[604,[124,128]],[220,[129,144]],[252,[144,164]],[253,[164,168]]];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const par=(v,i)=>v>>i&1;
const mask=x=>a.reduce((s,v,i)=>s|((Math.floor(x/v)&1)<<i),0);
const bases=E.map(([i,j])=>mask(a[i]*a[j]/gcd(a[i],a[j])));
const signatures=a.map((_,i)=>bases.reduce((s,q,j)=>s|(par(q,i)<<j),0));
if(new Set(signatures).size!==10)throw Error("scale quotient");
function span(Q){const S=new Set([0]);for(const q of Q)for(const s of [...S])S.add(s^q);return S;}
const target=span([1023,...bases]), supplied=span([1023,...linear.map(q=>q[0])]);
if(target.size!==1024||supplied.size!==1024||new Set(bases.map(x=>Math.min(x,x^1023))).size!==15)
 throw Error("rank or directly shareable baselines");
function check(bank,d){
 for(let j=0;j<bank.length;j++){
  const [q,[l,r]]=bank[j],z=(l+r)/2;
  if(r>=8496||!(l<r)||mask(z)!==q||a.some(v=>Math.floor(l/v)+1<r/v)||
     bank.slice(0,j).some(([_,[L,R]])=>Math.max(L,l)<Math.min(R,r)))
   throw Error("not a fresh open interval");
 }
 let min=bank.length;
 for(let i=0;i<10;i++)for(let j=0;j<i;j++)
  min=Math.min(min,bank.reduce((s,[q])=>s+(par(q,i)^par(q,j)),0));
 if(min!==d)throw Error("distance");
}
check(B7,3);check(B10,5);check(linear,1);
```

The ten-read bank was selected as a punctured Hadamard-shaped code, but only the displayed integer parity profiles and distance test are needed to verify it. This is a calibration result on a prescribed physical square, not a change in the 30-wrap absolute-incidence stock or an argument about Collatz convergence.
