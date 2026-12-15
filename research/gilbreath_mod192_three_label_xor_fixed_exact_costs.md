# Three-input XOR reports have sharp fixed budgets on five alternating bands

Keep the five-band mod-192 signature, but read XORs of **at most three** named boundary bits per report. Faults affect returned bits; queries may repeat; no guarantee is asserted for shared persistent errors on physical labels. This extends the [two-input fixed cut bank](https://github.com/eliottcassidy2000/math/blob/005f5c527d636899f51cf45f93c67ef468dab68b/research/gilbreath-paired-report-distinct-bank-harary-frontier.md), not its distinct-report or adaptive model.

For report distance D=2e+s+1, the exact **fixed** costs are

| Goal | Reports |
|---|---:|
| Decide alternating pass/fail | ceil(3D/2) |
| Name the band, D≥2 | ceil(7D/4) |
| Name the band, D=1 | 3 |

In particular one wrong report costs **five to decide, six to locate**, compared with six/eight using at most two inputs. No change to a prime arithmetic guard is needed, but triple pooling is a different observation primitive.

## Proof and recurrence in D

Call the three passing bands A={0,2,4}, the other two B={1,3}. A threshold at one ordered boundary changes just that one bit on moving along the five bands. XORs of at most three thresholds give exactly the answer patterns with at most three transitions (up to overall complement). After orienting each by the smaller side, its support is a singleton or a pair other than B. The only excluded nontrivial partition is A versus B.

For verdict, there are six required pairs in A×B. Any permitted query separates at most four of them. Hence at least ceil(6D/4) reports are needed. Buy the three queries whose supports are the pairs inside A, with multiplicities (u,u,u) for D=2u and (u+1,u+1,u) for D=2u+1. Each opposite pair sees the two query types containing its A endpoint, giving distance at least D.

For localization, also charge the pair inside B, for seven total pair requirements. An A-pair query separates four such pairs; a mixed pair separates three in A×B and one in B; a singleton separates at most four. Therefore every report pays at most four units and cost is at least ceil(7D/4). When D=1, binary signatures additionally require three bits for five bands.

Give each support the bit mask of its named bands (1<<i at i). Explicit attaining banks for distances 1–5 are:

    1: 1,6,12
    2: 1,6,12,20
    3: 1,6,12,18,20,24
    4: 2,5,9,12,17,20,24
    5: 3,5,6,9,12,17,18,20,24

These masks are checked below. Append the distance-four bank to increase both distance by four and cost by seven, proving the exact result for all D≥2. The concatenation may reuse query forms, as allowed. For large D this proof does not produce banks of distinct forms or fresh physical labels.

## Cross-topic tests

The [weighted-cycle cleanup](https://github.com/eliottcassidy2000/each-problem/blob/ee040347f201718d2a24e3ba120bcac2cb5a69a2/gilbreath/pooled-fixed-cleanup-weighted-cycle-law.md) charges cyclic adjacent pairs for two-boundary reports after a verdict. The correct third-input lower bound here instead charges the opposite-verdict pairs and the pair inside B. The [cap-five Walsh classification](https://github.com/eliottcassidy2000/math/blob/9f47c78bb1f631892820225272a00ca37130784c/05-knowledge/results/slack_seminar_walsh_cap_five_low_energy_exact_shapes_20261210.md) distinguishes an allowable support from its information rank; here one of fifteen unordered partitions is excluded and changing that one changes the lower bound. The [order-nine tournament cut-field census](https://github.com/eliottcassidy2000/math/blob/9f47c78bb1f631892820225272a00ca37130784c/01-canon/theorems/THM-4097-order-nine-strong-ear-spectrum-solid-interval-and-lane-extension.md) needs two named cut weights, not a total energy alone; here weighting the B-pair changes the price from deciding to locating. The [July Kakeya drift test](https://github.com/eliottcassidy2000/math/blob/9f47c78bb1f631892820225272a00ca37130784c/01-canon/theorems/THM-1236-continuous-pivot-kakeya-median-drift.md) prices an allowed pivot against its own constraint, analogous to not counting a triple XOR as one physical raw label.

```js
const banks=[[1,6,12],[1,6,12,20],[1,6,12,18,20,24],
 [2,5,9,12,17,20,24],[3,5,6,9,12,17,18,20,24]];
for(let D=1;D<=5;D++){
 const B=banks[D-1];
 const rows=B.map(m=>[0,1,2,3,4].map(i=>m>>i&1));
 if(rows.some(row=>row.slice(1).filter((v,i)=>v!==row[i]).length>3))throw Error('menu');
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
  if(rows.filter(r=>r[i]!==r[j]).length<D)throw Error([D,i,j]);
}
```
