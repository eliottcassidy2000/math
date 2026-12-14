# Joint lag parity sharpens the mixed Fermat omission envelope

Keep every small-prime slot and the twelve marked large slots. For distance 136802−5k, the [existing ranked price envelope](https://github.com/eliottcassidy2000/math/blob/346a994f8136fd2f3056cacc1250a96a7689ca90/research/fermat_mixed_rungs_27_29_named_extensions_and_long_dual_erdos_20261214.md) can be tightened at **89 odd rungs** between 26 and 300, by one omission in each improved row. Examples (including free slot 0):

| Rung | Old upper bound | Parity-adjusted upper bound |
|---:|---:|---:|
| 29 | 459 | 458 |
| 35 | 544 | 543 |
| 75 | 1085 | 1084 |
| 299 | 3864 | 3863 |

These are upper bounds, not constructions. Even rungs need not lose anything to this parity test.

## One parity vector pays all lags

Let x_i be the XOR of the bits in the omitted columns, at phase i. The parity of the named load at edge (i,i+h) is x_i XOR x_(i+h). All four full-bank distances at h=4,8,12,28 are even; therefore an odd rung gives odd caps at all these lags. Every equal-parity edge leaves at least one unit unused. We must minimize the sum of weighted unused units over a **single** coloring, not optimize each lag independently.

The four mod-four classes are independent for these prices, each a length-16 cyclic group with steps 1,2,3,7. When just lags 8,12,28 are priced by a,b,c, the minimum per class is exactly
```
min(16a, 8b+8c, 4a+2b+6c).
```
Indeed among same-color edge-count triples the undominated triples are (8,4,4), (14,2,2), (12,2,4), (12,4,2), (4,2,6), (0,8,8), (16,0,0). The first four are on or coordinatewise above the segment between (0,8,8) and (16,0,0). Global color inversion preserves every count, so enumeration fixes one bit and runs exactly 32,768 colorings per representative class. The replay also handles lag 4 directly. No assumption is made that the best parity vector is realizable by physical columns; relaxing to every coloring makes the obstruction safe.

Subtract four times that per-class minimum from the numerator of each threshold/discount certificate in the [ranked price envelope](https://github.com/eliottcassidy2000/math/blob/346a994f8136fd2f3056cacc1250a96a7689ca90/research/fermat_mixed_rungs_27_29_named_extensions_and_long_dual_erdos_20261214.md). This combines the named parity debit with distinct-slot prices. At even rungs the constant parity vector incurs zero debit. If a packet model enforces an even more restrictive possible coloring, it may give further exclusions, but the present result applies to arbitrary physical omission banks.

**Archive transfers.** The [mixed rung-25 orbit obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c9675b50f17eb52c05201d535595851aa2f02ae7/abstract-concepts/fermat-phase-quotient/full-orbit-compression-fails-at-rung25.md) showed why preserving start residues matters beyond whole orbits. The [anonymous Petersen read](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) also extracts a binary invariant by following parity on named pairs rather than treating pair counts as unstructured. The [archived flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) is an example of why literal edge incidences are kept through a quotient. Here those incidences are what make independent lag caps jointly unattainable.

## Exact replay

Copy the JavaScript model and inventory from the [ranked envelope](https://github.com/eliottcassidy2000/math/blob/346a994f8136fd2f3056cacc1250a96a7689ca90/research/fermat_mixed_rungs_27_29_named_extensions_and_long_dual_erdos_20261214.md) up to (but not including) `const scored=`, omitting its progress print. Then append:

```js

const gaps=[4,8,12,28],shifts=[1,2,3,7],pc=new Uint8Array(65536);
for(let n=1;n<pc.length;n++)pc[n]=pc[n>>1]+(n&1);
const stats=Array.from({length:32768},(_,m)=>shifts.map(h=>pc[m^(((m<<h)|(m>>>(16-h)))&65535)]));
function matchingCredit(w){return 4*Math.min(...stats.map(v=>w.reduce((s,x,i)=>s+x*(16-v[i]),0)));}
const evals=profiles.map(([t,...w])=>{
 const price=v=>w.reduce((s,x,i)=>s+x*v[i],0), credit=inventory.reduce((s,[n,...v])=>s+n*Math.max(0,t-price(v)),0);
 const parity=matchingCredit(w);return [t,w,parity,k=>credit+64*price(gaps.map(h=>d[h]-136802+5*k))];
});
const compare=k=>{let base=Infinity, improved=Infinity, p0=null;
 for(const [t,w,par,f] of evals){let a=1+Math.floor(f(k)/t),b=1+Math.floor((f(k)-(k%2?par:0))/t);
 base=Math.min(base,a);if(b<improved){improved=b;p0=[t,w,par];}}
 return [k,base,improved,p0];
};

const changed=Array.from({length:275},(_,i)=>compare(i+26)).filter(r=>r[1]!==r[2]);
if(!gaps.every(h=>d[h]%2===0)||changed.length!==89||changed.some(r=>r[0]%2!==1||r[1]-r[2]!==1))throw Error("envelope");
if(JSON.stringify(changed.filter(r=>[29,35,75,299].includes(r[0])).map(r=>r.slice(0,3)))!=="[[29,459,458],[35,544,543],[75,1085,1084],[299,3864,3863]]")throw Error("rows");
const profiles3=[...new Map(stats.map(v=>{const z=v.slice(1).map(x=>16-x);return [z.join(),z];})).values()];
const corners=profiles3.filter(v=>!profiles3.some(w=>w!==v&&w.every((x,i)=>x<=v[i]))).map(v=>v.join()).sort().join(";");
if(corners!=="0,8,8;12,2,4;12,4,2;14,2,2;16,0,0;4,2,6;8,4,4")throw Error(corners);
```
