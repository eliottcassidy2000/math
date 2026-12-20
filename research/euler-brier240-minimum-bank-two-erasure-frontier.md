# Across every minimum Brier bank, one- and two-erasure protection trade off

Use the [complete 216-orbit census](./shannon-brier240-all-eighteen-guard-phase-orbits-and-erasure.md), with all phases free and the minimum 18-prime inventory. For each exponent let m be the smaller of its two signed guard multiplicities. It remains covered on both signs after any deletion of k distinct primes iff m≥k+1. This gives the following complete orbit histogram:

| Worst loss after a single deletion | Survive any one deletion | Survive any two deletions | Affine/sign orbits |
|---:|---:|---:|---:|
| 104 | 23 | 2 | 48 |
| 104 | 24 | 1 | 96 |
| 108 | 27 | 2 | 24 |
| 108 | 28 | 1 | 48 |

None of the 216 orbits has a phase which survives arbitrary deletion of three guards. In particular, adding one phase to the single-erasure optimum at either loss level costs one of the two protected phases at the next fault level. The one-erasure Pareto table alone does not recover this next-layer protection law.

This is a finite complete census for minimum covers, not an optimum for larger banks. The scoring is invariant under affine phase permutations and global sign reversal, so one representative per orbit suffices.

## Reproducible score

Run the published 216-orbit replay up to, but not including, `let frontier=[]`. Keep its `score` function, which computes full multiplicities before choosing the one-erasure coordinate, then substitute:

```js
const out={};
for(const A of reps){
 const s=score(A), m=s.count[0].map((x,n)=>Math.min(x,s.count[1][n]));
 if(Math.max(...m)!==3)throw Error("depth");
 const k=[s.loss,m.filter(x=>x>=2).length,m.filter(x=>x>=3).length].join(",");
 out[k]=(out[k]??0)+1;
}
for(const [k,n] of [["104,23,2",48],["104,24,1",96],["108,27,2",24],["108,28,1",48]])
 if(out[k]!==n)throw Error(k);
if(Object.keys(out).length!==4)throw Error("unexpected class");
```
